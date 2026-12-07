namespace AncillaryGenerator;

/// <summary>
/// The saturation temperature T(p) in the runtime's AncillaryTable format, two regions like the hand-tuned ammonia
/// table: below PSplit = 2^SplitExp Pa the variable is p itself with 2^BitsLow segments per octave of p; above it
/// pi = 1 - p/PMax, segment 0 = [0, 2^MinExpHigh) and 2^BitsHigh segments per octave of pi, so they shrink toward the
/// critical point. p is clamped to [PMin, PMax] (the EOS saturation pressure at Ttriple and at the critical point).
/// </summary>
internal sealed class PressureTable
{
    public required double PMin, PMax;
    public required int SplitExp, BitsLow, CountLow, BitsHigh, MinExpHigh, CountHigh;
    public required long FirstKeyLow;
    public required double[] Table, Lo, Hi;   // Lo/Hi in the row's variable (Pa below the split, pi above)
    public required double MaxRatio;

    public int Count => CountLow + CountHigh;
    public double PSplit => Math.ScaleB(1, SplitExp);
    public double InvPMax => 1 / PMax;
    public int ShiftLow => 52 - BitsLow;
    public int ShiftHigh => 52 - BitsHigh;
    public long FirstKeyHigh => ((long)(1023 + MinExpHigh) << BitsHigh) - 1;

    public int Row(double pa, out double x)
    {
        pa = pa < PMin ? PMin : pa > PMax ? PMax : pa;
        if (pa < PSplit)
        {
            x = pa;
            return ThetaTable.Segment(x, ShiftLow, FirstKeyLow, CountLow);
        }
        x = Math.FusedMultiplyAdd(-pa, InvPMax, 1.0);
        x = x < 0 ? 0 : x;
        return CountLow + ThetaTable.Segment(x, ShiftHigh, FirstKeyHigh, CountHigh);
    }

    public ReadOnlySpan<double> RowSpan(int row) => Table.AsSpan(row * SegmentFit.Stride, SegmentFit.Stride);

    public double Evaluate(double pa)
    {
        int k = Row(pa, out double x);
        return SegmentFit.Evaluate(RowSpan(k), x);
    }

    public string Describe() =>
        $"{Count} segments: {1 << BitsLow}/octave of p below 2^{SplitExp} Pa, {1 << BitsHigh}/octave of pi = 1 - p/pc above, down to 2^{MinExpHigh}";
}

/// <summary>Fits a <see cref="PressureTable"/> to (p, T) reference pairs and picks the smallest layout within the allowed error.</summary>
internal static class PressureTableBuilder
{
    public const int MaxBits = 4;

    private sealed record Seg(double Lo, double Hi, double[] Row, double Ratio);

    /// <param name="allowedT">allowed absolute error (K)</param>
    /// <param name="piReached">the smallest pi = 1 - p/PMax the reference covers (besides the critical point)</param>
    public static PressureTable Build(double[] p, double[] t, bool[] fit, double pMin, double pMax, double tc, double allowedT, double piReached, TextWriter? verbose = null)
    {
        int n = p.Length;
        var scale = new double[n];
        Array.Fill(scale, allowedT);
        double invPMax = 1 / pMax;
        var pi = new double[n];
        for (int i = 0; i < n; i++) { double x = Math.FusedMultiplyAdd(-p[i], invPMax, 1.0); pi[i] = x < 0 ? 0 : x; }

        int e0 = Math.ILogB(pMin);
        int sMax = Math.ILogB(pMax);                 // PSplit = 2^s < PMax
        int sMin = Math.Max(e0 + 1, sMax - 4);
        int mLow = (int)Math.Ceiling(Math.Log2(64 * piReached));

        // Low region, per bit count: every segment from PMin up to 2^sMax, keyed like the runtime
        var low = new Dictionary<long, Seg>[MaxBits + 1];
        var firstKeyLow = new long[MaxBits + 1];
        for (int b = 1; b <= MaxBits; b++)
        {
            firstKeyLow[b] = ((long)(1023 + e0) << b) | (long)Math.Floor((pMin / Math.ScaleB(1, e0) - 1) * (1 << b));
            var members = new Dictionary<long, List<int>>();
            for (int i = 0; i < n; i++)
            {
                if (p[i] >= Math.ScaleB(1, sMax)) continue;
                long key = BitConverter.DoubleToInt64Bits(Math.Max(p[i], pMin)) >> (52 - b);
                if (!members.TryGetValue(key, out var list)) members[key] = list = new List<int>();
                list.Add(i);
            }
            low[b] = new Dictionary<long, Seg>();
            for (long key = firstKeyLow[b]; ; key++)
            {
                double lo = BitConverter.Int64BitsToDouble(key << (52 - b)), hi = BitConverter.Int64BitsToDouble((key + 1) << (52 - b));
                if (lo >= Math.ScaleB(1, sMax)) break;
                lo = Math.Max(lo, pMin);
                double r = double.PositiveInfinity;
                double[] row = new double[SegmentFit.Stride];
                if (members.TryGetValue(key, out var list))
                    row = SegmentFit.Fit(list, p, t, scale, fit, lo, hi, out r);
                // PMin can lie just below a segment boundary, which leaves the first segment a sliver with too few
                // reference points for a fit of its own (n-pentane's 0.078028 Pa under 0.078125 Pa = 1.25 * 2^-4, the first
                // boundary at 4, 8 and 16 segments per octave): it takes one curve with the next segment, fitted to both
                // in the variable of their common span (a row carries its own variable, so the runtime is none the wiser)
                if (key == firstKeyLow[b] && double.IsPositiveInfinity(r) && hi < Math.ScaleB(1, sMax) && members.TryGetValue(key + 1, out var next))
                {
                    var both = new List<int>(list ?? []);
                    both.AddRange(next);
                    row = SegmentFit.Fit(both, p, t, scale, fit, lo, BitConverter.Int64BitsToDouble((key + 2) << (52 - b)), out r);
                }
                low[b][key] = new Seg(lo, hi, row, r);
            }
        }

        // High region per (bit count, split): octaves of pi from mLow up to PiSplit; segment 0 per MinExpHigh
        var high = new Dictionary<(int b, int s), List<(int e, Seg seg)>>();
        for (int s = sMin; s <= sMax; s++)
        {
            double pSplit = Math.ScaleB(1, s), piSplit = 1 - pSplit / pMax;
            for (int b = 1; b <= MaxBits; b++)
            {
                var members = new Dictionary<long, List<int>>();
                for (int i = 0; i < n; i++)
                {
                    if (p[i] < pSplit) continue;
                    long key = BitConverter.DoubleToInt64Bits(pi[i]) >> (52 - b);
                    if (!members.TryGetValue(key, out var list)) members[key] = list = new List<int>();
                    list.Add(i);
                }
                var segs = new List<(int, Seg)>();
                for (int e = mLow; Math.ScaleB(1, e) < piSplit; e++)
                    for (int j = 0; j < 1 << b; j++)
                    {
                        double lo = Math.ScaleB(1 + (double)j / (1 << b), e);
                        if (lo >= piSplit) break;
                        double hi = Math.Min(Math.ScaleB(1 + (double)(j + 1) / (1 << b), e), piSplit);
                        long key = ((long)(1023 + e) << b) + j;
                        double r = double.PositiveInfinity;
                        double[] row = new double[SegmentFit.Stride];
                        if (members.TryGetValue(key, out var list))
                            row = SegmentFit.Fit(list, pi, t, scale, fit, lo, hi, out r);
                        segs.Add((e, new Seg(lo, hi, row, r)));
                    }
                high[(b, s)] = segs;
            }
        }
        // (the layouts below only use an m with 2^m < PiSplit, so these points are all above the split)
        var seg0 = new Dictionary<int, Seg>();
        for (int m = mLow; m <= -4; m++)
        {
            double edge = Math.ScaleB(1, m);
            var list = new List<int>();
            for (int i = 0; i < n; i++)
                if (pi[i] < edge) list.Add(i);
            double[] row = SegmentFit.Fit(list, pi, t, scale, fit, 0, edge, out double r, tc);
            seg0[m] = new Seg(0, edge, row, r);
        }

        // Every layout (s, bL, bH, m): the smallest within the allowed error, else the most accurate
        (int s, int bl, int bh, int m, int count, double ratio) best = (0, 0, 0, 0, int.MaxValue, double.PositiveInfinity), leastBad = best;
        for (int s = sMin; s <= sMax; s++)
            for (int bl = 1; bl <= MaxBits; bl++)
            {
                double pSplit = Math.ScaleB(1, s);
                int countLow = 0;
                double ratioLow = 0;
                foreach (var seg in low[bl].Values)
                    if (seg.Lo < pSplit) { countLow++; ratioLow = Math.Max(ratioLow, seg.Ratio); }
                for (int bh = 1; bh <= MaxBits; bh++)
                    foreach (var (m, s0) in seg0)
                    {
                        if (Math.ScaleB(1, m) >= 1 - pSplit / pMax) continue;
                        int count = countLow + 1;
                        double ratio = Math.Max(ratioLow, s0.Ratio);
                        foreach (var (e, seg) in high[(bh, s)])
                            if (e >= m) { count++; ratio = Math.Max(ratio, seg.Ratio); }
                        var c = (s, bl, bh, m, count, ratio);
                        if (ratio <= 1 && (count < best.count || (count == best.count && ratio < best.ratio))) best = c;
                        if (ratio < leastBad.ratio) leastBad = c;
                    }
            }
        var pick = best.count == int.MaxValue ? leastBad : best;

        if (verbose != null)
        {
            static string Cell(double ratio) => ThetaTableBuilder.Cell(ratio);
            verbose.WriteLine($"    T(p): log10(error/allowed) per octave of p (columns 2^{e0} .. 2^{sMax - 1} Pa), per bits/octave");
            for (int b = 1; b <= MaxBits; b++)
            {
                var cells = new List<string>();
                for (int e = e0; e < sMax; e++)
                    cells.Add(Cell(low[b].Values.Where(x => x.Lo >= Math.ScaleB(1, e) * 0.999 && x.Lo < Math.ScaleB(1, e + 1)).Select(x => x.Ratio).DefaultIfEmpty(0).Max()));
                verbose.WriteLine($"      b={b}: {string.Join(" ", cells)}");
            }
            foreach (var ((b, s), segs) in high)
                verbose.WriteLine($"      above 2^{s} Pa, b={b}, per octave of pi from 2^{mLow}: " +
                    string.Join(" ", segs.GroupBy(x => x.e).Select(g => Cell(g.Max(x => x.seg.Ratio)))));
            verbose.WriteLine($"      seg0 [0, 2^m) for m = {mLow}..: {string.Join(" ", seg0.Values.Select(x => Cell(x.Ratio)))}");
        }

        var rows = new List<Seg>();
        double split = Math.ScaleB(1, pick.s);
        foreach (var seg in low[pick.bl].OrderBy(kv => kv.Key).Select(kv => kv.Value))
            if (seg.Lo < split) rows.Add(seg with { Hi = Math.Min(seg.Hi, split) });
        int countLowPick = rows.Count;
        rows.Add(seg0[pick.m]);
        foreach (var (e, seg) in high[(pick.bh, pick.s)])
            if (e >= pick.m) rows.Add(seg);

        var table = new double[rows.Count * SegmentFit.Stride];
        for (int k = 0; k < rows.Count; k++) Array.Copy(rows[k].Row, 0, table, k * SegmentFit.Stride, SegmentFit.Stride);
        return new PressureTable
        {
            PMin = pMin, PMax = pMax, SplitExp = pick.s,
            BitsLow = pick.bl, CountLow = countLowPick, FirstKeyLow = firstKeyLow[pick.bl],
            BitsHigh = pick.bh, MinExpHigh = pick.m, CountHigh = rows.Count - countLowPick,
            Table = table, Lo = rows.Select(r => r.Lo).ToArray(), Hi = rows.Select(r => r.Hi).ToArray(),
            MaxRatio = pick.ratio,
        };
    }
}
