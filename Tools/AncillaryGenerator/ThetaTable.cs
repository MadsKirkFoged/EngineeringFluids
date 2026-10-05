namespace AncillaryGenerator;

/// <summary>
/// A table over theta = 1 - T/Tc in the runtime's AncillaryTable format. Segment 0 is [0, 2^MinExp) - fitted in
/// sqrt(theta) for the densities, whose dome closes like a power of theta - followed by 2^Bits segments per octave of
/// theta. Optionally the octaves from 2^SplitExp up (the cold end) have their own, finer 2^ColdBits per octave, for
/// fluids whose saturation pressure spans many decades there (water: 611 Pa to 22 MPa). The region only changes the
/// shift and the first key of the one AncillaryTable.Segment call, selected without a branch (measured: +0.2..0.35 ns per
/// call, against +1.1 ns for a branch on random temperatures). Rows are in ascending theta: the near-Tc region first,
/// then the cold region.
/// </summary>
internal sealed class ThetaTable
{
    public required string Quantity;
    public required bool Seg0Sqrt;
    public required int Bits, MinExp, CountNear;
    public required int ColdBits, SplitExp, CountCold;   // SplitExp == 0 and CountCold == 0: a single region
    public required double[] Table, Lo, Hi;
    public required double MaxRatio;                      // max |error| / allowed over the reference

    public int Count => CountNear + CountCold;
    public bool Split => CountCold > 0;
    public int Shift => 52 - Bits;
    public long FirstKey => ((long)(1023 + MinExp) << Bits) - 1;
    public int ColdShift => 52 - ColdBits;
    public long ColdFirstKey => (long)(1023 + SplitExp) << ColdBits;
    public double ThetaSplit => Math.ScaleB(1, SplitExp);

    // AncillaryTable.Segment
    public static int Segment(double x, int shift, long firstKey, int count)
    {
        long k = (BitConverter.DoubleToInt64Bits(x) >> shift) - firstKey;
        return (ulong)k < (ulong)count ? (int)k : k < 0 ? 0 : count - 1;
    }

    // As emitted: in the cold region the key's rows continue after the near region's, so one clamp covers both
    public int Row(double theta)
    {
        bool cold = Split && theta >= ThetaSplit;
        return Segment(theta, cold ? ColdShift : Shift, cold ? ColdFirstKey - CountNear : FirstKey, Count);
    }

    public double X(int row, double theta) => Seg0Sqrt && row == 0 ? Math.Sqrt(theta) : theta;

    public ReadOnlySpan<double> RowSpan(int row) => Table.AsSpan(row * SegmentFit.Stride, SegmentFit.Stride);

    public double Evaluate(double theta)
    {
        int k = Row(theta);
        return SegmentFit.Evaluate(RowSpan(k), X(k, theta));
    }

    public string Describe() => Split
        ? $"{Count} segments: {1 << ColdBits}/octave of theta from 2^{SplitExp}, {1 << Bits}/octave below, down to 2^{MinExp}"
        : $"{Count} segments: {1 << Bits}/octave of theta down to 2^{MinExp}";
}

/// <summary>
/// Fits a <see cref="ThetaTable"/> to reference values and chooses its layout among those whose relative error stays
/// within the allowed error at every reference point: the smallest single-region table if it has at most
/// <see cref="MaxSingleRows"/> rows, else the smallest of all. Segments are local - a segment's fit depends only on its
/// own octave and bit count - so every octave is fitted once per bit count and the layouts are assembled from those fits.
/// </summary>
internal static class ThetaTableBuilder
{
    public const int MaxBits = 8;

    // Speed first: a single region (no region select) unless that would take more rows than this (9 KB)
    private const int MaxSingleRows = 128;

    private sealed record Seg(double Lo, double Hi, double[] Row, double Ratio);

    // A diagnostics cell: log10(max error / allowed), "-" where a segment has no data
    internal static string Cell(double ratio)
    {
        if (double.IsPositiveInfinity(ratio)) return "   -";
        double v = Math.Round(Math.Log10(ratio), 1);
        return (v == 0 ? " 0.0" : v.ToString("+0.0;-0.0", System.Globalization.CultureInfo.InvariantCulture)).PadLeft(4);
    }

    /// <param name="theta">theta of each reference point, as the runtime computes it</param>
    /// <param name="allowed">allowed relative error at each point</param>
    /// <param name="thetaReached">the smallest theta the reference covers (besides the critical point at 0)</param>
    public static ThetaTable Build(string quantity, double thetaMax, double[] theta, double[] y, double[] allowed, bool[] fit, bool seg0Sqrt, double thetaReached, double atCritical, TextWriter? verbose = null)
    {
        int n = theta.Length;
        var scale = new double[n];
        for (int i = 0; i < n; i++) scale[i] = Math.Abs(y[i]) * allowed[i];

        int eTop = Math.ILogB(thetaMax);                        // the octave holding ThetaMax
        int eLow = (int)Math.Ceiling(Math.Log2(thetaReached));  // octaves from here up are fully covered by data
        int mLow = (int)Math.Ceiling(Math.Log2(16 * thetaReached)); // segment 0 must hold >= 4 octaves of data

        // Octave fits per bit count: oct[b][e - eLow] = the segments of octave e
        var oct = new List<Seg>[MaxBits + 1][];
        var octRatio = new double[MaxBits + 1, eTop - eLow + 1];
        var bits = new long[n];
        for (int i = 0; i < n; i++) bits[i] = BitConverter.DoubleToInt64Bits(theta[i]);

        for (int b = 1; b <= MaxBits; b++)
        {
            var members = new Dictionary<long, List<int>>();
            for (int i = 0; i < n; i++)
            {
                long key = bits[i] >> (52 - b);
                if (!members.TryGetValue(key, out var list)) members[key] = list = new List<int>();
                list.Add(i);
            }
            oct[b] = new List<Seg>[eTop - eLow + 1];
            for (int e = eLow; e <= eTop; e++)
            {
                var segs = new List<Seg>();
                double ratio = 0;
                for (int j = 0; j < 1 << b; j++)
                {
                    double lo = Math.ScaleB(1 + (double)j / (1 << b), e);
                    if (lo >= thetaMax) break;
                    double hi = Math.Min(Math.ScaleB(1 + (double)(j + 1) / (1 << b), e), thetaMax);
                    long key = ((long)(1023 + e) << b) + j;
                    double r = double.PositiveInfinity;
                    double[] row = new double[SegmentFit.Stride];
                    if (members.TryGetValue(key, out var list))
                        row = SegmentFit.Fit(list, theta, y, scale, fit, lo, hi, out r);
                    segs.Add(new Seg(lo, hi, row, r));
                    ratio = Math.Max(ratio, r);
                }
                oct[b][e - eLow] = segs;
                octRatio[b, e - eLow] = ratio;
            }
        }

        // Segment 0 for each MinExp
        var seg0 = new Dictionary<int, Seg>();
        var xs = new double[n];
        for (int i = 0; i < n; i++) xs[i] = seg0Sqrt ? Math.Sqrt(theta[i]) : theta[i];
        for (int m = Math.Max(mLow, eLow); m <= eTop; m++)
        {
            double edge = Math.ScaleB(1, m);
            var list = new List<int>();
            for (int i = 0; i < n; i++)
                if (theta[i] < edge) list.Add(i);
            double[] row = SegmentFit.Fit(list, xs, y, scale, fit, 0, seg0Sqrt ? Math.Sqrt(edge) : edge, out double r, atCritical);
            seg0[m] = new Seg(0, edge, row, r);
        }

        // Layouts: single region (b, m), or near region (bn, m) below 2^s and cold region (bc > bn) above
        int Rows(int b, int e) => oct[b][e - eLow].Count;
        double Ratio(int b, int e) => octRatio[b, e - eLow];

        (int b, int m, int bc, int s, int count, double ratio) bestSingle = (0, 0, 0, 0, int.MaxValue, double.PositiveInfinity);
        (int b, int m, int bc, int s, int count, double ratio) bestSplit = bestSingle, leastBad = bestSingle;
        foreach (var (m, s0) in seg0)
        {
            for (int b = 1; b <= MaxBits; b++)
            {
                // single
                int count = 1;
                double ratio = s0.Ratio;
                for (int e = m; e <= eTop; e++) { count += Rows(b, e); ratio = Math.Max(ratio, Ratio(b, e)); }
                Consider(ref bestSingle, ref leastBad, (b, m, 0, 0, count, ratio));

                // split at s, cold bits bc > b
                for (int s = m + 1; s <= eTop; s++)
                    for (int bc = b + 1; bc <= MaxBits; bc++)
                    {
                        count = 1;
                        ratio = s0.Ratio;
                        for (int e = m; e < s; e++) { count += Rows(b, e); ratio = Math.Max(ratio, Ratio(b, e)); }
                        for (int e = s; e <= eTop; e++) { count += Rows(bc, e); ratio = Math.Max(ratio, Ratio(bc, e)); }
                        Consider(ref bestSplit, ref leastBad, (b, m, bc, s, count, ratio));
                    }
            }
        }

        if (verbose != null)
        {
            // log10 of (max error / allowed) per octave of theta and bits per octave; segment 0 per MinExp
            verbose.WriteLine($"    {quantity}: log10(error/allowed) per octave of theta (columns 2^{eLow} .. 2^{eTop}), per bits/octave (rows)");
            for (int b = 1; b <= MaxBits; b++)
            {
                var cells = new List<string>();
                for (int e = eLow; e <= eTop; e++) cells.Add(Cell(octRatio[b, e - eLow]));
                verbose.WriteLine($"      b={b}: {string.Join(" ", cells)}");
            }
            verbose.WriteLine($"      seg0 [0, 2^m) for m = {seg0.Keys.Min()}..: {string.Join(" ", seg0.Values.Select(s => Cell(s.Ratio)))}");
        }

        var pick = bestSingle.count == int.MaxValue && bestSplit.count == int.MaxValue
            ? leastBad   // nothing meets the target: the most accurate layout (the caller reports it)
            : bestSingle.count <= MaxSingleRows || bestSplit.count >= bestSingle.count ? bestSingle : bestSplit;

        // Assemble the rows
        var rows = new List<Seg> { seg0[pick.m] };
        int sEnd = pick.bc == 0 ? eTop + 1 : pick.s;
        for (int e = pick.m; e < sEnd; e++) rows.AddRange(oct[pick.b][e - eLow]);
        int countNear = rows.Count;
        if (pick.bc != 0)
            for (int e = pick.s; e <= eTop; e++) rows.AddRange(oct[pick.bc][e - eLow]);

        var table = new double[rows.Count * SegmentFit.Stride];
        for (int k = 0; k < rows.Count; k++) Array.Copy(rows[k].Row, 0, table, k * SegmentFit.Stride, SegmentFit.Stride);
        return new ThetaTable
        {
            Quantity = quantity, Seg0Sqrt = seg0Sqrt,
            Bits = pick.b, MinExp = pick.m, CountNear = countNear,
            ColdBits = pick.bc, SplitExp = pick.s, CountCold = rows.Count - countNear,
            Table = table, Lo = rows.Select(r => r.Lo).ToArray(), Hi = rows.Select(r => r.Hi).ToArray(),
            MaxRatio = pick.ratio,
        };

        static void Consider(ref (int, int, int, int, int count, double ratio) best, ref (int, int, int, int, int count, double ratio) leastBad,
            (int, int, int, int, int count, double ratio) c)
        {
            if (c.ratio <= 1 && (c.count < best.count || (c.count == best.count && c.ratio < best.ratio))) best = c;
            if (c.ratio < leastBad.ratio || (c.ratio == leastBad.ratio && c.count < leastBad.count)) leastBad = c;
        }
    }
}
