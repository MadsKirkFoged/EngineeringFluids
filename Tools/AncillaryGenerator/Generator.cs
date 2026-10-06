using EngineeringFluids.Fluids;
using System.Diagnostics;
using System.Globalization;

namespace AncillaryGenerator;

/// <summary>
/// Accuracy the tables are fitted to: relative for p and the densities, absolute (K) for T(p). Where the dome itself is
/// less certain than that (the last ~10 mK below Tc for the densities) the allowed error is Kappa times the dome's own
/// scatter instead (see <see cref="Dome.NoiseRho"/>; a fit through pure noise deviates from it by ~2x that scatter), so
/// the fit does not spend segments chasing rounding noise.
/// </summary>
internal sealed record Targets(double P, double Rho, double T, double Kappa)
{
    public static readonly Targets Default = new(1e-10, 1e-10, 1e-8, 3);

    /// <summary>
    /// The relative accuracy of p(T) and the densities between the model's Tc and the EOS's own critical point above it,
    /// where the tables close (R134a's last 1.97 mK): no flash and no SolveAtT reads them there
    /// </summary>
    public const double BeyondModelTc = 1e-6;
}

/// <summary>Traces the dome of <typeparamref name="TModel"/>'s EOS, fits the four tables, checks them and writes them out.</summary>
internal static class Generator<TModel> where TModel : struct, IHelmholtzModel<TModel>
{
    public static void Run(string outDir, Targets targets, TextWriter log, bool verbose)
    {
        var clock = Stopwatch.StartNew();
        FluidInfo f = FluidInfo.Of<TModel>();
        log.WriteLine(Inv($"{f.Prefix}: Tc = {f.Tc} K, Ttriple = {f.Ttriple} K, rhoc = {f.RhoC} mol/m3"));
        f = DomeTracer<TModel>.OnEosCriticalPoint(f, log);

        Dome d = DomeTracer<TModel>.Trace(f, log);
        log.WriteLine(Inv($"  EOS critical pressure p(Tc, rhoc) = {d.PcEos:R} Pa; triple-point saturation pressure {d.P[0]:R} Pa (started from {d.Seed})"));
        foreach (var (theta, p, l, v) in d.Restarts)
            log.WriteLine(Inv($"  5% perturbed restart at theta = 2^{Math.Round(Math.Log2(theta))}: p {Bands.E(p)}, rhoL {Bands.E(l)}, rhoV {Bands.E(v)}"));

        int n = d.Count;
        if (verbose)
        {
            // Newton's floor step (the per-point noise estimate) per octave of theta: median, 90th percentile, max
            log.WriteLine("    reference noise (rho, relative) per octave of theta: median / 90% / max of the per-point estimates");
            for (int e = -1; Math.ScaleB(1, e) > d.ThetaReached; e--)
            {
                var s = Enumerable.Range(0, n - 1).Where(i => f.Theta(d.T[i]) is var x && x < Math.ScaleB(1, e + 1) && x >= Math.ScaleB(1, e))
                    .Select(i => d.RawNoiseRho[i]).Order().ToArray();
                if (s.Length > 0)
                    log.WriteLine($"      2^{e}: {Bands.E(s[s.Length / 2])} / {Bands.E(s[s.Length * 9 / 10])} / {Bands.E(s[^1])}  ({s.Length} points)");
            }
        }
        var th = new double[n];
        var allowP = new double[n];
        var allowRho = new double[n];
        for (int i = 0; i < n; i++)
        {
            th[i] = f.Theta(d.T[i]);
            allowP[i] = Math.Max(targets.P, targets.Kappa * d.NoiseP[i]);
            allowRho[i] = Math.Max(targets.Rho, targets.Kappa * d.NoiseRho[i]);
            if (d.T[i] > f.ModelTc)
            {
                allowP[i] = Math.Max(allowP[i], Targets.BeyondModelTc);
                allowRho[i] = Math.Max(allowRho[i], Targets.BeyondModelTc);
            }
        }

        // The four fits are independent: in parallel, each with its own diagnostics log
        var logs = new StringWriter[4];
        for (int i = 0; i < logs.Length; i++) logs[i] = new StringWriter();
        TextWriter? Diagnostics(int i) => verbose ? logs[i] : null;
        double piReached = 1 - d.P[n - 2] / d.PcEos;
        var pTask = Task.Run(() => ThetaTableBuilder.Build("p", f.ThetaMax, th, d.P, allowP, d.Fit, seg0Sqrt: false, d.ThetaReached, d.PcEos, Diagnostics(0)));
        var lTask = Task.Run(() => ThetaTableBuilder.Build("rhoL", f.ThetaMax, th, d.RhoL, allowRho, d.Fit, seg0Sqrt: true, d.ThetaReached, f.RhoC, Diagnostics(1)));
        var vTask = Task.Run(() => ThetaTableBuilder.Build("rhoV", f.ThetaMax, th, d.RhoV, allowRho, d.Fit, seg0Sqrt: true, d.ThetaReached, f.RhoC, Diagnostics(2)));
        var tTask = Task.Run(() => PressureTableBuilder.Build(d.P, d.T, d.Fit, d.P[0], d.PcEos, f.Tc, targets.T, piReached, Diagnostics(3)));
        Task.WaitAll(pTask, lTask, vTask, tTask);
        ThetaTable pT = pTask.Result, lT = lTask.Result, vT = vTask.Result;
        PressureTable tT = tTask.Result;
        foreach (var w in logs) log.Write(w.ToString());

        Report r = Validation<TModel>.Run(f, d, pT, lT, vT, tT, log);
        Print(f, d, pT, lT, vT, tT, r, targets, log);

        Directory.CreateDirectory(outDir);
        // One newline convention per file: the templates' raw literals carry the source file's, the rows '\n'
        foreach (var (file, text) in Emitter.Files(f, d, pT, lT, vT, tT, r))
            File.WriteAllText(Path.Combine(outDir, file), text.ReplaceLineEndings());
        log.WriteLine($"  wrote {f.Prefix}Ancillary.cs, {f.Prefix}SaturationPressure.cs, {f.Prefix}SaturationTemperature.cs, " +
                      $"{f.Prefix}BubbleDensity.cs, {f.Prefix}DewDensity.cs to {Path.GetFullPath(outDir)} ({clock.Elapsed.TotalSeconds:F1} s)");
    }

    private static void Print(FluidInfo f, Dome d, ThetaTable p, ThetaTable l, ThetaTable v, PressureTable t, Report r, Targets targets, TextWriter log)
    {
        double mK(int e) => f.Tc * Math.ScaleB(1, e) * 1e3;
        log.WriteLine(Inv($"  accuracy against the dome, in four bands: more than {mK(Bands.Edges[0]):G3} mK below Tc / to {mK(Bands.Edges[1]):G3} mK / to {mK(Bands.Edges[2]):G3} mK / closer"));
        log.WriteLine(Inv($"  (targets: p {Bands.E(targets.P)}, rho {Bands.E(targets.Rho)}, T {Bands.E(targets.T)} K, or {targets.Kappa} x the dome's own noise where that is larger)"));
        Line("p", p, r.P);
        Line("rhoL", l, r.RhoL);
        Line("rhoV", v, r.RhoV);
        log.WriteLine($"    T(p)  {r.T.VsDome} K   joins {Bands.E(r.T.Joins)} K   {t.Describe()}{Fails(t.MaxRatio)}");
        log.WriteLine($"    T(p(T)) - T: {r.RoundTrip} K;  min rhoL/rhoV - 1 below Tc: {Bands.E(r.MinWidth)}");
        Monotonic("p(T) increasing", r.P);
        Monotonic("rhoL(T) decreasing", r.RhoL);
        Monotonic("rhoV(T) increasing", r.RhoV);
        Monotonic("T(p) increasing", r.T, "Pa");

        log.WriteLine(r.P.SolveAtTNote is { } s && s.StartsWith("unavailable")
            ? $"  against SolveAtT: {s}"
            : $"  against SolveAtT (p / rhoL / rhoV): {r.P.VsSolveAtT}  {r.RhoL.VsSolveAtT}  {r.RhoV.VsSolveAtT}{(r.P.SolveAtTNote is null ? "" : "  (" + r.P.SolveAtTNote + ")")}");
        log.WriteLine(r.P.ModelNote is { } m
            ? $"  against the model's current ancillaries: {m}"
            : $"  against the model's current ancillaries (p / rhoL / rhoV / T(p) K): {r.P.VsModel}  {r.RhoL.VsModel}  {r.RhoV.VsModel}  {r.T.VsModel}");

        void Line(string name, ThetaTable table, TableReport tr) =>
            log.WriteLine($"    {name,-5} {tr.VsDome}   joins {Bands.E(tr.Joins)}   {table.Describe()}{Fails(table.MaxRatio)}   [dome noise {tr.Noise}]");

        // Where the table runs against its expected direction, and where the dome itself does - apart from the flips of the
        // dome's own noise in the last 2^-16 of theta, which are only counted
        void Monotonic(string what, TableReport tr, string unit = "K")
        {
            string Intervals(IEnumerable<(double From, double To)> list) => !list.Any() ? "nowhere"
                : string.Join(", ", list.Take(6).Select(x => Inv($"[{x.From:G9}, {x.To:G9}] {unit}"))) + (list.Count() > 6 ? $" and {list.Count() - 6} more" : "");
            bool noisy((double From, double To) x) => unit == "K" && f.Theta(x.To) < Math.ScaleB(1, Bands.Edges[1]);
            var domeClean = tr.DomeWrong.Where(x => !noisy(x)).ToList();
            int domeNoisy = tr.DomeWrong.Count - domeClean.Count;
            string noise = domeNoisy == 0 ? "" : Inv($"{domeNoisy} flips of the dome's own noise within {mK(Bands.Edges[1]):G3} mK of Tc");
            log.WriteLine(tr.Wrong.Count == 0 && domeClean.Count == 0
                ? $"  {what}: everywhere{(domeNoisy == 0 ? "" : $" (apart from {noise})")}"
                : $"  {what}: not by the table on {Intervals(tr.Wrong)}; not by the dome itself on {Intervals(domeClean)}{(domeNoisy == 0 ? "" : $", and {noise}")}");
        }
    }

    private static string Fails(double ratio) => ratio <= 1 ? "" : Inv($"   ** misses its target by {ratio:G3}x **");

    private static string Inv(FormattableString s) => s.ToString(CultureInfo.InvariantCulture);
}
