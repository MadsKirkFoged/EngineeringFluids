using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using System.Globalization;

namespace AncillaryGenerator;

/// <summary>
/// Max error in four bands of theta = 1 - T/Tc: theta >= 2^-10 (the main range, ending ~0.5 K below Tc), 2^-16 to 2^-10,
/// 2^-20 to 2^-16 (where the densities of the dome itself become uncertain), and below 2^-20.
/// </summary>
internal sealed class Bands
{
    public static readonly int[] Edges = [-10, -16, -20];
    public double Main, Close, Near, Critical;

    public double Max => Math.Max(Math.Max(Main, Close), Math.Max(Near, Critical));

    public void Add(double theta, double error)
    {
        if (double.IsNaN(error)) error = double.PositiveInfinity;
        if (theta >= Math.ScaleB(1, Edges[0])) Main = Math.Max(Main, error);
        else if (theta >= Math.ScaleB(1, Edges[1])) Close = Math.Max(Close, error);
        else if (theta >= Math.ScaleB(1, Edges[2])) Near = Math.Max(Near, error);
        else Critical = Math.Max(Critical, error);
    }

    public override string ToString() => $"{E(Main)} / {E(Close)} / {E(Near)} / {E(Critical)}";

    public static string E(double v) => v.ToString("0.0E+0", CultureInfo.InvariantCulture);
}

/// <summary>What the checks measured for one table.</summary>
internal sealed class TableReport
{
    public Bands VsDome = new();      // relative deviation from the reference (absolute in K for T(p))
    public Bands Noise = new();       // the reference's own estimated relative noise
    public double Joins;              // max jump at segment joins (relative; K for T(p))
    public List<(double From, double To)> Wrong = new(); // T (or p) intervals where the table runs against its expected direction
    public List<(double From, double To)> DomeWrong = new(); // the same for the reference itself (e.g. water's density maximum)
    public Bands VsSolveAtT = new();
    public Bands VsModel = new();
    public string? SolveAtTNote, ModelNote;
}

internal sealed class Report
{
    public required TableReport P, RhoL, RhoV, T;
    public Bands RoundTrip = new();   // |T(p(T)) - T| in K
    public double MinWidth = double.PositiveInfinity; // min rhoL/rhoV - 1 below Tc (the tables must not cross)
}

/// <summary>
/// Checks the fitted tables (evaluated with the runtime's arithmetic) against the dome they were fitted to, on fine
/// grids (monotonicity, continuity at joins, T(p(T)) = T), and against the library's SolveAtT and the model's current
/// ancillaries where those are available.
/// </summary>
internal static class Validation<TModel> where TModel : struct, IHelmholtzModel<TModel>
{
    public static Report Run(FluidInfo f, Dome d, ThetaTable p, ThetaTable l, ThetaTable v, PressureTable inv, TextWriter log)
    {
        var r = new Report { P = new(), RhoL = new(), RhoV = new(), T = new() };

        // Against the reference (fitted and check points alike)
        for (int i = 0; i < d.Count; i++)
        {
            double th = f.Theta(d.T[i]);
            r.P.VsDome.Add(th, Math.Abs(p.Evaluate(th) / d.P[i] - 1));
            r.RhoL.VsDome.Add(th, Math.Abs(l.Evaluate(th) / d.RhoL[i] - 1));
            r.RhoV.VsDome.Add(th, Math.Abs(v.Evaluate(th) / d.RhoV[i] - 1));
            r.T.VsDome.Add(th, Math.Abs(inv.Evaluate(d.P[i]) - d.T[i]));
            r.P.Noise.Add(th, d.NoiseP[i]);
            r.RhoL.Noise.Add(th, d.NoiseRho[i]);
            r.RhoV.Noise.Add(th, d.NoiseRho[i]);
        }

        // Fine grid: 2e6 steps uniform in T, then geometric in theta from 2^-12 down to 2^-34
        var grid = new List<double>();
        const int Uniform = 2_000_000;
        for (int i = 0; i <= Uniform; i++)
        {
            double t = f.Ttriple + (f.Tc - f.Ttriple) * i / Uniform;
            if (f.Theta(t) >= Math.ScaleB(1, -12)) grid.Add(t);
        }
        for (double th = Math.ScaleB(1, -12); th > Math.ScaleB(1, -34); th *= Math.Pow(2, -1.0 / 8192))
            grid.Add(f.Tc * (1 - th));
        grid.Add(f.Tc);

        double prevT = double.NaN, prevP = 0, prevL = 0, prevV = 0;
        foreach (double t in grid)
        {
            double th = f.Theta(t);
            double pp = p.Evaluate(th), ll = l.Evaluate(th), vv = v.Evaluate(th);
            r.RoundTrip.Add(th, Math.Abs(inv.Evaluate(pp) - t));
            if (th > 0) r.MinWidth = Math.Min(r.MinWidth, ll / vv - 1);
            if (!double.IsNaN(prevT))
            {
                if (!(pp > prevP)) Mark(r.P.Wrong, prevT, t);
                if (!(ll < prevL)) Mark(r.RhoL.Wrong, prevT, t);
                if (!(vv > prevV)) Mark(r.RhoV.Wrong, prevT, t);
            }
            prevT = t; prevP = pp; prevL = ll; prevV = vv;
        }
        for (int i = 1; i < d.Count; i++)
        {
            if (!(d.P[i] > d.P[i - 1])) Mark(r.P.DomeWrong, d.T[i - 1], d.T[i]);
            if (!(d.RhoL[i] < d.RhoL[i - 1])) Mark(r.RhoL.DomeWrong, d.T[i - 1], d.T[i]);
            if (!(d.RhoV[i] > d.RhoV[i - 1])) Mark(r.RhoV.DomeWrong, d.T[i - 1], d.T[i]);
        }

        // T(p) increasing in p: uniform in ln p, then geometric in pi toward pc
        double prevPa = double.NaN, prevTp = 0;
        var pGrid = new List<double>();
        for (int i = 0; i <= Uniform; i++)
            pGrid.Add(inv.PMin * Math.Pow(inv.PMax / inv.PMin, (double)i / Uniform));
        foreach (double pa in pGrid)
        {
            double tt = inv.Evaluate(pa);
            if (!double.IsNaN(prevPa) && !(tt > prevTp) && pa < inv.PMax) Mark(r.T.Wrong, prevPa, pa);
            prevPa = pa; prevTp = tt;
        }

        r.P.Joins = Joins(p);
        r.RhoL.Joins = Joins(l);
        r.RhoV.Joins = Joins(v);
        r.T.Joins = Joins(inv);

        CompareWithSolveAtT(f, r, p, l, v);
        CompareWithModel(f, r, grid, p, l, v, inv);
        return r;
    }

    private static void Mark(List<(double From, double To)> list, double a, double b)
    {
        if (list.Count > 0 && list[^1].To == a) list[^1] = (list[^1].From, b);
        else list.Add((a, b));
    }

    // Relative jump between neighbouring rows at their common boundary
    private static double Joins(ThetaTable t)
    {
        double worst = 0;
        for (int k = 1; k < t.Count; k++)
        {
            double x = t.Lo[k];
            double left = SegmentFit.Evaluate(t.RowSpan(k - 1), t.X(k - 1, x)), right = SegmentFit.Evaluate(t.RowSpan(k), t.X(k, x));
            worst = Math.Max(worst, Math.Abs(left / right - 1));
        }
        return worst;
    }

    // Absolute jump in K: within the low region at p boundaries, across the split, and within the high region at pi boundaries
    private static double Joins(PressureTable t)
    {
        double worst = 0;
        for (int k = 1; k < t.Count; k++)
        {
            double left, right;
            if (k < t.CountLow)
            {
                left = SegmentFit.Evaluate(t.RowSpan(k - 1), t.Lo[k]);
                right = SegmentFit.Evaluate(t.RowSpan(k), t.Lo[k]);
            }
            else if (k == t.CountLow)
            {
                left = SegmentFit.Evaluate(t.RowSpan(k - 1), t.PSplit);
                right = t.Evaluate(t.PSplit);
            }
            else
            {
                left = SegmentFit.Evaluate(t.RowSpan(k - 1), t.Lo[k]);
                right = SegmentFit.Evaluate(t.RowSpan(k), t.Lo[k]);
            }
            worst = Math.Max(worst, Math.Abs(left - right));
        }
        return worst;
    }

    // The library's exact saturation solver; it starts from the model's current ancillaries, so it is not available for a
    // fluid that has none yet
    private static void CompareWithSolveAtT(FluidInfo f, Report r, ThetaTable p, ThetaTable l, ThetaTable v)
    {
        var fluid = new HelmholtzFluid<TModel>();
        int failed = 0, total = 0;
        string? firstError = null;
        var ts = new List<double>();
        for (int i = 0; i < 2000; i++) ts.Add(f.Ttriple + (f.Tc - f.Ttriple) * i / 2000.0);
        for (double th = Math.ScaleB(1, -8); th >= Math.ScaleB(1, -22); th *= Math.Pow(2, -1.0 / 16)) ts.Add(f.Tc * (1 - th));
        foreach (double t in ts)
        {
            if (t >= f.ModelTc)
                continue;   // SolveAtT ends at the model's Tc (below the EOS's, where the tables close)
            total++;
            try
            {
                var s = fluid.SolveAtT(Temperature.FromKelvin(t));
                double th = f.Theta(t);
                r.P.VsSolveAtT.Add(th, Math.Abs(p.Evaluate(th) / s.Psat.SI - 1));
                r.RhoL.VsSolveAtT.Add(th, Math.Abs(l.Evaluate(th) / s.RhomolarL.SI - 1));
                r.RhoV.VsSolveAtT.Add(th, Math.Abs(v.Evaluate(th) / s.RhomolarV.SI - 1));
            }
            catch (Exception e) when (e is not OutOfMemoryException)
            {
                failed++;
                firstError ??= $"{e.GetType().Name} at {t:R} K: {e.Message}";
                if (e is NotImplementedException) break;
            }
        }
        if (failed > 0)
            r.P.SolveAtTNote = failed == total || firstError!.StartsWith(nameof(NotImplementedException))
                ? $"unavailable ({firstError})"
                : $"{failed} of {total} solves failed, first: {firstError}";
    }

    // The model's current ancillaries (the tables being replaced, or seed equations): the fine grid
    private static void CompareWithModel(FluidInfo f, Report r, List<double> grid, ThetaTable p, ThetaTable l, ThetaTable v, PressureTable inv)
    {
        try
        {
            foreach (double t in grid)
            {
                var T = Temperature.FromKelvin(t);
                double th = f.Theta(t);
                double pp = p.Evaluate(th);
                r.P.VsModel.Add(th, Math.Abs(pp / TModel.SaturationPressure(T).SI - 1));
                r.RhoL.VsModel.Add(th, Math.Abs(l.Evaluate(th) / TModel.BubbleDensity(T).SI - 1));
                r.RhoV.VsModel.Add(th, Math.Abs(v.Evaluate(th) / TModel.DewDensity(T).SI - 1));
                r.T.VsModel.Add(th, Math.Abs(inv.Evaluate(pp) - TModel.SaturationTemperature(Pressure.FromPascal(pp)).SI));
            }
        }
        catch (Exception e) when (e is not OutOfMemoryException)
        {
            r.P.ModelNote = $"unavailable ({e.GetType().Name}: {e.Message})";
        }
    }
}
