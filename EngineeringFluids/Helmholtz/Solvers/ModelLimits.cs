using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Helmholtz.Solvers;

/// <summary>Per-fluid facts the solvers derive once from the model (computed on first use, then shared).</summary>
internal static class ModelLimits<TModel> where TModel : struct, IHelmholtzModel<TModel>
{
    /// <summary>
    /// Where the saturated liquid is densest (by the bubble-density ancillary): the triple point for most fluids, about
    /// 4 C for water. Between the triple point and here the saturated-liquid density RISES with temperature.
    /// </summary>
    internal static readonly Temperature DensestLiquidTemperature = FindDensestLiquidTemperature();

    /// <summary>Whether the liquid has a density maximum above the triple point (water), below which its entropy rises with pressure</summary>
    internal static readonly bool HasDensityMaximum = DensestLiquidTemperature > TModel.TripleLiquid.Temperature;

    /// <summary>
    /// Where the saturation dome ends: the critical temperature - or, for an EOS whose own critical point lies below the one
    /// the model states (isobutane: its isotherms have no loop from 407.81 K up, CoolProp's Tc is 407.817 K), the EOS's,
    /// where the ancillary tables close (their T(p) at the top of their pressure range). In between there is no
    /// saturation state.
    /// </summary>
    internal static readonly Temperature SaturationTemperatureMax = FindSaturationTemperatureMax();

    /// <summary>Whether the model has a melting line (CoolProp then checks liquid states against it, else against Tmin)</summary>
    internal static readonly bool HasMeltingLine = TModel.MeltingTemperature(TModel.Critical.Pressure).HasValue();

    /// <summary>
    /// The highest melting temperature between the triple-point and critical pressures (melting lines are monotonic, so
    /// it is at one end): any state at or above it is above the melting line, without evaluating it. For a fluid without
    /// a melting line, which CoolProp checks against Tmin = the triple point instead, the double just above that.
    /// </summary>
    internal static readonly Temperature MeltingTemperatureMax = HasMeltingLine
        ? Temperature.Max(TModel.MeltingTemperature(TModel.TripleLiquid.Pressure), TModel.MeltingTemperature(TModel.Critical.Pressure))
        : Temperature.FromKelvin(Math.BitIncrement(TModel.TripleLiquid.Temperature.Kelvin));

    // Above the critical pressure CoolProp 8 checks liquid against the melting line too (CoolProp 6.4 did not), up to the
    // EOS's pmax: 327.7 K for CO2, 301 K for water (ice VI at 1 GPa). Inverting the line costs more than the PT flash itself
    // (1.1 us for CO2, 6 us for water's four segments), so a state is only checked when it is below a bound on the line:
    // the higher end of the melting temperatures at the ends of its pressure bin, of AboveCriticalBins bins log-spaced from
    // pc to pmax. A melting line has no maximum inside a bin (it rises with p; water's falls along ice Ih and then rises),
    // so the bound holds.
    private const int AboveCriticalBins = 64;
    private static readonly double LogPc = Math.Log(TModel.Critical.Pressure.Pascal);
    private static readonly double BinsPerLogP = AboveCriticalBins / (Math.Log(TModel.LimitPressureMax.Pascal) - LogPc);
    private static readonly double[] MeltingBoundAbovePc = HasMeltingLine ? BuildMeltingBoundAbovePc() : [];

    private static double[] BuildMeltingBoundAbovePc()
    {
        var bound = new double[AboveCriticalBins];
        double Tm(int i) => TModel.MeltingTemperature(Pressure.FromPascal(Math.Exp(LogPc + i / BinsPerLogP))).Kelvin;
        for (int i = 0; i < AboveCriticalBins; i++)
            bound[i] = Math.Max(Tm(i), Tm(i + 1));
        return bound;
    }

    /// <summary>
    /// Whether (T, p) may lie below the melting line - for a fluid without one, below its triple point - where CoolProp's PT
    /// flash rejects liquid states; false where it certainly does not. In plain doubles: EngineeringUnits.Fast from 2.2.154
    /// on compares quantities within 1e-12 of each other as equal, and T = Ttriple has to be checked.
    /// </summary>
    internal static bool MayBeBelowMeltingLine(Temperature T, Pressure p)
    {
        double t = T.Kelvin, pa = p.Pascal;
        if (!(pa > TModel.Critical.Pressure.Pascal))
            return t < MeltingTemperatureMax.Kelvin;
        if (!HasMeltingLine)
            return false;
        int bin = (int)((Math.Log(pa) - LogPc) * BinsPerLogP);
        return bin >= AboveCriticalBins || t < MeltingBoundAbovePc[Math.Max(bin, 0)];
    }

    /// <summary>
    /// The rounding noise of the EOS's pressure in a dense liquid, as a fluid constant: noise(p) / (rho R T), the
    /// absolute noise of Z = 1 + delta alphaR_delta - a sum of large terms that nearly cancel. Near the triple point the
    /// saturated liquid's Z is tiny (water: 5e-6, isobutane: 1.9e-9, propane: 1.5e-11), so this shows up 1/Z times
    /// larger in its pressure (and in ln(phi), which is why the saturation solver solves for equal Gibbs energies, in
    /// which Z only adds). The saturation solver's and the density solves' tolerances never go below it. Measured once,
    /// at the triple-point liquid, as the scatter of p about a straight line over densities 1e-13 apart - which includes
    /// the pressure step of one ulp of the density. (The scatter of ln(phi) itself is no measure: over that span
    /// isobutane's Z_L changes by a third, and ln(Z_L) is not straight.)
    /// </summary>
    internal static readonly double LiquidPressureNoise;

    static ModelLimits()
    {
        Temperature T = TModel.TripleLiquid.Temperature;
        double rhoL = TModel.BubbleDensity(T).MolesPerCubicMeter;
        double rhoRed = TModel.ReducingMolarDensity.MolesPerCubicMeter;
        double tau = (double)(TModel.ReducingTemperature / T);
        TModel isotherm = TModel.AtTau(tau, Math.Log(tau));

        const int N = 64;
        Span<double> p = stackalloc double[N];
        for (int i = 0; i < N; i++)
        {
            double delta = rhoL * (1 + (i - N / 2) * 1e-13) / rhoRed;
            isotherm.ResidualDelta(delta, out _, out double a1, out _);
            p[i] = delta * (1 + delta * a1); // p / (rhoRed R T)
        }

        LiquidPressureNoise = ScatterAboutLine(p) / (rhoL / rhoRed);
        if (!double.IsFinite(LiquidPressureNoise))
            LiquidPressureNoise = 0;
    }

    // The largest deviation of y[i] from its least-squares line in i
    private static double ScatterAboutLine(ReadOnlySpan<double> y)
    {
        int n = y.Length;
        double mx = (n - 1) / 2.0, my = 0;
        for (int i = 0; i < n; i++)
            my += y[i];
        my /= n;
        double sxy = 0, sxx = 0;
        for (int i = 0; i < n; i++)
        {
            sxy += (i - mx) * (y[i] - my);
            sxx += (i - mx) * (i - mx);
        }
        double slope = sxy / sxx, worst = 0;
        for (int i = 0; i < n; i++)
            worst = Math.Max(worst, Math.Abs(y[i] - (my + slope * (i - mx))));
        return worst;
    }

    // The tables of every fluid close at a critical point; only one measurably below the stated Tc is the EOS's own
    private static Temperature FindSaturationTemperatureMax()
    {
        Temperature tc = TModel.Critical.Temperature;
        Temperature end = TModel.SaturationTemperature(Pressure.FromPascal(double.MaxValue));
        return end < tc - Temperature.FromKelvin(1e-6) ? end : tc;
    }

    private static Temperature FindDensestLiquidTemperature()
    {
        Temperature lo = TModel.TripleLiquid.Temperature;
        Temperature hi = TModel.Critical.Temperature;

        // The usual case, exactly the triple point: the saturated liquid expands from it on
        if (!(TModel.BubbleDensity(lo + Temperature.FromKelvin(1e-3)) > TModel.BubbleDensity(lo)))
            return lo;

        // Otherwise the curve rises to one maximum and then falls to the critical point: golden-section search
        const double InvPhi = 0.6180339887498949;
        Temperature a = lo, b = hi;
        Temperature c = b - InvPhi * (b - a), d = a + InvPhi * (b - a);
        for (int i = 0; i < 80 && (b - a).Kelvin > 1e-9; i++)
        {
            if (TModel.BubbleDensity(c) > TModel.BubbleDensity(d))
                b = d;
            else
                a = c;
            c = b - InvPhi * (b - a);
            d = a + InvPhi * (b - a);
        }
        return 0.5 * (a + b);
    }
}
