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

    /// <summary>
    /// The rounding noise of the EOS's pressure and ln(phi) in a dense liquid, as fluid constants: noise(p) / (rho R T)
    /// and noise(ln phi) * Z. Near the triple point the compressibility Z = p / (rho R T) of a saturated liquid is tiny
    /// (water: 5e-6), so the rounding of the sum 1 + delta alphaR_delta - large terms that nearly cancel - shows up 1/Z
    /// times larger in ln(phi): for water 4.5e-8 at its triple point, against 1.1e-10 for ammonia. The saturation
    /// solver cannot converge below these, so its tolerances never go below them. Measured once, at the triple-point
    /// liquid, as the scatter of p and ln(phi) about a straight line over densities 1e-13 apart.
    /// </summary>
    internal static readonly double LiquidPressureNoise, LiquidLnPhiNoise;

    static ModelLimits()
    {
        Temperature T = TModel.TripleLiquid.Temperature;
        double rhoL = TModel.BubbleDensity(T).MolesPerCubicMeter;
        double rhoRed = TModel.ReducingMolarDensity.MolesPerCubicMeter;
        double tau = (double)(TModel.ReducingTemperature / T);
        TModel isotherm = TModel.AtTau(tau, Math.Log(tau));

        const int N = 64;
        Span<double> p = stackalloc double[N], lnPhi = stackalloc double[N];
        double z0 = 1;
        for (int i = 0; i < N; i++)
        {
            double delta = rhoL * (1 + (i - N / 2) * 1e-13) / rhoRed;
            isotherm.ResidualDelta(delta, out double ar, out double a1, out _);
            double z = 1 + delta * a1;
            p[i] = delta * z; // p / (rhoRed R T)
            lnPhi[i] = ar + delta * a1 - Math.Log(z);
            if (i == N / 2)
                z0 = z;
        }

        LiquidPressureNoise = ScatterAboutLine(p) / (rhoL / rhoRed);
        LiquidLnPhiNoise = ScatterAboutLine(lnPhi) * Math.Abs(z0);
        if (!double.IsFinite(LiquidPressureNoise) || !double.IsFinite(LiquidLnPhiNoise))
            LiquidPressureNoise = LiquidLnPhiNoise = 0;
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
