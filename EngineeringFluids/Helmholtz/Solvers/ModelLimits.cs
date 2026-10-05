using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;

namespace EngineeringFluids.Helmholtz.Solvers;

/// <summary>Per-fluid facts the solvers derive once from the model (computed on first use, then shared).</summary>
internal static class ModelLimits<TModel> where TModel : struct, IHelmholtzModel<TModel>
{
    /// <summary>
    /// Where the saturated liquid is densest (by the bubble-density ancillary): the triple point for most fluids, about
    /// 4 C for water. Between the triple point and here the saturated-liquid density RISES with temperature.
    /// </summary>
    internal static readonly Temperature DensestLiquidTemperature = FindDensestLiquidTemperature();

    /// <summary>Whether the model has a melting line (CoolProp then checks liquid states against it)</summary>
    internal static readonly bool HasMeltingLine = TModel.MeltingTemperature(TModel.Critical.Pressure).HasValue();

    /// <summary>
    /// The highest melting temperature between the triple-point and critical pressures (melting lines are monotonic, so
    /// it is at one end): any state at or above it is above the melting line, without evaluating it.
    /// </summary>
    internal static readonly Temperature MeltingTemperatureMax = HasMeltingLine
        ? Temperature.Max(TModel.MeltingTemperature(TModel.TripleLiquid.Pressure), TModel.MeltingTemperature(TModel.Critical.Pressure))
        : Temperature.FromKelvin(double.NaN);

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
