using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// CoolProp 6.4's generic surface tension correlation (ANCILLARIES.surface_tension, SurfaceTensionCorrelation):
/// sigma = sum a_i (1 - T/Tc)^n_i, with the correlation's own Tc.
/// </summary>
public sealed class SurfaceTensionCorrelation
{
    private readonly double[] _a, _n;
    private readonly double _tc;

    /// <param name="a">a_i [N/m]</param>
    /// <param name="n">n_i</param>
    /// <param name="Tc">The correlation's "Tc" (not necessarily the EOS's critical temperature)</param>
    public SurfaceTensionCorrelation(double[] a, double[] n, Temperature Tc)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(n);
        if (n.Length != a.Length)
            throw new ArgumentException("a and n must have the same length.");
        _a = (double[])a.Clone();
        _n = (double[])n.Clone();
        _tc = Tc.Kelvin;
    }

    /// <summary>The correlation's critical temperature</summary>
    public Temperature CriticalTemperature => Temperature.FromKelvin(_tc);

    /// <summary>
    /// Surface tension at a saturation temperature: 0 at Tc, NaN above it (where CoolProp throws "Must be saturated state").
    /// </summary>
    public ForcePerLength Evaluate(Temperature temperature)
    {
        double T = temperature.Kelvin;
        if (T > _tc)
            return ForcePerLength.FromNewtonPerMeter(double.NaN);

        // Math.Pow is the C runtime pow CoolProp calls, and the terms are summed from the first as std::accumulate does
        double THETA = 1 - T / _tc;
        double[] a = _a, n = _n;
        double sum = 0.0;
        for (int i = 0; i < a.Length && i < n.Length; i++)
            sum += a[i] * Math.Pow(THETA, n[i]);
        return ForcePerLength.FromNewtonPerMeter(sum);
    }
}
