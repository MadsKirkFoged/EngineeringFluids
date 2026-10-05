using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// Liquid-vapor surface tension of water, Mulero, Cachadina and Parra, J. Phys. Chem. Ref. Data 41 (2012) 043105:
/// sigma = sum a_i * (1 - T/Tc)^n_i with Tc = 647.096 K (CoolProp 6.4's ANCILLARIES.surface_tension of its Water fluid
/// file, evaluated as its SurfaceTensionCorrelation does). This is CoolProp's model, not the IAPWS 2014 release.
/// </summary>
public static class WaterSurfaceTension
{
    private const double Tc = 647.096; // K
    private const double A0 = -0.1306, N0 = 2.471;
    private const double A1 = 0.2151, N1 = 1.233;

    /// <summary>Surface tension at a saturation temperature: 0 at Tc, NaN above it (CoolProp throws there).</summary>
    public static ForcePerLength SurfaceTension(Temperature temperature)
    {
        double T = temperature.Kelvin;
        if (T > Tc)
            return ForcePerLength.FromNewtonPerMeter(double.NaN);

        // Summed a_0 term first, as CoolProp's accumulate does
        double theta = 1 - T / Tc;
        return ForcePerLength.FromNewtonPerMeter(A0 * Math.Pow(theta, N0) + A1 * Math.Pow(theta, N1));
    }
}
