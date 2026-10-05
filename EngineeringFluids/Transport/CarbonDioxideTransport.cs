using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// CarbonDioxide: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Fenghour-JPCRD-1998, thermal conductivity Scalabrin-JPCRD-2006-CO2, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class CarbonDioxideTransport
{
    /// <summary>Fenghour-JPCRD-1998</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CollisionIntegral(
            a: [0.235156, -0.491266, 0.05211155, 0.05347906, -0.01537102],
            t: [0, 1, 2, 3, 4],
            C: 1.5178953643112789e-7, molarMass: MolarMass.FromKilogramPerMole(0.0440098),
            sigmaEta: Length.FromMeter(1e-9), epsilonOverK: Temperature.FromKelvin(251.196)),
        null,
        ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
            T_reduce: Temperature.FromKelvin(304.1282), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(10624.9),
            a: [0.0000019036541208525784, 0.0000157384720473354, 1.4207809578440785e-7, 6.79058431241662e-8, -3.073298851486757e-8],
            d1: [1, 2, 6, 8, 8],
            t1: [0, 0, 3, 0, 1],
            gamma: [0, 0, 0, 0, 0],
            l: [1, 1, 1, 1, 0],
            f: [0], d2: [1], t2: [0],
            g: [1], h: [0],
            p: [1], q: [0]));

    /// <summary>Scalabrin-JPCRD-2006-CO2</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.None,
        ConductivityResidual.PolynomialAndExponential(
            A: [0.0370597124660408, 0.0007696647124242399, 0.0075538113451464, -0.032416436589335999, 0.078894098855904, 0.0177830586854928, 0.107447563151376, 0.31839746259479997, -0.00082691726160072, 0.0000208460138552248],
            t: [0.0, 0.0, -1.5, 0.0, -1.0, -1.5, -1.5, -1.5, -3.5, -5.5],
            d: [1.0, 5.0, 1.0, 1.0, 2.0, 0.0, 5.0, 9.0, 0.0, 0.0],
            gamma: [0, 0, 0, 5, 5, 5, 5, 5, 5, 5],
            l: [0, 0, 0, 2, 2, 2, 2, 2, 2, 2]),
        ConductivityCritical.CarbonDioxideScalabrin2006);

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.07863],
        n: [1.254],
        Tc: Temperature.FromKelvin(304.128));
}
