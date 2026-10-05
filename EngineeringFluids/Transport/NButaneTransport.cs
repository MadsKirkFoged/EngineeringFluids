using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// n-Butane: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Vogel-HTHP-1999, thermal conductivity Perkins-JCED-2002-nButane, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class NButaneTransport
{
    /// <summary>Vogel-HTHP-1999</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CollisionIntegral(
            a: [0.17067154, -0.48879666, 0.039038856],
            t: [0, 1, 2],
            C: 2.1357e-8, molarMass: MolarMass.FromKilogramPerMole(0.0581222),
            sigmaEta: Length.FromMeter(5.7335e-10), epsilonOverK: Temperature.FromKelvin(280.51)),
        ViscosityInitialDensity.RainwaterFriend(
            b: [-19.572881, 219.73999, -1015.3226, 2471.01251, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158],
            t: [0, -0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -2.5, -5.5],
            sigmaEta: Length.FromMeter(5.7335e-10), epsilonOverK: Temperature.FromKelvin(280.51)),
        ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
            T_reduce: Temperature.FromKelvin(425.125), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(3920),
            a: [-0.0000547737770846, 0.0000580898623034, 0.0000352658446259, -0.0000396682203832, -0.00000183729542151, 0.0, -8.33262985358e-7, 0.00000193837020663],
            d1: [2, 2, 3, 3, 4, 4, 5, 5],
            t1: [0, 1, 0, 1, 0, 1, 0, 1],
            gamma: [0, 0, 0, 0, 0, 0, 0, 0],
            l: [1, 1, 1, 1, 1, 1, 1, 1],
            f: [0.000188075903903], d2: [1], t2: [0],
            g: [2.30873963359, 2.034040372542396], h: [0, -0.5],
            p: [1], q: [0]));

    /// <summary>Perkins-JCED-2002-nButane</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.RatioOfPolynomials(
            A: [0.00162676, 0.000975703, 0.0289887],
            n: [0, 1, 2],
            B: [1.0],
            m: [0],
            T_reducing: Temperature.FromKelvin(425.16)),
        ConductivityResidual.Polynomial(
            B: [-0.0304337, 0.16582, -0.148144, 0.05255, -0.00629367, 0.0418357, -0.147163, 0.133542, -0.0485489, 0.00644307],
            t: [0, 0, 0, 0, 0, -1, -1, -1, -1, -1],
            d: [1, 2, 3, 4, 5, 1, 2, 3, 4, 5],
            T_reducing: Temperature.FromKelvin(425.16), rhomass_reducing: Density.FromKilogramPerCubicMeter(227.8)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(425.125), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(3922.769612987809),
            reducingPressure: Pressure.FromPascal(3796000), qD: 1142400182.0, zeta0: 1.94e-10, GAMMA: 0.0496, gamma: 1.239, R0: 1.03));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.05138],
        n: [1.209],
        Tc: Temperature.FromKelvin(425.125));
}
