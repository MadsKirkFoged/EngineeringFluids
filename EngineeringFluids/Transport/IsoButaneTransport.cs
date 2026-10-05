using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// IsoButane: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Vogel-IJT-2000, thermal conductivity Perkins-JCED-2002-Isobutane, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class IsoButaneTransport
{
    /// <summary>Vogel-IJT-2000</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CollisionIntegral(
            a: [0.53583008, -0.4562963, 0.049911282],
            t: [0, 1, 2],
            C: 2.1357e-8, molarMass: MolarMass.FromKilogramPerMole(0.0581222),
            sigmaEta: Length.FromMeter(4.6445e-10), epsilonOverK: Temperature.FromKelvin(307.55)),
        ViscosityInitialDensity.RainwaterFriend(
            b: [-19.572881, 219.73999, -1015.3226, 2471.01251, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158],
            t: [0, -0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -2.5, -5.5],
            sigmaEta: Length.FromMeter(4.6445e-10), epsilonOverK: Temperature.FromKelvin(307.55)),
        ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
            T_reduce: Temperature.FromKelvin(407.817), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(3860),
            a: [0.000103511763411, -0.000312670896234, 0.000145253750239, -0.000210649894193, 0.000386269696509, -0.000214963015527, 0.00011258036092, -0.000223242033154, 0.000119114788598, -0.00001819097459, 0.0000360438957232, -0.000021396018405],
            d1: [2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5],
            t1: [0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2],
            gamma: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            l: [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
            f: [0.0019403760699], d2: [1], t2: [0],
            g: [2.33859774637, 2.352551508384381], h: [0, -0.5],
            p: [1], q: [0]));

    /// <summary>Perkins-JCED-2002-Isobutane</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.RatioOfPolynomials(
            A: [-0.00237901, 0.0106601, 0.0215811],
            n: [0, 1, 2],
            B: [1.0],
            m: [0],
            T_reducing: Temperature.FromKelvin(407.85)),
        ConductivityResidual.Polynomial(
            B: [-0.0411789, 0.146805, -0.11919, 0.0410226, -0.00488704, 0.0476346, -0.128445, 0.107565, -0.0385968, 0.00520901],
            t: [0, 0, 0, 0, 0, -1, -1, -1, -1, -1],
            d: [1, 2, 3, 4, 5, 1, 2, 3, 4, 5],
            T_reducing: Temperature.FromKelvin(407.85), rhomass_reducing: Density.FromKilogramPerCubicMeter(224.4)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(407.81), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(3879.756788283995),
            reducingPressure: Pressure.FromPascal(3629000), qD: 1520540217.5, zeta0: 1.94e-10, GAMMA: 0.0496, gamma: 1.239, R0: 1.03));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [-0.01639, 0.06121],
        n: [2.102, 1.304],
        Tc: Temperature.FromKelvin(407.81));
}
