using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// n-Propane: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Vogel-JPCRD-1998, thermal conductivity Marsh-JCED-2002, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class NPropaneTransport
{
    /// <summary>Vogel-JPCRD-1998</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CollisionIntegral(
            a: [0.25104574, -0.47271238, 0.060836515],
            t: [0, 1, 3],
            C: 2.1357e-8, molarMass: MolarMass.FromKilogramPerMole(0.0440956),
            sigmaEta: Length.FromMeter(4.9748e-10), epsilonOverK: Temperature.FromKelvin(263.88)),
        ViscosityInitialDensity.RainwaterFriend(
            b: [-19.572881, 219.73999, -1015.3226, 2471.01251, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158],
            t: [0, -0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -2.5, -5.5],
            sigmaEta: Length.FromMeter(4.9748e-10), epsilonOverK: Temperature.FromKelvin(263.88)),
        ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
            T_reduce: Temperature.FromKelvin(369.825), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(5000),
            a: [0.0000359873030195, -0.000180512188564, 0.0000877124888223, -0.000105773052525, 0.000205319740877, -0.00012921093261, 0.0000589491587759, -0.0001297400331, 0.0000766280419971, -0.00000959407868475, 0.0000210726986598, -0.0000143971968187],
            d1: [2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5],
            t1: [0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2],
            gamma: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            l: [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
            f: [0.00161688405374], d2: [1], t2: [0],
            g: [2.50053938863, 2.1517543007382997], h: [0, -0.5],
            p: [1], q: [0]));

    /// <summary>Marsh-JCED-2002</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.RatioOfPolynomials(
            A: [-0.00124778, 0.00816371, 0.0199374],
            n: [0, 1, 2],
            B: [1.0],
            m: [0],
            T_reducing: Temperature.FromKelvin(369.85)),
        ConductivityResidual.Polynomial(
            B: [-0.03695, 0.148658, -0.119986, 0.0412431, -0.00486905, 0.0482798, -0.135636, 0.117588, -0.0436911, 0.00616079],
            t: [0, 0, 0, 0, 0, -1, -1, -1, -1, -1],
            d: [1, 2, 3, 4, 5, 1, 2, 3, 4, 5],
            T_reducing: Temperature.FromKelvin(369.82), rhomass_reducing: Density.FromKilogramPerCubicMeter(220.3)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(369.89), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(5000.000000000001),
            reducingPressure: Pressure.FromPascal(4251200), qD: 1395410494.88, zeta0: 1.94e-10, GAMMA: 0.0496, gamma: 1.239, R0: 1.03));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.05334, -0.01748],
        n: [1.235, 4.404],
        Tc: Temperature.FromKelvin(369.89));
}
