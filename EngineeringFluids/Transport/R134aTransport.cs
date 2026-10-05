using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// R134a: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Huber-IECR-2003, thermal conductivity McLinden-IJR-2000, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class R134aTransport
{
    /// <summary>Huber-IECR-2003</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CollisionIntegral(
            a: [0.355404, -0.464337, 0.0257353],
            t: [0, 1, 2],
            C: 2.1357e-8, molarMass: MolarMass.FromKilogramPerMole(0.102031),
            sigmaEta: Length.FromMeter(4.68932e-10), epsilonOverK: Temperature.FromKelvin(299.363)),
        ViscosityInitialDensity.RainwaterFriend(
            b: [-19.572881, 219.73999, -1015.3226, 2471.01251, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158],
            t: [0, -0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -2.5, -5.5],
            sigmaEta: Length.FromMeter(4.68932e-10), epsilonOverK: Temperature.FromKelvin(299.363)),
        ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
            T_reduce: Temperature.FromKelvin(374.21), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(5017.053),
            a: [-0.0000206900719, 3.56029549e-7, 0.00000211101816, 0.0000139601415, -0.0000045643502, -0.00000351593275],
            d1: [1, 2, 2, 2, 2, 3],
            t1: [0, 6, 2, 0.5, -2, 0],
            gamma: [0, 0, 0, 0, 0, 0],
            l: [1, 1, 1, 1, 1, 1],
            f: [0.00021476332], d2: [0], t2: [0],
            g: [3.163695636], h: [0],
            p: [1, -0.0890173375, 0.100035295], q: [0, -1, -2]));

    /// <summary>McLinden-IJR-2000</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.RatioOfPolynomials(
            A: [-0.0105248, 0.0000800982],
            n: [0, 1],
            B: [1.0],
            m: [0],
            T_reducing: Temperature.FromKelvin(1)),
        ConductivityResidual.Polynomial(
            B: [0.00377406093, 0.010534223865, -0.002952794565, 0.00128672592],
            t: [0, 0, 0, 0],
            d: [1, 2, 3, 4],
            T_reducing: Temperature.FromKelvin(1), rhomass_reducing: Density.FromKilogramPerCubicMeter(515.249968352)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(374.18), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(4978.830171000001),
            reducingPressure: Pressure.FromPascal(4059280), qD: 1892020000.0, zeta0: 1.94e-10, GAMMA: 0.0496, gamma: 1.239, R0: 1.03));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.05801],
        n: [1.241],
        Tc: Temperature.FromKelvin(374.21));
}
