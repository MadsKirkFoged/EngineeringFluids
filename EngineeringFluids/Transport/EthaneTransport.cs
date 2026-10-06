using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// Ethane: CoolProp 8.0.0's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Friend-JPCRD-1991, thermal conductivity Friend-JPCRD-1991, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class EthaneTransport
{
    /// <summary>Friend-JPCRD-1991</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.Ethane,
        null,
        ViscosityHigherOrder.Ethane);

    /// <summary>Friend-JPCRD-1991</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.Ethane(Viscosity.Dilute),
        ConductivityResidual.Polynomial(
            B: [0.0042448708279092, 0.012149218819710001, -0.00011755611350154, -0.00034524130817994, 0.0009666869231454, 0.010536403039518, -0.0033184300792206],
            t: [0, 0, 0, 0, 0, 1.5, 1],
            d: [1, 2, 3, 4, 5, 1, 3],
            T_reducing: Temperature.FromKelvin(305.33), rhomass_reducing: Density.FromKilogramPerCubicMeter(206.5809)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(305.322), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(6856.886685),
            reducingPressure: Pressure.FromPascal(4872200), qD: 1834862385.3, zeta0: 1.9e-10, GAMMA: 0.0563, gamma: 1.242, R0: 1.03));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.07602, -0.02912],
        n: [1.32, 1.676],
        Tc: Temperature.FromKelvin(305.322));
}
