using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// CarbonDioxide: CoolProp 8.0.0's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity Laesecke-JPCRD-2017-CO2, thermal conductivity Huber-JPCRD-2016-CO2, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class CarbonDioxideTransport
{
    /// <summary>Laesecke-JPCRD-2017-CO2</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.CarbonDioxideLaesecke2017,
        ViscosityInitialDensity.RainwaterFriend(
            b: [-19.572881, 219.73999, -1015.3226, 2471.0125, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158],
            t: [0.0, -0.25, -0.5, -0.75, -1.0, -1.25, -1.5, -2.5, -5.5],
            sigmaEta: Length.FromMeter(3.78421e-10), epsilonOverK: Temperature.FromKelvin(200.76)),
        ViscosityHigherOrder.CarbonDioxideLaesecke2017(
            tripleTemperature: Temperature.FromKelvin(216.592), eosMolarMass: MolarMass.FromKilogramPerMole(0.0440098),
            gasConstant: MolarEntropy.FromJoulePerMoleKelvin(8.31451)));

    /// <summary>Huber-JPCRD-2016-CO2</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.CarbonDioxideHuber2016,
        ConductivityResidual.Polynomial(
            B: [0.0100128, 0.0560488, -0.081162, 0.0624337, -0.0206336, 0.00253248, 0.00430829, -0.0358563, 0.067148, -0.0522855, 0.0174571, -0.00196414],
            t: [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0],
            d: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            T_reducing: Temperature.FromKelvin(304.1282), rhomass_reducing: Density.FromKilogramPerCubicMeter(467.6)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(304.1282), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(10624.9063),
            reducingPressure: Pressure.FromPascal(7377300), qD: 2500000000.0, zeta0: 1.5e-10, GAMMA: 0.052, gamma: 1.239, R0: 1.02, T_ref: Temperature.FromKelvin(456.19)));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.07863],
        n: [1.254],
        Tc: Temperature.FromKelvin(304.128));
}
