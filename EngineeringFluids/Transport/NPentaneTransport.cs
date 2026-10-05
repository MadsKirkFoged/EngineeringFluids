using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// n-Pentane: CoolProp 6.4.2dev's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its
/// fluid file) - viscosity QuinonesCisneros-JPCB-2006, thermal conductivity Vassiliou-JPCRD-2015-pentanes, surface tension Mulero-JPCRD-2012.
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class NPentaneTransport
{
    /// <summary>QuinonesCisneros-JPCB-2006</summary>
    public static readonly ViscosityModel Viscosity = new(
        ViscosityDilute.PowersOfTr(
            a: [0.0000176805, -0.0000556942, 0.0000487177, 0.0],
            t: [0, 0.25, 0.5, 0.75],
            reducingTemperature: Temperature.FromKelvin(469.7)),
        null,
        ViscosityHigherOrder.FrictionTheory(
            T_reduce: Temperature.FromKelvin(469.7), c1: 1, c2: 1,
            Ai: [-5.08307e-8, -1.07e-8, 0.0],
            Aa: [1.08193e-8, -4.71699e-8, 0], Na: 1,
            Ar: [1.21502e-7, -9.84766e-8, 0.0], Nr: 1,
            Aaa: [-2.10025e-13, -1.56583e-12, 0.0], Naa: 3,
            Arr: null, Adrdr: [1.98521e-11, 2.05972e-12, 0.0], Nrr: 3,
            Aii: [-1.18487e-10, 1.69571e-10, 0.0], Nii: 3));

    /// <summary>Vassiliou-JPCRD-2015-pentanes</summary>
    public static readonly ConductivityModel Conductivity = new(
        ConductivityDilute.RatioOfPolynomials(
            A: [-0.00396685, 0.0353805, 0.00511554, -0.108585, 0.179573, 0.0392128],
            n: [0, 1, 2, 3, 4, 5],
            B: [2.71636, -5.76265, 6.77885, -0.59135, 1],
            m: [0, 1, 2, 3, 4],
            T_reducing: Temperature.FromKelvin(469.7)),
        ConductivityResidual.Polynomial(
            B: [0.000776054, 0.00797696, 0.117655, -0.0785888, -0.133101, 0.0916089, 0.0534026, -0.0370431, -0.0068793, 0.0050962],
            t: [0, -1, 0, -1, 0, -1, 0, -1, 0, -1],
            d: [1, 1, 2, 2, 3, 3, 4, 4, 5, 5],
            T_reducing: Temperature.FromKelvin(469.7), rhomass_reducing: Density.FromKilogramPerCubicMeter(232.0)),
        ConductivityCritical.SimplifiedOlchowySengers(
            reducingTemperature: Temperature.FromKelvin(469.7), reducingMolarDensity: Molarity.FromMolesPerCubicMeter(3210),
            reducingPressure: Pressure.FromPascal(3367518.990389116), qD: 1497005988.0239526, zeta0: 2.27e-10, GAMMA: 0.058, gamma: 1.239, R0: 1.02));

    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.08015, 0.004384, -0.03437],
        n: [1.408, 1.031, 1.818],
        Tc: Temperature.FromKelvin(469.7));
}
