using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Ancillary;
using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Water (R718): the IAPWS-95 Helmholtz equation of state (Wagner and Pruss 2002), with the IAPWS 2008 viscosity and
/// IAPWS 2011 thermal conductivity, as CoolProp has them. See <see cref="HelmholtzFluid{TModel}"/> for the state and
/// its properties.
/// </summary>
public class Water : HelmholtzFluid<WaterModel>
{
}

/// <summary>The water model: IAPWS-95, IAPWS 2008 viscosity, IAPWS 2011 conductivity, Mulero (2012) surface tension - as in CoolProp.</summary>
public readonly struct WaterModel : IHelmholtzModel<WaterModel>
{
    // The states as CoolProp 8 has them: the critical point located on the EOS (T, p, rho - its superancillary's Tcrittrue
    // and rhocrittrue; the reducing state stays the tabulated 647.096 K and 17873.728 mol/m3), the triple point as tabulated
    private static readonly SpecificPoint CriticalPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(647.0959999999873),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(37549.461223920865),
        Pressure = Pressure.FromPascal(22063999.999997754),
        MolarDensity = Molarity.FromMolesPerCubicMeter(17873.72794440601),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(79.3940358438747)
    };

    private static readonly SpecificPoint TripleLiquidPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(273.16),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(0.011021389918129065),
        Pressure = Pressure.FromPascal(611.6548008968684),
        MolarDensity = Molarity.FromMolesPerCubicMeter(55496.95513999978),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(-6.248886779394275e-11)
    };

    private static readonly SpecificPoint TripleVaporPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(273.16),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(45054.657349954025),
        Pressure = Pressure.FromPascal(611.6548008968684),
        MolarDensity = Molarity.FromMolesPerCubicMeter(0.2694716052752858),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(164.93862020846)
    };

    private static readonly MolarMass MolarMassValue = MolarMass.FromKilogramPerMole(0.018015268);
    private static readonly MolarEntropy GasConstantValue = MolarEntropy.FromJoulePerMoleKelvin(8.314371357587);
    private static readonly Temperature ReducingTemperatureValue = Temperature.FromKelvin(647.096);
    private static readonly Molarity ReducingMolarDensityValue = Molarity.FromMolesPerCubicMeter(17873.72799560906);

    // The range of IAPWS-95 as CoolProp states it
    private static readonly Temperature LimitTemperatureMaxValue = Temperature.FromKelvin(2000);
    private static readonly Pressure LimitPressureMaxValue = Pressure.FromPascal(1e9);

    public static SpecificPoint Critical => CriticalPoint;
    public static SpecificPoint TripleLiquid => TripleLiquidPoint;
    public static SpecificPoint TripleVapor => TripleVaporPoint;
    public static MolarMass MolarMass => MolarMassValue;
    public static MolarEntropy GasConstant => GasConstantValue;
    public static Temperature ReducingTemperature => ReducingTemperatureValue;
    public static Molarity ReducingMolarDensity => ReducingMolarDensityValue;
    public static Temperature LimitTemperatureMax => LimitTemperatureMaxValue;
    public static Pressure LimitPressureMax => LimitPressureMaxValue;

    // The IAPWS 2011 melting line (IAPWS-Melting-2011), CoolProp's Water.json: ice Ih, III, V and VI. Between the
    // triple-point and critical pressures only the ice Ih segment applies (Tm(pc) = 271.4 K), above pc (where CoolProp 8
    // checks it too) the line falls to 251.165 K at 209 MPa and rises to 301.1 K at 1 GPa; it starts at 611.657 Pa,
    // 0.003 Pa above the EOS triple point, and is taken to end at 273.16 K below that (see MeltingLine.TemperatureBetween).
    private static readonly MeltingLine Melting = new(MeltingLine.Form.PolynomialInTr,
        new MeltingLine.Part(T_0: 273.16, p_0: 611.657, T_min: 273.16, T_max: 251.165, a: [-1195393.37, -80818.3159, -3338.2686], t: [3.0, 25.75, 103.75]),
        new MeltingLine.Part(T_0: 251.165, p_0: 208566000.0, T_min: 251.165, T_max: 256.164, a: [0.299948], t: [60]),
        new MeltingLine.Part(T_0: 256.164, p_0: 350100000.0, T_min: 256.164, T_max: 273.31, a: [1.18721], t: [8]),
        new MeltingLine.Part(T_0: 273.31, p_0: 623400000.0, T_min: 273.31, T_max: 355, a: [1.07476], t: [4.6]));

    public static Temperature MeltingTemperature(Pressure p) => Melting.TemperatureFrom(p, TripleLiquidPoint.Pressure);

    // ---------------------------
    // Equation of state (WaterEos)
    // ---------------------------
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual)
        => WaterEos.Evaluate(delta, tau, lnTau, out ideal, out residual);

    private readonly WaterEos.Isotherm _isotherm;

    private WaterModel(double tau, double lnTau) => _isotherm = new WaterEos.Isotherm(tau, lnTau);

    public static WaterModel AtTau(double tau, double lnTau) => new WaterModel(tau, lnTau);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void ResidualDelta(double delta, out double dDelta, out double dDelta2)
        => _isotherm.ResidualDelta(delta, out dDelta, out dDelta2);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2)
        => _isotherm.ResidualDelta(delta, out value, out dDelta, out dDelta2);

    // ---------------------------
    // Saturation ancillaries
    // ---------------------------
    public static Pressure SaturationPressure(Temperature t) => WaterSaturationPressure.Pressure(t);
    public static Temperature SaturationTemperature(Pressure p) => WaterSaturationTemperature.Temperature(p);
    public static Molarity BubbleDensity(Temperature t) => WaterBubbleDensity.Density(t);
    public static Molarity DewDensity(Temperature t) => WaterDewDensity.Density(t);

    // ---------------------------
    // Transport
    // ---------------------------
    public static DynamicViscosity Viscosity(HelmholtzFluid<WaterModel> state) => WaterViscosity.Viscosity(state);
    public static ThermalConductivity Conductivity(HelmholtzFluid<WaterModel> state) => WaterThermalConductivity.Conductivity(state);
    public static ForcePerLength SurfaceTension(Temperature t) => WaterSurfaceTension.SurfaceTension(t);
}
