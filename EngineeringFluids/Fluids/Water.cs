using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Ancillary;
using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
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
    // The states CoolProp's Water.json tabulates
    private static readonly SpecificPoint CriticalPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(647.096),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(37549.461223920865),
        Pressure = Pressure.FromPascal(22064000.0),
        MolarDensity = Molarity.FromMolesPerCubicMeter(17873.72799560906),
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
    public static Pressure SaturationPressure(Temperature t) => WaterAncillary.SaturationPressure(t);
    public static Temperature SaturationTemperature(Pressure p) => WaterAncillary.SaturationTemperature(p);
    public static Molarity BubbleDensity(Temperature t) => WaterAncillary.BubbleDensity(t);
    public static Molarity DewDensity(Temperature t) => WaterAncillary.DewDensity(t);

    // ---------------------------
    // Transport
    // ---------------------------
    public static DynamicViscosity Viscosity(HelmholtzFluid<WaterModel> state) => WaterViscosity.Viscosity(state);
    public static ThermalConductivity Conductivity(HelmholtzFluid<WaterModel> state) => WaterThermalConductivity.Conductivity(state);
    public static ForcePerLength SurfaceTension(Temperature t) => WaterSurfaceTension.SurfaceTension(t);
}
