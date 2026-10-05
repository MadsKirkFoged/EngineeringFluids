using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Ancillary;
using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Ammonia (R717): the Gao et al. (2020) Helmholtz equation of state, with CoolProp's transport models.
/// See <see cref="HelmholtzFluid{TModel}"/> for the state and its properties.
/// </summary>
public class Ammonia : HelmholtzFluid<AmmoniaModel>
{
}

/// <summary>The ammonia model: Gao et al. (2020) EOS as CoolProp 6.4 has it, Fenghour viscosity, Tufeu conductivity, Mulero surface tension.</summary>
public readonly struct AmmoniaModel : IHelmholtzModel<AmmoniaModel>
{
    private static readonly SpecificPoint CriticalPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(405.56),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(21501.16668203028),
        Pressure = Pressure.FromPascal(11363400),
        MolarDensity = Molarity.FromMolesPerCubicMeter(13696),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(68.56438502935785)
    };

    private static readonly SpecificPoint TripleLiquidPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(195.495),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(0.14111811220522047),
        Pressure = Pressure.FromPascal(6091.2231081315085),
        MolarDensity = Molarity.FromMolesPerCubicMeter(43035.33929207322),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(-1.9440525067083775e-06)
    };

    private static readonly SpecificPoint TripleVaporPoint = new SpecificPoint()
    {
        Temperature = Temperature.FromKelvin(195.495),
        MolarEnthalpy = MolarEnergy.FromJoulePerMole(25279.492873914965),
        Pressure = Pressure.FromPascal(6091.223108650368),
        MolarDensity = Molarity.FromMolesPerCubicMeter(3.763506027681136),
        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin(129.30945229032756),
    };

    private static readonly MolarMass MolarMassValue = MolarMass.FromKilogramPerMole(0.01703052);
    private static readonly MolarEntropy GasConstantValue = MolarEntropy.FromJoulePerMoleKelvin(8.3144598);
    private static readonly Temperature ReducingTemperatureValue = Temperature.FromKelvin(405.56);
    private static readonly Molarity ReducingMolarDensityValue = Molarity.FromMolesPerCubicMeter(13696);

    // The range of the Gao et al. 2020 EOS as CoolProp states it
    private static readonly Temperature LimitTemperatureMaxValue = Temperature.FromKelvin(725);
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

    // CoolProp has no melting line for ammonia
    public static Temperature MeltingTemperature(Pressure p) => Temperature.FromKelvin(double.NaN);

    // ---------------------------
    // Equation of state
    // ---------------------------
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual)
    {
        IdealDerivatives lead = IdealGasHelmholtzLead.Derivatives(delta, tau);
        IdealDerivatives logTau = IdealHelmholtzLogTau.Derivatives(delta, tau, lnTau);
        IdealDerivatives planckEinstein = IdealHelmholtzPlanckEinstein.Derivatives(delta, tau);

        ResidualDerivatives power = ResidualHelmholtzPower.Derivatives(delta, tau, lnTau);
        ResidualDerivatives gaussian = ResidualHelmholtzGaussian.Derivatives(delta, tau, lnTau);
        ResidualDerivatives gaoB = ResidualHelmholtzGaoB.Derivatives(delta, tau, lnTau);

        ideal = new IdealDerivatives(
            lead.Value + logTau.Value + planckEinstein.Value,
            lead.dTau + logTau.dTau + planckEinstein.dTau,
            lead.dTau2 + logTau.dTau2 + planckEinstein.dTau2);

        residual = new ResidualDerivatives(
            power.Value + gaussian.Value + gaoB.Value,
            power.dDelta + gaussian.dDelta + gaoB.dDelta,
            power.dTau + gaussian.dTau + gaoB.dTau,
            power.dDelta2 + gaussian.dDelta2 + gaoB.dDelta2,
            power.dTau2 + gaussian.dTau2 + gaoB.dTau2,
            power.dDeltadTau + gaussian.dDeltadTau + gaoB.dDeltadTau);
    }

    // Fixed-temperature evaluator: the tau-only factors of each residual term class
    private readonly ResidualHelmholtzPower.TauCache _power;
    private readonly ResidualHelmholtzGaussian.TauCache _gaussian;
    private readonly ResidualHelmholtzGaoB.TauCache _gaoB;

    private AmmoniaModel(double tau, double lnTau)
    {
        _power = new ResidualHelmholtzPower.TauCache(tau, lnTau);
        _gaussian = new ResidualHelmholtzGaussian.TauCache(tau, lnTau);
        _gaoB = new ResidualHelmholtzGaoB.TauCache(tau, lnTau);
    }

    public static AmmoniaModel AtTau(double tau, double lnTau) => new AmmoniaModel(tau, lnTau);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void ResidualDelta(double delta, out double dDelta, out double dDelta2)
    {
        ResidualHelmholtzPower.alphaR_dDelta_dDelta2(delta, in _power, out double p1, out double p2);
        ResidualHelmholtzGaussian.alphaR_dDelta_dDelta2(delta, in _gaussian, out double g1, out double g2);
        ResidualHelmholtzGaoB.alphaR_dDelta_dDelta2(delta, in _gaoB, out double b1, out double b2);

        dDelta = p1 + g1 + b1;
        dDelta2 = p2 + g2 + b2;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2)
    {
        ResidualHelmholtzPower.alphaR_dDelta_dDelta2(delta, in _power, out double v0, out double d10, out double d20);
        ResidualHelmholtzGaussian.alphaR_dDelta_dDelta2(delta, in _gaussian, out double v1, out double d11, out double d21);
        ResidualHelmholtzGaoB.alphaR_dDelta_dDelta2(delta, in _gaoB, out double v2, out double d12, out double d22);

        value = v0 + v1 + v2;
        dDelta = d10 + d11 + d12;
        dDelta2 = d20 + d21 + d22;
    }

    // ---------------------------
    // Saturation ancillaries
    // ---------------------------
    public static Pressure SaturationPressure(Temperature t) => AmmoniaSaturationPressure.Pressure(t);
    public static Temperature SaturationTemperature(Pressure p) => AmmoniaSaturationTemperature.Temperature(p);
    public static Molarity BubbleDensity(Temperature t) => AmmoniaBubbleDensity.Density(t);
    public static Molarity DewDensity(Temperature t) => AmmoniaDewDensity.Density(t);

    // ---------------------------
    // Transport
    // ---------------------------
    public static DynamicViscosity Viscosity(HelmholtzFluid<AmmoniaModel> state) => AmmoniaViscosity.Viscosity(state.Temperature, state.MolarDensity);
    public static ThermalConductivity Conductivity(HelmholtzFluid<AmmoniaModel> state) => AmmoniaThermalConductivity.Conductivity(state.Temperature, state.Density);
    public static ForcePerLength SurfaceTension(Temperature t) => AmmoniaSurfaceTension.SurfaceTension(t);
}
