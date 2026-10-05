using EngineeringFluids.Helmholtz;
using EngineeringUnits.Fast;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Everything fluid-specific about a pure fluid described by a Helmholtz equation of state: its constants, the EOS
/// itself, the saturation ancillaries the fast flashes read, and its transport correlations. One struct per fluid
/// implements it (see <see cref="AmmoniaModel"/>); <see cref="HelmholtzFluid{TModel}"/> and the solvers are generic over
/// it.
/// </summary>
/// <remarks>
/// The members are static abstract and the model is a struct, so the JIT compiles the state class and every solver
/// separately per fluid with the model's code inlined: there is no virtual dispatch and no per-fluid lookup at runtime.
/// <para>
/// The instance members are the fixed-temperature fast path of the density solvers: <see cref="AtTau"/> computes every
/// tau-only factor of the residual Helmholtz energy once, and the instance then evaluates alphaR and its delta
/// derivatives along that isotherm at the cost of the delta-dependent factors only.
/// </para>
/// </remarks>
public interface IHelmholtzModel<TSelf> where TSelf : struct, IHelmholtzModel<TSelf>
{
    // ---------------------------
    // Constants
    // ---------------------------
    static abstract SpecificPoint Critical { get; }
    static abstract SpecificPoint TripleLiquid { get; }
    static abstract SpecificPoint TripleVapor { get; }
    static abstract MolarMass MolarMass { get; }
    static abstract MolarEntropy GasConstant { get; }

    /// <summary>tau = ReducingTemperature / T</summary>
    static abstract Temperature ReducingTemperature { get; }

    /// <summary>delta = rhomolar / ReducingMolarDensity</summary>
    static abstract Molarity ReducingMolarDensity { get; }

    /// <summary>The highest temperature of the EOS's range of validity (as CoolProp states it)</summary>
    static abstract Temperature LimitTemperatureMax { get; }

    /// <summary>The highest pressure of the EOS's range of validity (as CoolProp states it)</summary>
    static abstract Pressure LimitPressureMax { get; }

    /// <summary>
    /// The melting temperature at <paramref name="p"/> between the triple-point and critical pressures (where CoolProp
    /// checks the liquid against it), or NaN for a fluid CoolProp has no melting line for.
    /// </summary>
    static abstract Temperature MeltingTemperature(Pressure p);

    // ---------------------------
    // Equation of state
    // ---------------------------

    /// <summary>
    /// The ideal and residual Helmholtz energy and every derivative the properties need, at one (delta, tau).
    /// <paramref name="lnTau"/> is Math.Log(tau), shared by every term.
    /// </summary>
    static abstract void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual);

    /// <summary>The fixed-temperature evaluator at tau (lnTau = Math.Log(tau))</summary>
    static abstract TSelf AtTau(double tau, double lnTau);

    /// <summary>alphaR_delta and alphaR_deltadelta at delta, on the isotherm of <see cref="AtTau"/></summary>
    void ResidualDelta(double delta, out double dDelta, out double dDelta2);

    /// <summary>alphaR, alphaR_delta and alphaR_deltadelta at delta, on the isotherm of <see cref="AtTau"/></summary>
    void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2);

    // ---------------------------
    // Saturation ancillaries (fast fits of the EOS's own saturation dome)
    // ---------------------------
    static abstract Pressure SaturationPressure(Temperature t);
    static abstract Temperature SaturationTemperature(Pressure p);
    static abstract Molarity BubbleDensity(Temperature t);
    static abstract Molarity DewDensity(Temperature t);

    // ---------------------------
    // Transport
    // ---------------------------

    /// <summary>Viscosity at the state's (T, rho) - in two-phase the bulk state, as CoolProp does</summary>
    static abstract DynamicViscosity Viscosity(HelmholtzFluid<TSelf> state);

    /// <summary>Thermal conductivity at the state's (T, rho) - in two-phase the bulk state, as CoolProp does</summary>
    static abstract ThermalConductivity Conductivity(HelmholtzFluid<TSelf> state);

    static abstract ForcePerLength SurfaceTension(Temperature t);
}
