using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// A fluid's viscosity as CoolProp 6.4 composes it from the TRANSPORT.viscosity block of its fluid file: either
/// eta = dilute + initial density + higher order (+ critical, which no CoolProp fluid has), summed in that order
/// (HelmholtzEOSMixtureBackend::calc_viscosity_contributions / calc_viscosity), or a whole-property model
/// (<see cref="RhoSr"/>), which CoolProp reports as its "critical" contribution.
/// </summary>
/// <remarks>
/// A fluid declares one instance (static readonly) from its coefficients, and its
/// <see cref="IHelmholtzModel{TSelf}.Viscosity"/> returns <c>Model.Evaluate(state)</c>:
/// <code>
/// private static readonly ViscosityModel ViscosityCorrelation = new(
///     ViscosityDilute.CollisionIntegral(a, t, C, molarMass, sigmaEta, epsilonOverK),
///     ViscosityInitialDensity.RainwaterFriend(b, tb, sigmaEta, epsilonOverK),
///     ViscosityHigherOrder.ModifiedBatschinskiHildebrand(...));
///
/// public static DynamicViscosity Viscosity(HelmholtzFluid&lt;MyModel&gt; state) => ViscosityCorrelation.Evaluate(state);
/// </code>
/// </remarks>
public sealed class ViscosityModel
{
    public ViscosityDilute Dilute { get; }

    /// <summary>The initial-density contribution, or null when the fluid file has none</summary>
    public ViscosityInitialDensity? InitialDensity { get; }

    /// <summary>The higher-order contribution; null for a whole-property model</summary>
    public ViscosityHigherOrder? HigherOrder { get; }

    // rho*sr (Bell 2016): the whole viscosity from the residual entropy scaling of a reference correlation
    private readonly double _rhoSrC, _rhoSrCritical;
    private readonly double[]? _cLiq, _cVap;

    public ViscosityModel(ViscosityDilute dilute, ViscosityInitialDensity? initialDensity, ViscosityHigherOrder higherOrder)
    {
        Dilute = dilute ?? throw new ArgumentNullException(nameof(dilute));
        InitialDensity = initialDensity;
        HigherOrder = higherOrder ?? throw new ArgumentNullException(nameof(higherOrder));
    }

    private ViscosityModel(ViscosityDilute dilute, double C, double[] cLiq, double[] cVap, double rhosrCritical)
    {
        Dilute = dilute;
        _rhoSrC = C;
        _cLiq = cLiq;
        _cVap = cVap;
        _rhoSrCritical = rhosrCritical;
    }

    /// <summary>
    /// "type": "rhosr-CS" (Bell, Purdue 2016; TransportRoutines::viscosity_rhosr): eta = eta0 (1 + C (eta*_ref - 1)), with
    /// ln eta*_ref = psi f_liq(x) + (1 - psi) f_vap(x), psi = 1/(1 + exp(-100 (x - 2))), the cubics f in
    /// x = rho R (tau alphar_tau - alphar) / rhosr_critical (the scaled residual entropy) and eta0 the kinetic-theory
    /// dilute gas (<see cref="ViscosityDilute.KineticTheoryChung"/> when the fluid file gives no sigma_eta/epsilon_over_k).
    /// </summary>
    /// <remarks>As in CoolProp the crossover is at x = 2; the file's "x_crossover" is not read.</remarks>
    public static ViscosityModel RhoSr(double C, double[] c_liq, double[] c_vap, double rhosr_critical, ViscosityDilute kineticTheoryDilute)
    {
        ArgumentNullException.ThrowIfNull(kineticTheoryDilute);
        if (c_liq is not { Length: 4 } || c_vap is not { Length: 4 })
            throw new ArgumentException("c_liq and c_vap must have 4 coefficients.");
        return new ViscosityModel(kineticTheoryDilute, C, (double[])c_liq.Clone(), (double[])c_vap.Clone(), rhosr_critical);
    }

    /// <summary>The viscosity at the state's (T, rho)</summary>
    public DynamicViscosity Evaluate<TModel>(HelmholtzFluid<TModel> state) where TModel : struct, IHelmholtzModel<TModel>
        => DynamicViscosity.FromPascalSecond(Evaluate(new HelmholtzTransportState<TModel>(state)));

    /// <summary>The viscosity [Pa s]</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        if (_cLiq is not null)
            return RhoSrViscosity(in state); // CoolProp: 0 + 0 + 0 + critical
        Contributions(in state, out double dilute, out double initialDensity, out double higherOrder, out _);
        return dilute + initialDensity + higherOrder;
    }

    /// <summary>
    /// The contributions [Pa s] in CoolProp's viscosity_contributions slots: its "residual" is the higher-order part, and
    /// its "critical" is 0 except for a whole-property model, which reports everything there.
    /// </summary>
    public void Contributions<TState>(in TState state, out double dilute, out double initialDensity, out double higherOrder, out double critical)
        where TState : struct, ITransportState
    {
        if (_cLiq is not null)
        {
            dilute = initialDensity = higherOrder = 0;
            critical = RhoSrViscosity(in state);
            return;
        }

        double T = state.Temperature;
        dilute = Dilute.Evaluate(T);
        initialDensity = InitialDensity is null ? 0.0 : InitialDensity.Evaluate(T, state.MolarDensity, dilute);
        higherOrder = HigherOrder!.Evaluate(in state);
        critical = 0;
    }

    // TransportRoutines::viscosity_rhosr, expression for expression
    private double RhoSrViscosity<TState>(in TState state) where TState : struct, ITransportState
    {
        double eta_dilute = Dilute.Evaluate(state.Temperature);

        double x = state.MolarDensity * state.GasConstant * (state.Tau * state.AlphaR_dTau - state.AlphaR) / _rhoSrCritical;
        double psi_liq = 1 / (1 + Math.Exp(-100.0 * (x - 2)));

        double[] cL = _cLiq!, cV = _cVap!;
        double f_liq = cL[0] + x * (cL[1] + x * (cL[2] + x * (cL[3])));
        double f_vap = cV[0] + x * (cV[1] + x * (cV[2] + x * (cV[3])));

        double etastar_ref = Math.Exp(psi_liq * f_liq + (1 - psi_liq) * f_vap);
        double etastar_fluid = 1 + _rhoSrC * (etastar_ref - 1);
        return etastar_fluid * eta_dilute;
    }
}
