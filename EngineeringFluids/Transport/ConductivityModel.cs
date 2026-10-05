using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// A fluid's thermal conductivity as CoolProp 6.4 composes it from the TRANSPORT.conductivity block of its fluid file:
/// lambda = dilute + residual + critical, summed in that order (HelmholtzEOSMixtureBackend::calc_conductivity_contributions
/// / calc_conductivity; its "initial_density" slot is 0 for these models).
/// </summary>
/// <remarks>
/// A fluid declares one instance (static readonly) from its coefficients, and its
/// <see cref="IHelmholtzModel{TSelf}.Conductivity"/> returns <c>Model.Evaluate(state)</c>. Most forms need only
/// (T, rho); the Olchowy-Sengers enhancement also reads the EOS (cp, cv, the viscosity, alphar derivatives at the state
/// and on its reference isotherm), polynomial_and_exponential and eta0_and_poly the EOS's tau/delta, and Ethane's dilute
/// form d2alpha0/dtau2.
/// </remarks>
public sealed class ConductivityModel
{
    public ConductivityDilute Dilute { get; }
    public ConductivityResidual Residual { get; }
    public ConductivityCritical Critical { get; }

    public ConductivityModel(ConductivityDilute dilute, ConductivityResidual residual, ConductivityCritical critical)
    {
        Dilute = dilute ?? throw new ArgumentNullException(nameof(dilute));
        Residual = residual ?? throw new ArgumentNullException(nameof(residual));
        Critical = critical ?? throw new ArgumentNullException(nameof(critical));
    }

    /// <summary>The thermal conductivity at the state's (T, rho)</summary>
    public ThermalConductivity Evaluate<TModel>(HelmholtzFluid<TModel> state) where TModel : struct, IHelmholtzModel<TModel>
        => ThermalConductivity.FromWattPerMeterKelvin(Evaluate(new HelmholtzTransportState<TModel>(state)));

    /// <summary>The thermal conductivity [W/m/K]</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        Contributions(in state, out double dilute, out double residual, out double critical);
        return dilute + residual + critical;
    }

    /// <summary>The contributions [W/m/K], as CoolProp's conductivity_contributions</summary>
    public void Contributions<TState>(in TState state, out double dilute, out double residual, out double critical)
        where TState : struct, ITransportState
    {
        dilute = Dilute.Evaluate(in state);
        residual = Residual.Evaluate(in state);
        critical = Critical.Evaluate(in state);
    }
}
