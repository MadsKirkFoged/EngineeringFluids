using EngineeringFluids.Fluids;
using System;
using System.Threading;

namespace EngineeringFluids.Transport;

/// <summary>
/// <see cref="ITransportState"/> of a <see cref="HelmholtzFluid{TModel}"/>: the state's own cached values, and the EOS of
/// <typeparamref name="TModel"/> for the reference isotherm of the critical enhancement.
/// </summary>
/// <remarks>
/// In two-phase these are the bulk values (saturation temperature, mixture density) - CoolProp evaluates transport
/// properties at the bulk state too. <see cref="Pressure"/> is then the saturation pressure, as CoolProp's p().
/// </remarks>
public readonly struct HelmholtzTransportState<TModel> : ITransportState where TModel : struct, IHelmholtzModel<TModel>
{
    private readonly HelmholtzFluid<TModel> _state;

    public HelmholtzTransportState(HelmholtzFluid<TModel> state)
    {
        ArgumentNullException.ThrowIfNull(state);
        _state = state;
    }

    public double Temperature => _state.Temperature.Kelvin;
    public double MolarDensity => _state.MolarDensity.MolesPerCubicMeter;
    public double MassDensity => _state.Density.KilogramPerCubicMeter;
    public double Tau => _state.Tau;
    public double Delta => _state.Delta;
    public double Pressure => _state.Pressure.Pascal;

    // dp/dT|rho = rho R (1 + delta alphar_delta - delta tau alphar_deltatau)
    public double DpDTConstantDensity
    {
        get
        {
            double delta = _state.Delta, tau = _state.Tau;
            return MolarDensity * GasConstant * (1 + delta * _state.AlphaR_dDelta - delta * tau * _state.AlphaR_dDeltadTau);
        }
    }

    public double GasConstant => _state.GasConstant.JoulePerMoleKelvin;
    public double MolarCp => _state.MolarCp.JoulePerMoleKelvin;
    public double MolarCv => _state.MolarCv.JoulePerMoleKelvin;
    public double Viscosity => _state.DynamicViscosity.PascalSecond;
    public double Alpha0_dTau2 => _state.Alpha0_dTau2;
    public double AlphaR => _state.AlphaR;
    public double AlphaR_dTau => _state.AlphaR_dTau;
    public double AlphaR_dDelta => _state.AlphaR_dDelta;
    public double AlphaR_dDelta2 => _state.AlphaR_dDelta2;

    public void AlphaR_DeltaDerivativesAtTau(double tau, out double dDelta, out double dDelta2)
        => ReferenceIsotherm.Get(tau).ResidualDelta(_state.Delta, out dDelta, out dDelta2);

    // The model's fixed-temperature evaluator (TModel.AtTau: every tau-only factor of the residual terms) for the
    // isotherm last asked for. The critical enhancement always asks for the same reference tau, so after the first call
    // only the delta-dependent factors are evaluated - the same numbers as evaluating AtTau every time, at a fraction of
    // the cost. Entries are immutable once published; threads that race to replace one compute identical values.
    private sealed class ReferenceIsotherm
    {
        private static ReferenceIsotherm? _last;

        private readonly double _tau;
        private TModel _model; // not readonly: called by reference, no defensive copy of the struct

        private ReferenceIsotherm(double tau)
        {
            _tau = tau;
            _model = TModel.AtTau(tau, Math.Log(tau));
        }

        public static ReferenceIsotherm Get(double tau)
        {
            ReferenceIsotherm? entry = Volatile.Read(ref _last);
            if (entry is null || entry._tau != tau)
            {
                entry = new ReferenceIsotherm(tau);
                Volatile.Write(ref _last, entry);
            }
            return entry;
        }

        public void ResidualDelta(double delta, out double dDelta, out double dDelta2) => _model.ResidualDelta(delta, out dDelta, out dDelta2);
    }
}
