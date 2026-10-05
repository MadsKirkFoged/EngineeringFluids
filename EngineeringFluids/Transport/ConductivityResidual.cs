using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The residual (background) thermal conductivity [W/m/K]: CoolProp 6.4's TRANSPORT.conductivity.residual forms
/// (TransportRoutines::conductivity_residual_*).
/// </summary>
public sealed class ConductivityResidual
{
    private enum Kind : byte { Polynomial, PolynomialAndExponential }

    private readonly Kind _kind;
    private readonly PowerTerms? _terms;
    private readonly PowerSum? _deltaOnly; // polynomial with every t = 0: a polynomial in delta alone
    private readonly double _tReducing, _rhoReducing;

    private ConductivityResidual(Kind kind, PowerTerms? terms, PowerSum? deltaOnly, double tReducing, double rhoReducing)
    {
        _kind = kind;
        _terms = terms;
        _deltaOnly = deltaOnly;
        _tReducing = tReducing;
        _rhoReducing = rhoReducing;
    }

    /// <summary>
    /// "polynomial": sum B_i tau^t_i delta^d_i, tau = T_reducing/T, delta = rho_mass/rhomass_reducing.
    /// </summary>
    /// <remarks>When every t_i is 0 (tau^0 = 1) the sum is a polynomial in delta and is evaluated by Horner's rule.</remarks>
    public static ConductivityResidual Polynomial(double[] B, double[] t, double[] d, Temperature T_reducing, Density rhomass_reducing)
    {
        ArgumentNullException.ThrowIfNull(B);
        ArgumentNullException.ThrowIfNull(t);
        bool tauFree = t.Length >= B.Length;
        for (int i = 0; i < B.Length && tauFree; i++)
            tauFree = t[i] == 0;

        return new ConductivityResidual(Kind.Polynomial,
            tauFree ? null : new PowerTerms(B, t, d),
            tauFree ? new PowerSum(B, d) : null,
            T_reducing.Kelvin, rhomass_reducing.KilogramPerCubicMeter);
    }

    /// <summary>
    /// "polynomial_and_exponential": sum A_i tau^t_i delta^d_i exp(-gamma_i delta^l_i) with the EOS's tau and delta
    /// (CoolProp ignores the T_reducing/rhomass_reducing the fluid file lists for this form).
    /// </summary>
    public static ConductivityResidual PolynomialAndExponential(double[] A, double[] t, double[] d, double[] gamma, double[] l)
    {
        ArgumentNullException.ThrowIfNull(gamma);
        var minusGamma = new double[gamma.Length];
        for (int i = 0; i < gamma.Length; i++)
            minusGamma[i] = -gamma[i];
        return new ConductivityResidual(Kind.PolynomialAndExponential, new PowerTerms(A, t, d, minusGamma, l, expOfX: false), null, double.NaN, double.NaN);
    }

    /// <summary>The contribution [W/m/K] at the state</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        switch (_kind)
        {
            case Kind.Polynomial:
            {
                double delta = state.MassDensity / _rhoReducing;
                if (_deltaOnly is not null)
                    return _deltaOnly.Evaluate(delta);
                return _terms!.Evaluate(_tReducing / state.Temperature, delta);
            }
            case Kind.PolynomialAndExponential:
                return _terms!.Evaluate(state.Tau, state.Delta);
            default:
                throw new InvalidOperationException($"Unknown residual conductivity form {_kind}.");
        }
    }
}
