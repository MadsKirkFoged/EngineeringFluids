using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The dilute-gas thermal conductivity lambda0 [W/m/K]: CoolProp's TRANSPORT.conductivity.dilute forms
/// (TransportRoutines::conductivity_dilute_*; unchanged from CoolProp 6.4 to 8.0, which adds CO2's Huber form).
/// </summary>
public sealed class ConductivityDilute
{
    private enum Kind : byte { None, RatioOfPolynomials, Eta0AndPoly, Ethane, CarbonDioxideHuber2016 }

    private readonly Kind _kind;
    private readonly PowerSum? _numerator, _denominator;
    private readonly double _tReducing;
    private readonly double _a0;              // eta0_and_poly: A[0]
    private readonly ViscosityDilute? _viscosityDilute;

    private ConductivityDilute(Kind kind, PowerSum? numerator = null, PowerSum? denominator = null, double tReducing = double.NaN,
                               double a0 = double.NaN, ViscosityDilute? viscosityDilute = null)
    {
        _kind = kind;
        _numerator = numerator;
        _denominator = denominator;
        _tReducing = tReducing;
        _a0 = a0;
        _viscosityDilute = viscosityDilute;
    }

    /// <summary>"hardcoded": "none" - no separate dilute part (the residual form includes it)</summary>
    public static ConductivityDilute None { get; } = new(Kind.None);

    /// <summary>
    /// "ratio_of_polynomials": (sum A_i Tr^n_i) / (sum B_i Tr^m_i), Tr = T/T_reducing. As in CoolProp, only the first
    /// A.Length exponents n (and B.Length exponents m) are used.
    /// </summary>
    public static ConductivityDilute RatioOfPolynomials(double[] A, double[] n, double[] B, double[] m, Temperature T_reducing)
        => new(Kind.RatioOfPolynomials, new PowerSum(A, n), new PowerSum(B, m), T_reducing.Kelvin);

    /// <summary>
    /// "eta0_and_poly": A_0 eta0 [uPa s] + sum_{i>=1} A_i tau^t_i, with the fluid's dilute viscosity eta0 and the EOS's tau.
    /// </summary>
    public static ConductivityDilute Eta0AndPoly(double[] A, double[] t, ViscosityDilute viscosityDilute)
    {
        ArgumentNullException.ThrowIfNull(A);
        ArgumentNullException.ThrowIfNull(t);
        ArgumentNullException.ThrowIfNull(viscosityDilute);
        if (A.Length < 1 || t.Length < A.Length)
            throw new ArgumentException("eta0_and_poly needs A[0] and an exponent t[i] for every A[i].");
        return new(Kind.Eta0AndPoly, new PowerSum(A[1..], t[1..A.Length]), a0: A[0], viscosityDilute: viscosityDilute);
    }

    /// <summary>
    /// "hardcoded": "Ethane" - Friend, Ingham and Ely, JPCRD 20 (1991) 275 (TransportRoutines::conductivity_dilute_hardcoded_ethane):
    /// 0.276505e-3 eta0[uPa s] (3.75 - f_int (tau^2 d2alpha0/dtau2 + 1.5)), with the fluid's dilute viscosity
    /// <paramref name="viscosityDilute"/>, the EOS's d2alpha0/dtau2 and (as CoolProp has it) tau = 305.33 K / T.
    /// </summary>
    public static ConductivityDilute Ethane(ViscosityDilute viscosityDilute)
        => new(Kind.Ethane, viscosityDilute: viscosityDilute ?? throw new ArgumentNullException(nameof(viscosityDilute)));

    /// <summary>
    /// "hardcoded": "CarbonDioxideHuberJPCRD2016" - Huber et al., JPCRD 45 (2016) 013102, Eq. 3
    /// (TransportRoutines::conductivity_dilute_hardcoded_CO2_HuberJPCRD2016, CoolProp 8.0):
    /// tau^-0.5 / (L0 + L1 tau + L2 tau^2 + L3 tau^3) mW/m/K with the EOS's tau = T_reducing/T.
    /// </summary>
    public static ConductivityDilute CarbonDioxideHuber2016 { get; } = new(Kind.CarbonDioxideHuber2016);

    /// <summary>lambda0 [W/m/K] at the state</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        switch (_kind)
        {
            case Kind.None:
                return 0.0;
            case Kind.RatioOfPolynomials:
            {
                // x / 1 is x exactly: the common forms with T_reducing = 1 or a denominator of 1 skip those divisions
                double Tr = _tReducing == 1 ? state.Temperature : state.Temperature / _tReducing;
                double numerator = _numerator!.Evaluate(Tr);
                PowerSum denominator = _denominator!;
                if (denominator.IsConstant && denominator.Constant == 1)
                    return numerator;
                return numerator / denominator.Evaluate(Tr);
            }
            case Kind.Eta0AndPoly:
            {
                double eta0_uPas = _viscosityDilute!.Evaluate(state.Temperature) * 1e6;
                // CoolProp adds the polynomial terms one by one onto A[0]*eta0; here they are summed first (a rounding-level difference)
                return _a0 * eta0_uPas + _numerator!.Evaluate(state.Tau);
            }
            case Kind.Ethane:
            {
                double T = state.Temperature;
                const double e_k = 245.0;
                double tau = 305.33 / T, Tstar = T / e_k;
                double fint = 1.7104147 - 0.6936482 / Tstar;
                return 0.276505e-3 * (_viscosityDilute!.Evaluate(T) * 1e6) * (3.75 - fint * (tau * tau * state.Alpha0_dTau2 + 1.5));
            }
            case Kind.CarbonDioxideHuber2016:
            {
                // expression for expression as CoolProp 8.0 (Math.Pow, as CoolProp's pow, for the integer powers too)
                const double l0 = 0.0151874307, l1 = 0.0280674040, l2 = 0.0228564190, l3 = -0.00741624210;
                double tau = state.Tau;
                double lambda_0 = Math.Pow(tau, -0.5) / (l0 + l1 * tau + l2 * Math.Pow(tau, 2) + l3 * Math.Pow(tau, 3)); // mW/m/K
                return lambda_0 / 1000;
            }
            default:
                throw new InvalidOperationException($"Unknown dilute conductivity form {_kind}.");
        }
    }
}
