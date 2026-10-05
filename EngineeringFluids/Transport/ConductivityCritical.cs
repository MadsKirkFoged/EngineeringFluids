using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The critical enhancement of the thermal conductivity [W/m/K]: CoolProp 6.4's TRANSPORT.conductivity.critical forms
/// (TransportRoutines::conductivity_critical_*).
/// </summary>
public sealed class ConductivityCritical
{
    private enum Kind : byte { None, SimplifiedOlchowySengers, Ammonia, CarbonDioxideScalabrin2006, R123 }

    private const double DoubleEpsilon = 2.220446049250313e-16; // C++ DBL_EPSILON

    private readonly Kind _kind;

    // simplified Olchowy-Sengers, with the constants of CoolProp's expressions folded where its evaluation order allows
    private readonly double _k, _R0, _GAMMA, _zeta0, _qD;
    private readonly double _nuOverGamma;  // nu/gamma
    private readonly double _pcOverRhoc2;  // Pcrit/pow(rhoc, 2)
    private readonly double _tRef, _tauRef;

    private ConductivityCritical(Kind kind) => _kind = kind;

    private ConductivityCritical(double tc, double rhoc, double pc, double qD, double zeta0, double GAMMA, double gamma, double R0,
                                 double nu, double k, double tRef)
        : this(Kind.SimplifiedOlchowySengers)
    {
        _k = k;
        _R0 = R0;
        _GAMMA = GAMMA;
        _zeta0 = zeta0;
        _qD = qD;
        _nuOverGamma = nu / gamma;
        _pcOverRhoc2 = pc / Math.Pow(rhoc, 2);
        _tRef = tRef;
        _tauRef = tc / tRef;
    }

    /// <summary>"hardcoded": "None"</summary>
    public static ConductivityCritical None { get; } = new(Kind.None);

    /// <summary>"hardcoded": "Ammonia" - Tufeu et al. 1984 (TransportRoutines::conductivity_critical_hardcoded_ammonia)</summary>
    public static ConductivityCritical Ammonia { get; } = new(Kind.Ammonia);

    /// <summary>
    /// "hardcoded": "CarbonDioxideScalabrinJPCRD2006" - Scalabrin et al., JPCRD 35 (2006) 1549, Eqs. 5-6
    /// (TransportRoutines::conductivity_critical_hardcoded_CO2_ScalabrinJPCRD2006)
    /// </summary>
    public static ConductivityCritical CarbonDioxideScalabrin2006 { get; } = new(Kind.CarbonDioxideScalabrin2006);

    /// <summary>
    /// "hardcoded": "R123" - 0.486742e-2 exp(-100 (tau - 1)^4 - 7.08535 (delta - 1)^2) with the EOS's tau and delta
    /// (TransportRoutines::conductivity_critical_hardcoded_R123)
    /// </summary>
    public static ConductivityCritical R123 { get; } = new(Kind.R123);

    /// <summary>
    /// "simplified_Olchowy_Sengers": the simplified crossover model of Olchowy and Sengers (Lemmon/Perkins form), as
    /// CoolProp 6.4 evaluates it - including its use of the EOS's reducing state as the critical point, and returning 0
    /// when the reduced susceptibility difference X - X(T_ref) is below 10 DBL_EPSILON.
    /// </summary>
    /// <param name="reducingTemperature">The EOS's STATES.reducing T (CoolProp's Tc here)</param>
    /// <param name="reducingMolarDensity">The EOS's STATES.reducing rhomolar</param>
    /// <param name="reducingPressure">The EOS's STATES.reducing p</param>
    /// <param name="qD">"qD" [1/m] (CoolProp's default 2e9 when the file has none)</param>
    /// <param name="zeta0">"zeta0" [m] (default 1.94e-10)</param>
    /// <param name="GAMMA">"GAMMA" (default 0.0496)</param>
    /// <param name="gamma">"gamma" (default 1.239)</param>
    /// <param name="R0">"R0" (default 1.03)</param>
    /// <param name="T_ref">"T_ref" (default: 1.5 times the reducing temperature)</param>
    /// <remarks>CoolProp does not read nu (0.63) or the Boltzmann constant (1.3806488e-23 J/K) from the fluid file.</remarks>
    public static ConductivityCritical SimplifiedOlchowySengers(
        Temperature reducingTemperature, Molarity reducingMolarDensity, Pressure reducingPressure,
        double qD = 2e9, double zeta0 = 1.94e-10, double GAMMA = 0.0496, double gamma = 1.239, double R0 = 1.03,
        Temperature? T_ref = null)
    {
        double tc = reducingTemperature.Kelvin;
        double tRef = T_ref is { } t ? t.Kelvin : 1.5 * tc;
        return new ConductivityCritical(tc, reducingMolarDensity.MolesPerCubicMeter, reducingPressure.Pascal,
                                        qD, zeta0, GAMMA, gamma, R0, nu: 0.63, k: 1.3806488e-23, tRef);
    }

    /// <summary>The enhancement [W/m/K] at the state</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        switch (_kind)
        {
            case Kind.None:
                return 0.0;
            case Kind.SimplifiedOlchowySengers:
                return OlchowySengers(in state);
            case Kind.Ammonia:
                return AmmoniaThermalConductivity.Critical(state.Temperature, state.MassDensity);
            case Kind.CarbonDioxideScalabrin2006:
                return CarbonDioxideScalabrin(state.Temperature, state.MassDensity);
            case Kind.R123:
            {
                const double a13 = 0.486742e-2, a14 = -100, a15 = -7.08535;
                double tm1 = state.Tau - 1, dm1 = state.Delta - 1, tm1Squared = tm1 * tm1;
                return a13 * Math.Exp(a14 * (tm1Squared * tm1Squared) + a15 * (dm1 * dm1)); // pow(x, 4) as (x^2)^2
            }
            default:
                throw new InvalidOperationException($"Unknown critical conductivity form {_kind}.");
        }
    }

    // TransportRoutines::conductivity_critical_simplified_Olchowy_Sengers, expression for expression
    private double OlchowySengers<TState>(in TState state) where TState : struct, ITransportState
    {
        const double pi = Math.PI;
        double T = state.Temperature, rhomolar = state.MolarDensity, delta = state.Delta, R = state.GasConstant;

        double dp_drho = R * T * (1 + 2 * delta * state.AlphaR_dDelta + delta * delta * state.AlphaR_dDelta2);
        double X = _pcOverRhoc2 * rhomolar / dp_drho;

        state.AlphaR_DeltaDerivativesAtTau(_tauRef, out double dRef, out double d2Ref);
        double dp_drho_ref = R * _tRef * (1 + 2 * delta * dRef + delta * delta * d2Ref);
        double Xref = _pcOverRhoc2 * rhomolar / dp_drho_ref * _tRef / T;
        double num = X - Xref;

        // No critical enhancement if the numerator is negative, zero, or just a tiny bit positive due to roundoff
        if (num < DoubleEpsilon * 10)
            return 0.0;
        double zeta = _zeta0 * Math.Pow(num / _GAMMA, _nuOverGamma); // m

        double cp = state.MolarCp, cv = state.MolarCv, mu = state.Viscosity;
        double qD = _qD;

        double OMEGA_tilde = 2.0 / pi * ((cp - cv) / cp * Math.Atan(zeta * qD) + cv / cp * (zeta * qD));
        double OMEGA_tilde0 = 2.0 / pi * (1.0 - Math.Exp(-1.0 / (1.0 / (qD * zeta) + 1.0 / 3.0 * (zeta * qD) * (zeta * qD) / delta / delta)));

        return rhomolar * cp * _R0 * _k * T / (6 * pi * mu * zeta) * (OMEGA_tilde - OMEGA_tilde0);
    }

    // Scalabrin et al. 2006, Eqs. 5 and 6, as CoolProp writes them (pow(x, 2) as x*x, pow(rhor, 3) as rhor*rhor*rhor)
    private static double CarbonDioxideScalabrin(double T, double rhomass)
    {
        const double nc = 0.775547504e-3 * 4.81384;
        const double a1 = 3.0, a2 = 6.70697, a3 = 0.94604, a4 = 0.30, a5 = 0.30, a6 = 0.39751, a7 = 0.33791,
                     a8 = 0.77963, a9 = 0.79857, a10 = 0.90, a11 = 0.02, a12 = 0.20;
        double Tr = T / 304.1282, rhor = rhomass / 467.6;

        double oneMinusTr = 1 - Tr;
        double alpha = 1 - a10 * Math.Acosh(1 + a11 * Math.Pow(oneMinusTr * oneMinusTr, a12));

        double x2 = a2 * (Tr - 1), x3 = a3 * (rhor - 1);
        double numer = rhor * Math.Exp(-(rhor * rhor * rhor) / a1 - x2 * x2 - x3 * x3);
        double rhorMinus1 = rhor - 1;
        double braced = (1 - 1 / Tr) + a4 * Math.Pow(rhorMinus1 * rhorMinus1, 0.5 / a5);
        double x7 = a7 * (rhor - alpha);
        double denom = Math.Pow(Math.Pow(braced * braced, a6) + Math.Pow(x7 * x7, a8), a9);
        return nc * numer / denom;
    }
}
