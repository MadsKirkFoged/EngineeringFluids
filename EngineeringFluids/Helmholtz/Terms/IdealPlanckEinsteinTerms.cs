using System;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// Planck-Einstein ideal-gas terms alpha0 = sum n_i*ln(1 - exp(-t_i*tau)) - CoolProp's IdealGasHelmholtzPlanckEinstein,
/// which it evaluates as the generalized form with theta_i = -t_i, c_i = 1, d_i = -1.
/// </summary>
/// <remarks>
/// One exp per term, and a log for the value; the derivatives reuse the exp: dTau = sum n*t*e/(1-e), dTau2 =
/// -sum n*t^2*e/(1-e)^2 with e = exp(-t*tau). 1 - e is taken directly, as CoolProp does: it keeps full precision as long
/// as t*tau is not small (IAPWS-95: t*tau > 0.41 up to 2000 K). For e &lt; 1e-4 (t*tau > 9.2: IAPWS-95's two largest
/// t below 650 K, the third below 540 K) ln(1 - e) is its series -e - e^2/2 - e^3/3 - e^4/4 instead of a log call: the
/// next term is below 2e-17 of the sum, so this is the log itself to rounding.
/// </remarks>
public sealed class IdealPlanckEinsteinTerms
{
    private const double SeriesBelow = 1e-4;

    private readonly double[] _n, _t;

    public IdealPlanckEinsteinTerms(double[] n, double[] t)
    {
        if (n.Length != t.Length)
            throw new ArgumentException("n and t must have the same length.");
        _n = (double[])n.Clone();
        _t = (double[])t.Clone();
    }

    /// <summary>alpha0 and its tau derivatives at tau; delta and lnTau are not used</summary>
    public IdealDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        ReadOnlySpan<double> n = _n, t = _t;
        double value = 0, dTau = 0, dTau2 = 0;
        for (int i = 0; i < n.Length && i < t.Length; i++)
        {
            double e = Math.Exp(-t[i] * tau);
            double oneMinusE = 1.0 - e;
            double r = 1.0 / oneMinusE;
            double nte = n[i] * t[i] * e * r;
            double log1mE = e < SeriesBelow ? -e * (1.0 + e * (0.5 + e * (1.0 / 3.0 + e * 0.25))) : Math.Log(oneMinusE);
            value += n[i] * log1mE;
            dTau += nte;
            dTau2 -= nte * t[i] * r;
        }
        return new IdealDerivatives(value, dTau, dTau2);
    }
}
