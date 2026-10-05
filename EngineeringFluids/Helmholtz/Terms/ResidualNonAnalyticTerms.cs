using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// The non-analytic critical-region terms of IAPWS-95 (and Span-Wagner CO2), CoolProp's ResidualHelmholtzNonAnalytic:
/// <code>
/// alphaR = sum n_i * delta * DELTA^b_i * PSI
///   DELTA = theta^2 + B_i*((delta-1)^2)^a_i
///   theta = (1 - tau) + A_i*((delta-1)^2)^(1/(2*beta_i))
///   PSI   = exp(-C_i*(delta-1)^2 - D_i*(tau-1)^2)
/// </code>
/// </summary>
/// <remarks>
/// The value and the first and second derivatives are CoolProp's ResidualHelmholtzNonAnalytic::all() (Helmholtz.cpp),
/// expression for expression, including its guard against evaluating at the critical point itself: tau or delta within
/// 10*DBL_EPSILON of 1 is moved to 1 + 10*DBL_EPSILON. Two things differ, neither visible in the results:
/// <list type="bullet">
/// <item>The powers are taken as exp(x*log(y)) from one log((delta-1)^2) and one log(DELTA), and the x - 1 and x - 2
/// powers by dividing by the base (the guard keeps both bases > 0), instead of CoolProp's ten pow() calls per element:
/// a few ulp of these terms (up to ~1e-14 of them right at the guard), for a fraction of the cost. Elements that share
/// (A, B, a, beta) - all of IAPWS-95's - also share theta and DELTA and everything derived from them.</item>
/// <item>An element whose PSI exponent is below -70 is skipped: PSI &lt; 4e-31, and with the bounded DELTA and polynomial
/// factors there (DELTA &gt; 0.1 wherever PSI is that small) its contribution to every derivative is below 1e-23 - far
/// under the rounding of the other terms. For IAPWS-95 that is every state below ~490 K or above ~950 K.</item>
/// </list>
/// Isotherm path: the tau-only parts (1 - tau and -D_i*(tau-1)^2) are kept per temperature.
/// </remarks>
public sealed class ResidualNonAnalyticTerms
{
    private const double DblEpsilon = 2.220446049250313e-16;
    private const double NegligibleExponent = -70.0;

    private struct Element
    {
        public double N, A, B, Beta, CapitalA, CapitalB, C, D;
        public double InvTwoBeta;   // 1/(2*beta)
        public int Shape;           // the first element with the same (A, B, a, beta): theta and DELTA are shared
    }

    private readonly Element[] _elements;

    /// <summary>The number of doubles <see cref="Isotherm"/> writes and <see cref="ResidualDelta"/> reads</summary>
    public int IsothermLength => 1 + _elements.Length;

    /// <param name="n">n_i</param>
    /// <param name="a">a_i, the exponent of (delta-1)^2 in DELTA</param>
    /// <param name="b">b_i, the exponent of DELTA</param>
    /// <param name="beta">beta_i (theta has ((delta-1)^2)^(1/(2*beta_i)))</param>
    /// <param name="capitalA">A_i</param>
    /// <param name="capitalB">B_i</param>
    /// <param name="capitalC">C_i</param>
    /// <param name="capitalD">D_i</param>
    public ResidualNonAnalyticTerms(double[] n, double[] a, double[] b, double[] beta, double[] capitalA, double[] capitalB, double[] capitalC, double[] capitalD)
    {
        int count = n.Length;
        if (a.Length != count || b.Length != count || beta.Length != count || capitalA.Length != count
            || capitalB.Length != count || capitalC.Length != count || capitalD.Length != count)
            throw new ArgumentException("All coefficient arrays must have the same length.");

        _elements = new Element[count];
        for (int i = 0; i < count; i++)
        {
            int shape = i;
            for (int j = 0; j < i; j++)
            {
                if (a[j] == a[i] && beta[j] == beta[i] && capitalA[j] == capitalA[i] && capitalB[j] == capitalB[i])
                {
                    shape = j;
                    break;
                }
            }

            _elements[i] = new Element
            {
                N = n[i], A = a[i], B = b[i], Beta = beta[i], CapitalA = capitalA[i], CapitalB = capitalB[i], C = capitalC[i], D = capitalD[i],
                InvTwoBeta = 1.0 / (2.0 * beta[i]),
                Shape = shape,
            };
        }
    }

    // CoolProp's critical-point guard
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static double Guard(double x) => Math.Abs(x - 1) < 10 * DblEpsilon ? 1.0 + 10 * DblEpsilon : x;

    // theta, DELTA and their delta derivatives (dtheta_dTau = -1, d2DELTA_dTau2 = 2 are constants) - CoolProp's
    // expressions, with pow(POW2(delta-1), x) = exp(x*lnDd2) and pow(..., x-1) = pow(..., x)/dd2
    private struct Shape
    {
        public double Theta, DthetaDdelta, D2thetaDdelta2, P2;
        public double Delta, DdeltaDdelta, D2deltaDdelta2, LnDelta;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void ComputeShape(in Element el, double oneMinusTau, double dm1, double dd2, double lnDd2, out Shape s)
    {
        double ai = el.A, betai = el.Beta, Ai = el.CapitalA, Bi = el.CapitalB;

        double p1 = Math.Exp(el.InvTwoBeta * lnDd2);  // pow(POW2(delta - 1), 1 / (2 * betai))
        double p2 = p1 / dd2;                          // pow(POW2(delta - 1), 1 / (2 * betai) - 1)
        double p3 = Math.Exp(ai * lnDd2);              // pow(POW2(delta - 1), ai)
        double p4 = p3 / dd2;                          // pow(POW2(delta - 1), ai - 1)

        double theta = oneMinusTau + Ai * p1;
        double dtheta_dDelta = Ai / (betai) * p2 * dm1;
        double d2theta_dDelta2 = Ai / betai * (1 / betai - 1) * p2;

        double DELTA = theta * theta + Bi * p3;
        double dDELTA_dDelta = 2 * theta * dtheta_dDelta + 2 * Bi * ai * p4 * dm1;
        double d2DELTA_dDelta2 = 2 * (theta * d2theta_dDelta2 + dtheta_dDelta * dtheta_dDelta + Bi * (2 * ai * ai - ai) * p4);

        s.Theta = theta;
        s.DthetaDdelta = dtheta_dDelta;
        s.D2thetaDdelta2 = d2theta_dDelta2;
        s.P2 = p2;
        s.Delta = DELTA;
        s.DdeltaDdelta = dDELTA_dDelta;
        s.D2deltaDdelta2 = d2DELTA_dDelta2;
        s.LnDelta = Math.Log(DELTA);
    }

    /// <summary>alphaR of these terms and every derivative the properties need, at (delta, tau); lnTau is not used</summary>
    public ResidualDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        delta = Guard(delta);
        tau = Guard(tau);

        double dm1 = delta - 1.0, dd2 = dm1 * dm1;
        double tm1 = tau - 1.0, tt2 = tm1 * tm1;
        double oneMinusTau = 1.0 - tau;
        double lnDd2 = double.NaN;

        double value = 0, dDelta = 0, dTau = 0, dDelta2 = 0, dTau2 = 0, dDeltadTau = 0;
        Shape s = default;
        int shape = -1;

        ReadOnlySpan<Element> elements = _elements;
        for (int i = 0; i < elements.Length; i++)
        {
            ref readonly Element el = ref elements[i];
            double Ci = el.C, Di = el.D;
            double psiExponent = -Ci * dd2 - Di * tt2;
            if (psiExponent < NegligibleExponent)
                continue;

            if (el.Shape != shape)
            {
                if (shape < 0)
                    lnDd2 = Math.Log(dd2);
                ComputeShape(in el, oneMinusTau, dm1, dd2, lnDd2, out s);
                shape = el.Shape;
            }

            double ni = el.N, bi = el.B, betai = el.Beta, Ai = el.CapitalA;
            double theta = s.Theta, DELTA = s.Delta;

            // Derivatives of PSI
            double PSI = Math.Exp(psiExponent);
            double dPSI_dDelta_over_PSI = -2.0 * Ci * dm1;
            double dPSI_dDelta = dPSI_dDelta_over_PSI * PSI;
            double dPSI_dTau_over_PSI = -2.0 * Di * tm1;
            double dPSI_dTau = dPSI_dTau_over_PSI * PSI;
            double d2PSI_dDelta2_over_PSI = (2.0 * Ci * dd2 - 1.0) * 2.0 * Ci;
            double d2PSI_dDelta2 = d2PSI_dDelta2_over_PSI * PSI;
            double d2PSI_dTau2 = (2.0 * Di * tt2 - 1.0) * 2.0 * Di * PSI;
            double d2PSI_dDelta_dTau = dPSI_dDelta * dPSI_dTau_over_PSI;

            // Derivatives of DELTA^b: pow(DELTA, bi), pow(DELTA, bi - 1), pow(DELTA, bi - 2)
            double DELTA_bi = Math.Exp(bi * s.LnDelta);
            double DELTA_bim1 = DELTA_bi / DELTA;
            double DELTA_bim2 = DELTA_bim1 / DELTA;
            double dDELTA_dDelta = s.DdeltaDdelta;

            double dDELTAbi_dDelta = bi * DELTA_bim1 * dDELTA_dDelta;
            double dDELTAbi_dTau = -2.0 * theta * bi * DELTA_bim1;
            double d2DELTAbi_dDelta2 = bi * (DELTA_bim1 * s.D2deltaDdelta2 + (bi - 1.0) * DELTA_bim2 * (dDELTA_dDelta * dDELTA_dDelta));
            double d2DELTAbi_dDelta_dTau =
                -Ai * bi * 2.0 / betai * DELTA_bim1 * dm1 * s.P2
                - 2.0 * theta * bi * (bi - 1.0) * DELTA_bim2 * dDELTA_dDelta;
            double d2DELTAbi_dTau2 = 2.0 * bi * DELTA_bim1 + 4.0 * (theta * theta) * bi * (bi - 1.0) * DELTA_bim2;

            value += delta * ni * DELTA_bi * PSI;

            // First partials
            dTau += ni * delta * (DELTA_bi * dPSI_dTau + dDELTAbi_dTau * PSI);
            dDelta += ni * (DELTA_bi * (PSI + delta * dPSI_dDelta) + dDELTAbi_dDelta * delta * PSI);

            // Second partials
            dTau2 += ni * delta * (d2DELTAbi_dTau2 * PSI + 2 * dDELTAbi_dTau * dPSI_dTau + DELTA_bi * d2PSI_dTau2);
            dDeltadTau += ni * (DELTA_bi * (dPSI_dTau + delta * d2PSI_dDelta_dTau) + delta * dDELTAbi_dDelta * dPSI_dTau
                              + dDELTAbi_dTau * (PSI + delta * dPSI_dDelta) + d2DELTAbi_dDelta_dTau * delta * PSI);
            dDelta2 += ni * (DELTA_bi * (2.0 * dPSI_dDelta + delta * d2PSI_dDelta2) + 2.0 * dDELTAbi_dDelta * (PSI + delta * dPSI_dDelta)
                           + d2DELTAbi_dDelta2 * delta * PSI);
        }

        return new ResidualDerivatives(value, dDelta, dTau, dDelta2, dTau2, dDeltadTau);
    }

    /// <summary>The tau-only part at tau into <paramref name="cache"/> (<see cref="IsothermLength"/> doubles): 1 - tau and -D_i*(tau-1)^2; lnTau is not used</summary>
    public void Isotherm(double tau, double lnTau, Span<double> cache)
    {
        tau = Guard(tau);
        double tm1 = tau - 1.0, tt2 = tm1 * tm1;
        Span<double> c = cache.Slice(0, 1 + _elements.Length);
        c[0] = 1.0 - tau;
        ReadOnlySpan<Element> elements = _elements;
        for (int i = 0; i < elements.Length && i + 1 < c.Length; i++)
            c[i + 1] = -elements[i].D * tt2;
    }

    /// <summary>alphaR, alphaR_delta and alphaR_deltadelta at delta, on the isotherm <see cref="Isotherm"/> wrote into <paramref name="cache"/></summary>
    public void ResidualDelta(double delta, ReadOnlySpan<double> cache, out double value, out double dDelta, out double dDelta2)
    {
        delta = Guard(delta);
        double dm1 = delta - 1.0, dd2 = dm1 * dm1;
        ReadOnlySpan<double> c = cache.Slice(0, 1 + _elements.Length);
        double oneMinusTau = c[0];
        double lnDd2 = double.NaN;

        double v = 0, d1 = 0, d2 = 0;
        Shape s = default;
        int shape = -1;

        ReadOnlySpan<Element> elements = _elements;
        for (int i = 0; i < elements.Length && i + 1 < c.Length; i++)
        {
            ref readonly Element el = ref elements[i];
            double Ci = el.C;
            double psiExponent = -Ci * dd2 + c[i + 1];
            if (psiExponent < NegligibleExponent)
                continue;

            if (el.Shape != shape)
            {
                if (shape < 0)
                    lnDd2 = Math.Log(dd2);
                ComputeShape(in el, oneMinusTau, dm1, dd2, lnDd2, out s);
                shape = el.Shape;
            }

            double ni = el.N, bi = el.B;
            double DELTA = s.Delta, dDELTA_dDelta = s.DdeltaDdelta;

            double PSI = Math.Exp(psiExponent);
            double dPSI_dDelta = -2.0 * Ci * dm1 * PSI;
            double d2PSI_dDelta2 = (2.0 * Ci * dd2 - 1.0) * 2.0 * Ci * PSI;

            double DELTA_bi = Math.Exp(bi * s.LnDelta);
            double DELTA_bim1 = DELTA_bi / DELTA;
            double DELTA_bim2 = DELTA_bim1 / DELTA;
            double dDELTAbi_dDelta = bi * DELTA_bim1 * dDELTA_dDelta;
            double d2DELTAbi_dDelta2 = bi * (DELTA_bim1 * s.D2deltaDdelta2 + (bi - 1.0) * DELTA_bim2 * (dDELTA_dDelta * dDELTA_dDelta));

            v += delta * ni * DELTA_bi * PSI;
            d1 += ni * (DELTA_bi * (PSI + delta * dPSI_dDelta) + dDELTAbi_dDelta * delta * PSI);
            d2 += ni * (DELTA_bi * (2.0 * dPSI_dDelta + delta * d2PSI_dDelta2) + 2.0 * dDELTAbi_dDelta * (PSI + delta * dPSI_dDelta)
                      + d2DELTAbi_dDelta2 * delta * PSI);
        }

        value = v;
        dDelta = d1;
        dDelta2 = d2;
    }
}
