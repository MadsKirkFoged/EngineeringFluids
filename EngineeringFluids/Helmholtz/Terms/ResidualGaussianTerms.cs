using System;
using System.Linq;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// A set of residual Gaussian terms, alphaR = sum n_i * delta^d_i * tau^t_i * exp(-eta_i*(delta-epsilon_i)^2 -
/// beta_i*(tau-gamma_i)^2) (CoolProp's ResidualHelmholtzGaussian, with its sign convention: both exponents negative).
/// d is an integer (0..31), t any real.
/// </summary>
/// <remarks>
/// Full evaluation: one exp per term, tau^t folded into it as t*lnTau. Derivatives in CoolProp's B-form (u is the
/// exponent): B_delta = d + delta*u_delta, B_delta2 = delta*(delta*u_deltadelta + u_delta) + (B_delta - 1)*B_delta,
/// the same in tau, and B_delta*B_tau for the cross derivative.
/// <para>
/// Isotherm path: n*tau^t*exp(-beta*(tau-gamma)^2) per term is computed once per temperature; each delta then costs one
/// exp per distinct (eta, epsilon) - the terms are ordered so equal ones are adjacent (IAPWS-95: one exp for its three).
/// </para>
/// </remarks>
public sealed class ResidualGaussianTerms
{
    private struct Term
    {
        public double N, D, T, Eta, Epsilon, Beta, Gamma;
        public int DeltaPower;
        public bool NewDeltaFactor; // (eta, epsilon) differ from the previous term's
    }

    private readonly Term[] _terms;
    private readonly int _maxDeltaPower;

    /// <summary>The number of doubles <see cref="Isotherm"/> writes and <see cref="ResidualDelta"/> reads</summary>
    public int IsothermLength => _terms.Length;

    public ResidualGaussianTerms(double[] n, int[] d, double[] t, double[] eta, double[] epsilon, double[] beta, double[] gamma)
    {
        int count = n.Length;
        if (d.Length != count || t.Length != count || eta.Length != count || epsilon.Length != count || beta.Length != count || gamma.Length != count)
            throw new ArgumentException("All coefficient arrays must have the same length.");
        for (int i = 0; i < count; i++)
        {
            if (d[i] < 0 || d[i] > DeltaPowerBuffer.MaxPower)
                throw new ArgumentOutOfRangeException(nameof(d), $"Term {i}: d must be in 0..{DeltaPowerBuffer.MaxPower}.");
        }

        // Equal (eta, epsilon) next to each other (keyed by the first term that has them); otherwise the given order
        int[] order = Enumerable.Range(0, count).OrderBy(i => FirstWithSameDeltaFactor(eta, epsilon, i)).ToArray();

        _terms = new Term[count];
        for (int j = 0; j < count; j++)
        {
            int i = order[j];
            _terms[j] = new Term
            {
                N = n[i], D = d[i], T = t[i], Eta = eta[i], Epsilon = epsilon[i], Beta = beta[i], Gamma = gamma[i],
                DeltaPower = d[i],
                NewDeltaFactor = j == 0 || eta[i] != eta[order[j - 1]] || epsilon[i] != epsilon[order[j - 1]],
            };
        }
        _maxDeltaPower = Math.Max(1, count == 0 ? 1 : d.Max());
    }

    private static int FirstWithSameDeltaFactor(double[] eta, double[] epsilon, int i)
    {
        for (int j = 0; j < i; j++)
        {
            if (eta[j] == eta[i] && epsilon[j] == epsilon[i])
                return j;
        }
        return i;
    }

    /// <summary>alphaR of these terms and every derivative the properties need, at (delta, tau); lnTau = Math.Log(tau)</summary>
    public ResidualDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        Unsafe.SkipInit(out DeltaPowerBuffer deltaBuffer);
        Span<double> deltaPowers = deltaBuffer;
        DeltaPowerBuffer.Fill(delta, _maxDeltaPower, deltaPowers);
        ref double dp = ref MemoryMarshal.GetReference(deltaPowers);

        double v = 0, bd = 0, bdd = 0, bt = 0, btt = 0, bdt = 0;
        foreach (ref readonly Term term in _terms.AsSpan())
        {
            double dm = delta - term.Epsilon;
            double tm = tau - term.Gamma;

            // n * delta^d * tau^t * exp(u), u = -eta*(delta-epsilon)^2 - beta*(tau-gamma)^2
            double a = term.N * Unsafe.Add(ref dp, term.DeltaPower)
                     * Math.Exp(term.T * lnTau - term.Eta * (dm * dm) - term.Beta * (tm * tm));

            double uDelta = -2.0 * term.Eta * dm;
            double bDelta = term.D + delta * uDelta;
            double bDelta2 = delta * (delta * (-2.0 * term.Eta) + uDelta) + (bDelta - 1.0) * bDelta;

            double uTau = -2.0 * term.Beta * tm;
            double bTau = term.T + tau * uTau;
            double bTau2 = tau * (tau * (-2.0 * term.Beta) + uTau) + (bTau - 1.0) * bTau;

            v += a;
            bd += a * bDelta;
            bdd += a * bDelta2;
            bt += a * bTau;
            btt += a * bTau2;
            bdt += a * bDelta * bTau;
        }

        double invDelta = 1.0 / delta, invTau = 1.0 / tau;
        return new ResidualDerivatives(v, bd * invDelta, bt * invTau, bdd * (invDelta * invDelta), btt * (invTau * invTau), bdt * (invDelta * invTau));
    }

    /// <summary>
    /// The tau-only part at tau (lnTau = Math.Log(tau)) into <paramref name="cache"/> (<see cref="IsothermLength"/>
    /// doubles): n*tau^t*exp(-beta*(tau-gamma)^2) per term
    /// </summary>
    public void Isotherm(double tau, double lnTau, Span<double> cache)
    {
        Span<double> c = cache.Slice(0, _terms.Length);
        ReadOnlySpan<Term> terms = _terms;
        for (int i = 0; i < terms.Length && i < c.Length; i++)
        {
            ref readonly Term term = ref terms[i];
            double tm = tau - term.Gamma;
            c[i] = term.N * Math.Exp(term.T * lnTau - term.Beta * (tm * tm));
        }
    }

    /// <summary>alphaR, alphaR_delta and alphaR_deltadelta at delta, on the isotherm <see cref="Isotherm"/> wrote into <paramref name="cache"/></summary>
    public void ResidualDelta(double delta, ReadOnlySpan<double> cache, out double value, out double dDelta, out double dDelta2)
    {
        Unsafe.SkipInit(out DeltaPowerBuffer deltaBuffer);
        Span<double> deltaPowers = deltaBuffer;
        DeltaPowerBuffer.Fill(delta, _maxDeltaPower, deltaPowers);
        ref double dp = ref MemoryMarshal.GetReference(deltaPowers);

        ReadOnlySpan<double> c = cache.Slice(0, _terms.Length);
        ReadOnlySpan<Term> terms = _terms;
        double v = 0, bd = 0, bdd = 0;
        double deltaFactor = 0;
        for (int i = 0; i < terms.Length && i < c.Length; i++)
        {
            ref readonly Term term = ref terms[i];
            double dm = delta - term.Epsilon;
            if (term.NewDeltaFactor)
                deltaFactor = Math.Exp(-term.Eta * (dm * dm));

            double a = c[i] * Unsafe.Add(ref dp, term.DeltaPower) * deltaFactor;
            double uDelta = -2.0 * term.Eta * dm;
            double bDelta = term.D + delta * uDelta;
            double bDelta2 = delta * (delta * (-2.0 * term.Eta) + uDelta) + (bDelta - 1.0) * bDelta;

            v += a;
            bd += a * bDelta;
            bdd += a * bDelta2;
        }

        double invDelta = 1.0 / delta;
        value = v;
        dDelta = bd * invDelta;
        dDelta2 = bdd * (invDelta * invDelta);
    }
}
