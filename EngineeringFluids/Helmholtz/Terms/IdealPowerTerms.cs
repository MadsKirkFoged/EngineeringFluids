using System;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// Ideal-gas power terms alpha0 = sum n_i*tau^t_i (CoolProp's IdealGasHelmholtzPower), t any real - e.g. R134a's
/// tau^-0.5 and tau^-0.75 of a cp0 polynomial in T.
/// </summary>
/// <remarks>
/// tau^t comes from a <see cref="TauPowers"/> plan (no exp/log for integer and 1/8-multiple exponents), and the
/// derivatives reuse it: dTau = sum n*t*tau^t / tau, dTau2 = sum n*t*(t-1)*tau^t / tau^2 - where CoolProp calls
/// pow(tau, t), pow(tau, t - 1) and pow(tau, t - 2) per term. The two differ by a few ulp.
/// </remarks>
public sealed class IdealPowerTerms
{
    private struct Term
    {
        public double N, Nt, Ntt; // n, n*t, n*t*(t-1)
        public int TauSlot;
    }

    private readonly Term[] _terms;
    private readonly TauPowers _tauPowers;

    public IdealPowerTerms(double[] n, double[] t)
    {
        if (n.Length != t.Length)
            throw new ArgumentException("n and t must have the same length.");
        for (int i = 0; i < n.Length; i++)
        {
            if (!double.IsFinite(n[i]) || !double.IsFinite(t[i]))
                throw new ArgumentOutOfRangeException(nameof(n), $"Term {i}: n and t must be finite.");
        }

        _tauPowers = new TauPowers(t);
        _terms = new Term[n.Length];
        for (int i = 0; i < n.Length; i++)
            _terms[i] = new Term { N = n[i], Nt = n[i] * t[i], Ntt = n[i] * t[i] * (t[i] - 1), TauSlot = _tauPowers.SlotOf(t[i]) };
    }

    /// <summary>alpha0 and its tau derivatives at tau; lnTau = Math.Log(tau), delta is not used</summary>
    public IdealDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        Unsafe.SkipInit(out TauPowerBuffer tauBuffer);
        Span<double> tauPowers = tauBuffer;
        _tauPowers.Fill(tau, lnTau, tauPowers);
        ref double tp = ref MemoryMarshal.GetReference(tauPowers);

        double value = 0, dTau = 0, dTau2 = 0;
        foreach (ref readonly Term term in _terms.AsSpan())
        {
            double power = Unsafe.Add(ref tp, term.TauSlot);
            value += term.N * power;
            dTau += term.Nt * power;
            dTau2 += term.Ntt * power;
        }

        double invTau = 1.0 / tau;
        return new IdealDerivatives(value, dTau * invTau, dTau2 * (invTau * invTau));
    }
}
