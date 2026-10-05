using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// A set of residual power terms, alphaR = sum n_i * delta^d_i * tau^t_i * exp(-delta^l_i), the exp factor only for
/// l_i > 0 (CoolProp's ResidualHelmholtzPower). d and l are integers (0..31), t any real.
/// </summary>
/// <remarks>
/// The terms are grouped by l, so exp(-delta^l) is taken once per distinct l (IAPWS-95: 5 exp calls for 51 terms).
/// delta^d comes from a table of integer powers and tau^t from a <see cref="TauPowers"/> plan (no exp/log for integer
/// and 1/8-multiple exponents). All derivatives are accumulated in CoolProp's B-form - delta*dDelta, tau*dTau, ... -
/// with the per-term factors d, d(d-1), t, t(t-1), d*t folded into the coefficients, and divided by delta and tau once
/// at the end. With D = d - l*delta^l, each term contributes
/// <code>
/// delta   * d/ddelta       : D
/// delta^2 * d2/ddelta2     : D(D-1) - l^2*delta^l
/// tau     * d/dtau         : t
/// tau^2   * d2/dtau2       : t(t-1)
/// delta*tau * d2/ddelta dtau: D*t
/// </code>
/// times the term itself, and the sums over a group expand into sums of n*delta^d*tau^t times d, d(d-1), t, ... only.
/// <para>
/// Isotherm path: at fixed tau the terms with equal (l, d) collapse into one coefficient sum n_i*tau^t_i (IAPWS-95: 51
/// terms, 31 coefficients), computed once per temperature into a caller-provided buffer; each delta then costs the
/// distinct exp(-delta^l) and one multiply-add chain per coefficient.
/// </para>
/// </remarks>
public sealed class ResidualPowerTerms
{
    // Full evaluation: one entry per term, coefficients premultiplied by the B-form factors (read in pairs as Vector128)
    [StructLayout(LayoutKind.Sequential)]
    private struct Term
    {
        public double N, Nd, Ndd, Nt, Ntt, Ndt;
        public int DeltaPower;
        public int TauSlot;
    }

    // Isotherm: one entry per distinct (l, d)
    private struct Coefficient
    {
        public double D, Dd;        // d, d(d-1)
        public int DeltaPower;
    }

    // Isotherm precompute: coefficient[Target] (+)= N * tau^t. The first entry of every coefficient comes first (and
    // assigns), the others after it, interleaved across coefficients so no two consecutive entries add to the same one
    private struct IsothermEntry
    {
        public double N;
        public int TauSlot;
        public int Target;
    }

    // Terms [TermStart, TermEnd) and isotherm coefficients [CoefficientStart, CoefficientEnd) with this l
    private struct Group
    {
        public int L;
        public int TermStart, TermEnd;
        public int CoefficientStart, CoefficientEnd;
    }

    private readonly Term[] _terms;     // ordered by (l, d)
    private readonly Group[] _groups;
    private readonly Coefficient[] _coefficients;
    private readonly IsothermEntry[] _isothermEntries;
    private readonly TauPowers _tauPowers;
    private readonly int _maxDeltaPower;

    /// <summary>The number of doubles <see cref="Isotherm"/> writes and <see cref="ResidualDelta"/> reads</summary>
    public int IsothermLength => _coefficients.Length;

    public ResidualPowerTerms(double[] n, int[] d, double[] t, int[] l)
    {
        int count = n.Length;
        if (d.Length != count || t.Length != count || l.Length != count)
            throw new ArgumentException("n, d, t and l must have the same length.");
        for (int i = 0; i < count; i++)
        {
            if (d[i] < 0 || d[i] > DeltaPowerBuffer.MaxPower || l[i] < 0 || l[i] > DeltaPowerBuffer.MaxPower)
                throw new ArgumentOutOfRangeException(nameof(d), $"Term {i}: d and l must be in 0..{DeltaPowerBuffer.MaxPower}.");
            if (!double.IsFinite(n[i]) || !double.IsFinite(t[i]))
                throw new ArgumentOutOfRangeException(nameof(n), $"Term {i}: n and t must be finite.");
        }

        _tauPowers = new TauPowers(t);
        _maxDeltaPower = count == 0 ? 1 : Math.Max(1, Math.Max(d.Max(), l.Max()));

        // Ordered by l, then d (stable otherwise): each l is a group, each (l, d) an isotherm coefficient
        int[] order = Enumerable.Range(0, count).OrderBy(i => l[i]).ThenBy(i => d[i]).ToArray();
        _terms = new Term[count];
        for (int j = 0; j < count; j++)
        {
            int i = order[j];
            double ni = n[i], di = d[i], ti = t[i];
            _terms[j] = new Term
            {
                N = ni,
                Nd = ni * di,
                Ndd = ni * di * (di - 1),
                Nt = ni * ti,
                Ntt = ni * ti * (ti - 1),
                Ndt = ni * di * ti,
                DeltaPower = d[i],
                TauSlot = _tauPowers.SlotOf(ti),
            };
        }

        var groups = new List<Group>();
        var coefficients = new List<Coefficient>();
        var termsOfCoefficient = new List<List<int>>();
        int k = 0;
        while (k < count)
        {
            int li = l[order[k]], groupStart = k, coefficientStart = coefficients.Count;
            while (k < count && l[order[k]] == li)
            {
                int di = d[order[k]];
                var members = new List<int>();
                while (k < count && l[order[k]] == li && d[order[k]] == di)
                    members.Add(k++);
                coefficients.Add(new Coefficient { D = di, Dd = di * (di - 1.0), DeltaPower = di });
                termsOfCoefficient.Add(members);
            }
            groups.Add(new Group { L = li, TermStart = groupStart, TermEnd = k, CoefficientStart = coefficientStart, CoefficientEnd = coefficients.Count });
        }

        _groups = groups.ToArray();
        _coefficients = coefficients.ToArray();

        // Round r holds the r-th term of every coefficient that has one, so round 0 assigns every coefficient once
        var entries = new List<IsothermEntry>();
        for (int round = 0; entries.Count < count; round++)
        {
            for (int c = 0; c < termsOfCoefficient.Count; c++)
            {
                if (round < termsOfCoefficient[c].Count)
                {
                    Term term = _terms[termsOfCoefficient[c][round]];
                    entries.Add(new IsothermEntry { N = term.N, TauSlot = term.TauSlot, Target = c });
                }
            }
        }
        _isothermEntries = entries.ToArray();
    }

    /// <summary>alphaR of these terms and every derivative the properties need, at (delta, tau); lnTau = Math.Log(tau)</summary>
    public ResidualDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        Unsafe.SkipInit(out TauPowerBuffer tauBuffer);
        Span<double> tauPowers = tauBuffer;
        _tauPowers.Fill(tau, lnTau, tauPowers);
        ref double tp = ref MemoryMarshal.GetReference(tauPowers);

        Unsafe.SkipInit(out DeltaPowerBuffer deltaBuffer);
        Span<double> deltaPowers = deltaBuffer;
        DeltaPowerBuffer.Fill(delta, _maxDeltaPower, deltaPowers);
        ref double dp = ref MemoryMarshal.GetReference(deltaPowers);

        ref Term terms = ref MemoryMarshal.GetArrayDataReference(_terms);

        // B-form sums: value, delta*dDelta, delta^2*dDelta2, tau*dTau, tau^2*dTau2, delta*tau*dDeltadTau
        double v = 0, bd = 0, bdd = 0, bt = 0, btt = 0, bdt = 0;

        foreach (Group group in _groups)
        {
            // exp(-delta^l) first: it does not depend on the sums, so it runs while they accumulate
            double e = 1.0, c = 0.0;
            if (group.L != 0)
            {
                double deltaL = Unsafe.Add(ref dp, group.L);
                e = Math.Exp(-deltaL);
                c = group.L * deltaL;
            }

            // The six sums as three pairs [n, n*d], [n*d(d-1), n*t], [n*t(t-1), n*d*t] times delta^d*tau^t
            Vector128<double> s01 = Vector128<double>.Zero, s23 = Vector128<double>.Zero, s45 = Vector128<double>.Zero;
            for (int i = group.TermStart; i < group.TermEnd; i++)
            {
                ref Term term = ref Unsafe.Add(ref terms, i);
                Vector128<double> x = Vector128.Create(Unsafe.Add(ref dp, term.DeltaPower) * Unsafe.Add(ref tp, term.TauSlot));
                s01 = Vector128.FusedMultiplyAdd(Vector128.LoadUnsafe(ref term.N), x, s01);
                s23 = Vector128.FusedMultiplyAdd(Vector128.LoadUnsafe(ref term.Ndd), x, s23);
                s45 = Vector128.FusedMultiplyAdd(Vector128.LoadUnsafe(ref term.Ntt), x, s45);
            }
            double g0 = s01.GetElement(0), gd = s01.GetElement(1), gdd = s23.GetElement(0);
            double gt = s23.GetElement(1), gtt = s45.GetElement(0), gdt = s45.GetElement(1);

            // D = d - c with c = l*delta^l: sum w*D = gd - c*g0, sum w*(D(D-1) - l*c) = gdd - 2c*gd + c*(1 + c - l)*g0
            v += e * g0;
            bd += e * (gd - c * g0);
            bdd += e * (gdd - 2.0 * c * gd + c * (1.0 + c - group.L) * g0);
            bt += e * gt;
            btt += e * gtt;
            bdt += e * (gdt - c * gt);
        }

        double invDelta = 1.0 / delta, invTau = 1.0 / tau;
        return new ResidualDerivatives(v, bd * invDelta, bt * invTau, bdd * (invDelta * invDelta), btt * (invTau * invTau), bdt * (invDelta * invTau));
    }

    /// <summary>
    /// The tau-only part at tau (lnTau = Math.Log(tau)) into <paramref name="cache"/> (<see cref="IsothermLength"/>
    /// doubles): sum n_i*tau^t_i over the terms of each (l, d)
    /// </summary>
    public void Isotherm(double tau, double lnTau, Span<double> cache)
    {
        Unsafe.SkipInit(out TauPowerBuffer tauBuffer);
        Span<double> tauPowers = tauBuffer;
        _tauPowers.Fill(tau, lnTau, tauPowers);
        ref double tp = ref MemoryMarshal.GetReference(tauPowers);

        int coefficientCount = _coefficients.Length;
        ref double c = ref MemoryMarshal.GetReference(cache.Slice(0, coefficientCount));
        ref IsothermEntry entries = ref MemoryMarshal.GetArrayDataReference(_isothermEntries);
        int i = 0;
        for (; i < coefficientCount; i++)
        {
            ref IsothermEntry entry = ref Unsafe.Add(ref entries, i);
            Unsafe.Add(ref c, entry.Target) = entry.N * Unsafe.Add(ref tp, entry.TauSlot);
        }
        for (; i < _isothermEntries.Length; i++)
        {
            ref IsothermEntry entry = ref Unsafe.Add(ref entries, i);
            ref double target = ref Unsafe.Add(ref c, entry.Target);
            target = Math.FusedMultiplyAdd(entry.N, Unsafe.Add(ref tp, entry.TauSlot), target);
        }
    }

    /// <summary>alphaR, alphaR_delta and alphaR_deltadelta at delta, on the isotherm <see cref="Isotherm"/> wrote into <paramref name="cache"/></summary>
    public void ResidualDelta(double delta, ReadOnlySpan<double> cache, out double value, out double dDelta, out double dDelta2)
    {
        Unsafe.SkipInit(out DeltaPowerBuffer deltaBuffer);
        Span<double> deltaPowers = deltaBuffer;
        DeltaPowerBuffer.Fill(delta, _maxDeltaPower, deltaPowers);
        ref double dp = ref MemoryMarshal.GetReference(deltaPowers);

        ref double cr = ref MemoryMarshal.GetReference(cache.Slice(0, _coefficients.Length));
        ref Coefficient coefficients = ref MemoryMarshal.GetArrayDataReference(_coefficients);

        double v = 0, bd = 0, bdd = 0;
        foreach (Group group in _groups)
        {
            double g0 = 0, gd = 0, gdd = 0;
            for (int i = group.CoefficientStart; i < group.CoefficientEnd; i++)
            {
                ref Coefficient coefficient = ref Unsafe.Add(ref coefficients, i);
                double w = Unsafe.Add(ref cr, i) * Unsafe.Add(ref dp, coefficient.DeltaPower);
                g0 += w;
                gd = Math.FusedMultiplyAdd(coefficient.D, w, gd);
                gdd = Math.FusedMultiplyAdd(coefficient.Dd, w, gdd);
            }

            if (group.L == 0)
            {
                v += g0; bd += gd; bdd += gdd;
            }
            else
            {
                // as in Evaluate: D = d - c with c = l*delta^l
                double deltaL = Unsafe.Add(ref dp, group.L);
                double e = Math.Exp(-deltaL);
                double c = group.L * deltaL;
                v += e * g0;
                bd += e * (gd - c * g0);
                bdd += e * (gdd - 2.0 * c * gd + c * (1.0 + c - group.L) * g0);
            }
        }

        double invDelta = 1.0 / delta;
        value = v;
        dDelta = bd * invDelta;
        dDelta2 = bdd * (invDelta * invDelta);
    }
}
