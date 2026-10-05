using System;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Transport;

/// <summary>
/// sum_i c_i * x^e_i (CoolProp's "summer += c[i]*pow(x, e[i])"), set up once from the coefficient data.
/// </summary>
/// <remarks>
/// When the exponents are multiples of one step u (1, 1/2 or 1/4) of one sign and fill their range with at most two
/// gaps, the sum is a polynomial in y = x^u (or x^-u) and is evaluated by Horner's rule: y^k0 * (c0 + y*(c1 + y*(...))).
/// That is what the hand-written correlations do (e.g. Rainwater-Friend in (T*)^-1/2) - fewer operations and no pow.
/// Otherwise the terms are summed in the given order, each with its power of x from a <see cref="PowerBasis"/> (every
/// distinct power evaluated once) or, for exponents too large for that, from its own <see cref="PowerPlan"/>.
/// </remarks>
internal sealed class PowerSum
{
    private enum Base : byte { X, InverseX, Sqrt, InverseSqrt, FourthRoot, InverseFourthRoot }

    // Horner form
    private readonly double[]? _horner; // coefficient of y^(k0 + j) at j
    private readonly int _k0;           // lowest power of y
    private readonly Base _base;

    // Term-by-term form
    private readonly double[] _c;
    private readonly PowerPlan[] _plans;
    private readonly bool _needsSqrt, _needsFourthRoot;

    // Every exponent 0: the sum is the constant sum of the coefficients (pow(x, 0) = 1 for every x, NaN included)
    private readonly bool _isConstant;
    private readonly double _constant;

    /// <param name="c">The coefficients</param>
    /// <param name="e">The exponents; only the first c.Length are used (as CoolProp loops over the coefficients)</param>
    public PowerSum(double[] c, double[] e)
    {
        ArgumentNullException.ThrowIfNull(c);
        ArgumentNullException.ThrowIfNull(e);
        _c = (double[])c.Clone();
        _plans = PowerPlan.For(e, c.Length);
        PowerPlan.Needs(_plans, ref _needsSqrt, ref _needsFourthRoot);

        _isConstant = true;
        _constant = 0;
        for (int i = 0; i < c.Length; i++)
        {
            _isConstant &= e[i] == 0;
            _constant += c[i];
        }

        if (!_isConstant && c.Length > 1)
            _horner = TryHorner(c, e, out _k0, out _base);
        if (!_isConstant && _horner is null)
        {
            _basis = PowerBasis.TryCreate(e, c.Length, out byte[] slots);
            if (_basis is not null)
            {
                _terms = new Term[c.Length];
                for (int i = 0; i < c.Length; i++)
                    _terms[i] = new Term(c[i], slots[i]);
            }
        }
    }

    // Term by term, with every power evaluated once into a scratch the terms read
    private readonly record struct Term(double C, byte Slot);
    private readonly PowerBasis? _basis;
    private readonly Term[] _terms = [];

    /// <summary>True when the sum does not depend on x (every exponent is 0); <see cref="Constant"/> is then its value</summary>
    public bool IsConstant => _isConstant;

    public double Constant => _constant;

    private static double[]? TryHorner(double[] c, double[] e, out int k0, out Base basis)
    {
        k0 = 0;
        basis = Base.X;
        int n = c.Length;

        foreach (double step in new[] { 1.0, 0.5, 0.25 })
        {
            var k = new int[n];
            bool ok = true, anyPositive = false, anyNegative = false;
            for (int i = 0; i < n && ok; i++)
            {
                double q = e[i] / step;
                if (!(Math.Abs(q) <= 64) || q != Math.Floor(q))
                    ok = false;
                else
                {
                    k[i] = (int)q;
                    anyPositive |= k[i] > 0;
                    anyNegative |= k[i] < 0;
                }
            }
            if (!ok)
                continue;
            if (anyPositive && anyNegative)
                return null; // mixed signs: term by term

            int sign = anyNegative ? -1 : 1;
            int kMin = int.MaxValue, kMax = int.MinValue;
            for (int i = 0; i < n; i++)
            {
                k[i] *= sign;
                kMin = Math.Min(kMin, k[i]);
                kMax = Math.Max(kMax, k[i]);
            }

            int slots = kMax - kMin + 1;
            if (slots > n + 2)
                return null; // too sparse for Horner

            var h = new double[slots];
            for (int i = 0; i < n; i++)
                h[k[i] - kMin] += c[i];

            k0 = kMin;
            basis = (step, sign) switch
            {
                (1.0, 1) => Base.X,
                (1.0, _) => Base.InverseX,
                (0.5, 1) => Base.Sqrt,
                (0.5, _) => Base.InverseSqrt,
                (_, 1) => Base.FourthRoot,
                _ => Base.InverseFourthRoot,
            };
            return h;
        }
        return null;
    }

    public double Evaluate(double x)
    {
        if (_isConstant)
            return _constant;

        double[]? h = _horner;
        if (h is not null)
        {
            double y = _base switch
            {
                Base.X => x,
                Base.InverseX => 1.0 / x,
                Base.Sqrt => Math.Sqrt(x),
                Base.InverseSqrt => 1.0 / Math.Sqrt(x),
                Base.FourthRoot => Math.Sqrt(Math.Sqrt(x)),
                _ => 1.0 / Math.Sqrt(Math.Sqrt(x)),
            };

            double s = h[h.Length - 1];
            for (int j = h.Length - 2; j >= 0; j--)
                s = s * y + h[j];

            return _k0 == 0 ? s : s * PowerPlan.IntPow(y, _k0);
        }

        if (_basis is not null)
        {
            Buffer16 buffer = default;
            Span<double> powers = buffer;
            _basis.Evaluate(x, powers);
            ref double p = ref MemoryMarshal.GetReference(powers); // slots checked against the scratch's 16 values when built
            double total = 0;
            foreach (ref readonly Term t in _terms.AsSpan())
                total += t.C * Unsafe.Add(ref p, t.Slot);
            return total;
        }

        double sqrtX = _needsSqrt ? Math.Sqrt(x) : 0.0;
        double fourthRootX = _needsFourthRoot ? Math.Sqrt(sqrtX) : 0.0;

        double[] c = _c;
        PowerPlan[] plans = _plans;
        double sum = 0;
        for (int i = 0; i < c.Length && i < plans.Length; i++)
            sum += c[i] * plans[i].Evaluate(x, sqrtX, fourthRootX);
        return sum;
    }
}
