using System;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Transport;

/// <summary>
/// sum_i c_i * x^a_i * y^b_i [* exp(g_i * v^l_i)], with v = x or y - the two-variable sums of CoolProp's transport
/// correlations (e.g. "S += a[i]*pow(delta,d1[i])*pow(tau,t1[i])*exp(gamma[i]*pow(delta,l[i]))"), set up once from the
/// coefficient data. The factors are multiplied left to right in the order written, and the terms summed in the given
/// order, as CoolProp does.
/// </summary>
/// <remarks>
/// Each variable's powers are evaluated once per evaluation (<see cref="PowerBasis"/>) and the terms read them. A term
/// with g_i = 0 skips its exponential (exp(0) = 1 exactly, so the value is unchanged), and consecutive exponential terms
/// with the same (g_i, l_i) share one exponential.
/// </remarks>
internal sealed class PowerTerms
{
    private readonly struct Term
    {
        public readonly double C;
        public readonly byte X, Y; // scratch slots of x^a and y^b
        public readonly byte V;    // scratch slot of v^l (in x's or y's scratch)
        public readonly double G;  // 0: no exponential
        public readonly double L;

        public Term(double c, byte x, byte y, byte v, double g, double l)
        {
            C = c;
            X = x;
            Y = y;
            V = v;
            G = g;
            L = l;
        }
    }

    // Basis form
    private readonly PowerBasis? _x, _y;
    private readonly Term[] _terms = [];
    private readonly bool _hasExp, _expOfX;

    // Term-by-term form (exponents too large for the bases)
    private readonly double[] _c;
    private readonly PowerPlan[] _a, _b;
    private readonly double[]? _g;
    private readonly PowerPlan[]? _l;
    private readonly bool _xSqrt, _xFourth, _ySqrt, _yFourth;

    /// <param name="c">Coefficients</param>
    /// <param name="a">Exponents of x</param>
    /// <param name="b">Exponents of y</param>
    /// <param name="g">Exponential factors' multipliers (null: no exponential)</param>
    /// <param name="l">Exponential factors' exponents</param>
    /// <param name="expOfX">True: exp(g * x^l); false: exp(g * y^l)</param>
    public PowerTerms(double[] c, double[] a, double[] b, double[]? g = null, double[]? l = null, bool expOfX = true)
    {
        ArgumentNullException.ThrowIfNull(c);
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        int n = c.Length;
        _c = (double[])c.Clone();
        _a = PowerPlan.For(a, n);
        _b = PowerPlan.For(b, n);

        bool anyExp = false;
        if (g is not null)
        {
            if (g.Length < n)
                throw new ArgumentException($"Expected at least {n} exponential multipliers, got {g.Length}.", nameof(g));
            for (int i = 0; i < n; i++)
                anyExp |= g[i] != 0;
        }
        _hasExp = anyExp;
        _expOfX = expOfX;
        if (anyExp)
        {
            ArgumentNullException.ThrowIfNull(l);
            _g = (double[])g!.Clone();
            _l = PowerPlan.For(l, n);
        }

        PowerPlan.Needs(_a, ref _xSqrt, ref _xFourth);
        PowerPlan.Needs(_b, ref _ySqrt, ref _yFourth);
        if (anyExp && expOfX)
            PowerPlan.Needs(_l!, ref _xSqrt, ref _xFourth);
        else if (anyExp)
            PowerPlan.Needs(_l!, ref _ySqrt, ref _yFourth);

        // The exponential's powers share the scratch of the variable they raise
        double[] xExponents = anyExp && expOfX ? [.. a[..n], .. l![..n]] : a;
        double[] yExponents = anyExp && !expOfX ? [.. b[..n], .. l![..n]] : b;
        PowerBasis? xb = PowerBasis.TryCreate(xExponents, xExponents == a ? n : 2 * n, out byte[] xs);
        PowerBasis? yb = PowerBasis.TryCreate(yExponents, yExponents == b ? n : 2 * n, out byte[] ys);
        if (xb is null || yb is null)
            return;

        var terms = new Term[n];
        for (int i = 0; i < n; i++)
        {
            byte v = !anyExp ? (byte)0 : expOfX ? xs[n + i] : ys[n + i];
            terms[i] = new Term(c[i], xs[i], ys[i], v, anyExp ? g![i] : 0, anyExp ? l![i] : 0);
        }
        _x = xb;
        _y = yb;
        _terms = terms;
    }

    public double Evaluate(double x, double y)
    {
        if (_x is not null)
            return EvaluateBasis(x, y);
        return EvaluateTermByTerm(x, y);
    }

    private double EvaluateBasis(double x, double y)
    {
        Buffer16 xBuffer = default, yBuffer = default;
        Span<double> xSpan = xBuffer, ySpan = yBuffer;
        _x!.Evaluate(x, xSpan);
        _y!.Evaluate(y, ySpan);

        // The slots were checked against the 16-value scratch when the terms were built: read without bounds checks
        ref double xs = ref MemoryMarshal.GetReference(xSpan);
        ref double ys = ref MemoryMarshal.GetReference(ySpan);

        ReadOnlySpan<Term> terms = _terms;
        double sum = 0;
        if (!_hasExp)
        {
            foreach (ref readonly Term t in terms)
                sum += t.C * Unsafe.Add(ref xs, t.X) * Unsafe.Add(ref ys, t.Y);
            return sum;
        }

        ref double vs = ref _expOfX ? ref xs : ref ys;
        double lastG = 0, lastL = double.NaN, lastExp = 1;
        foreach (ref readonly Term t in terms)
        {
            double term = t.C * Unsafe.Add(ref xs, t.X) * Unsafe.Add(ref ys, t.Y);
            if (t.G != 0)
            {
                if (t.G != lastG || t.L != lastL)
                {
                    lastExp = Math.Exp(t.G * Unsafe.Add(ref vs, t.V));
                    lastG = t.G;
                    lastL = t.L;
                }
                term *= lastExp;
            }
            sum += term;
        }
        return sum;
    }

    private double EvaluateTermByTerm(double x, double y)
    {
        double xSqrt = _xSqrt ? Math.Sqrt(x) : 0.0;
        double xFourth = _xFourth ? Math.Sqrt(xSqrt) : 0.0;
        double ySqrt = _ySqrt ? Math.Sqrt(y) : 0.0;
        double yFourth = _yFourth ? Math.Sqrt(ySqrt) : 0.0;

        double[] c = _c;
        PowerPlan[] a = _a, b = _b;
        double sum = 0;

        double[]? g = _g;
        if (g is null)
        {
            for (int i = 0; i < c.Length && i < a.Length && i < b.Length; i++)
                sum += c[i] * a[i].Evaluate(x, xSqrt, xFourth) * b[i].Evaluate(y, ySqrt, yFourth);
            return sum;
        }

        PowerPlan[] l = _l!;
        double lastG = 0, lastL = double.NaN, lastExp = 1;
        for (int i = 0; i < c.Length && i < a.Length && i < b.Length && i < g.Length && i < l.Length; i++)
        {
            double term = c[i] * a[i].Evaluate(x, xSqrt, xFourth) * b[i].Evaluate(y, ySqrt, yFourth);
            double gi = g[i];
            if (gi != 0)
            {
                double li = l[i].Exponent;
                if (gi != lastG || li != lastL)
                {
                    double v = _expOfX ? l[i].Evaluate(x, xSqrt, xFourth) : l[i].Evaluate(y, ySqrt, yFourth);
                    lastExp = Math.Exp(gi * v);
                    lastG = gi;
                    lastL = li;
                }
                term *= lastExp;
            }
            sum += term;
        }
        return sum;
    }
}
