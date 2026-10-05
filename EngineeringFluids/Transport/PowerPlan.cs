using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Transport;

/// <summary>
/// x^e for one fixed exponent e, decided once when a correlation is constructed. Where CoolProp calls pow(x, e) on every
/// evaluation, an exponent that is a multiple of 1/4 (|e| &lt;= 64) is evaluated without Math.Pow: the integer part by
/// repeated squaring, the fraction from sqrt(x) and sqrt(sqrt(x)), a negative exponent as one reciprocal. Any other
/// exponent uses Math.Pow.
/// </summary>
/// <remarks>
/// Math.Pow is the C runtime's pow, which CoolProp uses too, so the general case gives CoolProp's bits. The fast forms
/// round once per multiplication and can differ from pow's (nearly) correctly rounded value by a few ulp - about
/// 1e-16 relative for the small exponents transport correlations use.
/// </remarks>
internal readonly struct PowerPlan
{
    private readonly double _exponent;
    private readonly int _integerPart; // |e| = _integerPart + _quarters / 4
    private readonly byte _quarters;   // 0..3
    private readonly bool _negative;
    private readonly bool _general;    // not a (small) multiple of 1/4: Math.Pow

    public PowerPlan(double exponent)
    {
        _exponent = exponent;
        double q = Math.Abs(exponent) * 4;
        if (q <= 256 && q == Math.Floor(q))
        {
            int quarters = (int)q;
            _integerPart = quarters >> 2;
            _quarters = (byte)(quarters & 3);
            _negative = exponent < 0;
            _general = false;
        }
        else
        {
            _general = true;
        }
    }

    public double Exponent => _exponent;

    /// <summary>True when the exponent is not a small multiple of 1/4 (evaluated by Math.Pow)</summary>
    public bool IsGeneral => _general;

    /// <summary>The integer part of |e| (when not <see cref="IsGeneral"/>)</summary>
    public int IntegerPart => _integerPart;

    /// <summary>e = 0, 1, 2, ...</summary>
    public bool IsNonNegativeInteger => !_general && !_negative && _quarters == 0;

    /// <summary>
    /// x^e with x^n read from <paramref name="table"/> (table[n] = <see cref="IntPow"/>(x, n) for n up to the integer
    /// part) - the same value as <see cref="Evaluate(double, double, double)"/>.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Evaluate(ReadOnlySpan<double> table, double x, double sqrtX, double fourthRootX)
    {
        if (_general)
            return Math.Pow(x, _exponent);

        double r = table[_integerPart];
        switch (_quarters)
        {
            case 1: r *= fourthRootX; break;
            case 2: r *= sqrtX; break;
            case 3: r *= sqrtX * fourthRootX; break;
        }
        return _negative ? 1.0 / r : r;
    }

    /// <summary>True when the evaluation reads sqrt(x)</summary>
    public bool NeedsSqrt => !_general && _quarters != 0;

    /// <summary>True when the evaluation reads sqrt(sqrt(x))</summary>
    public bool NeedsFourthRoot => !_general && (_quarters & 1) != 0;

    /// <summary>x^e; <paramref name="sqrtX"/> = Math.Sqrt(x) and <paramref name="fourthRootX"/> = Math.Sqrt(sqrtX) when the plan needs them.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Evaluate(double x, double sqrtX, double fourthRootX)
    {
        if (_general)
            return Math.Pow(x, _exponent);

        double r = IntPow(x, _integerPart);
        switch (_quarters)
        {
            case 1: r *= fourthRootX; break;
            case 2: r *= sqrtX; break;
            case 3: r *= sqrtX * fourthRootX; break;
        }
        return _negative ? 1.0 / r : r;
    }

    /// <summary>x^n for n &gt;= 0 by repeated squaring (x^2 = x*x, x^3 = x*x^2, x^4 = x^2*x^2, ...)</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double IntPow(double x, int n)
    {
        double r = 1.0;
        while (true)
        {
            if ((n & 1) != 0)
                r *= x;
            n >>= 1;
            if (n == 0)
                return r;
            x *= x;
        }
    }

    /// <summary>Whether any plan reads sqrt(x) or sqrt(sqrt(x))</summary>
    public static void Needs(PowerPlan[] plans, ref bool sqrt, ref bool fourthRoot)
    {
        foreach (PowerPlan p in plans)
        {
            sqrt |= p.NeedsSqrt;
            fourthRoot |= p.NeedsFourthRoot;
        }
    }

    public static PowerPlan[] For(double[] exponents, int count)
    {
        if (exponents.Length < count)
            throw new ArgumentException($"Expected at least {count} exponents, got {exponents.Length}.", nameof(exponents));
        var plans = new PowerPlan[count];
        for (int i = 0; i < count; i++)
            plans[i] = new PowerPlan(exponents[i]);
        return plans;
    }
}
