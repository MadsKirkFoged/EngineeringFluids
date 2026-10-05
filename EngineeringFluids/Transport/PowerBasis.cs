using System;
using System.Collections.Generic;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Transport;

/// <summary>16 doubles on the stack: the scratch of one <see cref="PowerBasis"/> evaluation</summary>
[InlineArray(Size)]
internal struct Buffer16
{
    public const int Size = 16;
    private double _element0;
}

/// <summary>
/// The powers x^e one variable of a sum needs, evaluated together once per evaluation into a 16-slot scratch: slots
/// 0..N hold x^0..x^N, and every other exponent (negative, fractional, general) gets a slot after those. A sum's terms
/// then read their factor from the slot of their exponent (the slot <see cref="TryCreate"/> assigns it) instead of each raising x to a power.
/// </summary>
/// <remarks>
/// x^n is formed by the same products as <see cref="PowerPlan.IntPow"/> (x^3 = x*x^2, x^4 = x^2*x^2, x^6 = x^2*x^4, ...)
/// and the other slots as <see cref="PowerPlan.Evaluate(double, double, double)"/> forms them, so the values are
/// bit-identical to evaluating each exponent's plan on its own. <see cref="TryCreate"/> declines exponent sets that do
/// not fit 16 slots (the owner then evaluates its plans term by term).
/// </remarks>
internal sealed class PowerBasis
{
    private readonly int _maxN;             // slots 0.._maxN hold x^n
    private readonly byte[] _lower, _upper; // x^n = x^_lower[n] * x^_upper[n] for n = 2.._maxN (index n - 2)
    private readonly PowerPlan[] _extra;    // slot _maxN + 1 + k holds x^(_extra[k].Exponent)
    private readonly bool _needsSqrt, _needsFourthRoot;

    private PowerBasis(int maxN, PowerPlan[] extra)
    {
        _maxN = maxN;
        _extra = extra;
        PowerPlan.Needs(extra, ref _needsSqrt, ref _needsFourthRoot);

        int count = Math.Max(0, maxN - 1);
        _lower = new byte[count];
        _upper = new byte[count];
        for (int n = 2; n <= maxN; n++)
        {
            int high = 1 << (31 - System.Numerics.BitOperations.LeadingZeroCount((uint)n)); // highest power of two in n
            if (high == n)
            {
                _lower[n - 2] = (byte)(n / 2); // repeated squaring: x^(2k) = x^k * x^k
                _upper[n - 2] = (byte)(n / 2);
            }
            else
            {
                _lower[n - 2] = (byte)(n - high); // the lower bits first, then the highest square - IntPow's order
                _upper[n - 2] = (byte)high;
            }
        }
    }

    /// <summary>
    /// A basis for the first <paramref name="count"/> of <paramref name="exponents"/>, with <paramref name="slot"/>[i] the
    /// scratch slot of exponent i; null when they do not fit 16 slots.
    /// </summary>
    public static PowerBasis? TryCreate(double[] exponents, int count, out byte[] slot)
    {
        slot = new byte[count];
        var plans = new PowerPlan[count];
        int maxN = 1;
        for (int i = 0; i < count; i++)
        {
            plans[i] = new PowerPlan(exponents[i]);
            if (!plans[i].IsGeneral)
                maxN = Math.Max(maxN, plans[i].IntegerPart); // the extra slots read x^n from the table too
        }

        var extra = new List<PowerPlan>();
        for (int i = 0; i < count; i++)
        {
            PowerPlan p = plans[i];
            int s;
            if (p.IsNonNegativeInteger)
                s = p.IntegerPart;
            else
            {
                int k = extra.FindIndex(q => q.Exponent.Equals(p.Exponent));
                if (k < 0)
                {
                    k = extra.Count;
                    extra.Add(p);
                }
                s = maxN + 1 + k;
            }
            if (s >= Buffer16.Size)
                return null;
            slot[i] = (byte)s;
        }
        return new PowerBasis(maxN, extra.ToArray());
    }

    /// <summary>Fills <paramref name="scratch"/> (a <see cref="Buffer16"/>) with this basis's powers of <paramref name="x"/></summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Evaluate(double x, Span<double> scratch)
    {
        if (scratch.Length < Buffer16.Size)
            throw new ArgumentException("The scratch must hold 16 values.", nameof(scratch));

        // Every slot index was checked against 16 when the basis was built, so the table is written without bounds checks
        ref double s = ref MemoryMarshal.GetReference(scratch);
        s = 1.0;
        Unsafe.Add(ref s, 1) = x;

        // x^2..x^8 written out (the common case), with IntPow's products; higher powers from the recipe table
        int maxN = _maxN;
        if (maxN >= 2)
        {
            double x2 = x * x;
            Unsafe.Add(ref s, 2) = x2;
            if (maxN >= 3)
            {
                double x3 = x * x2;
                Unsafe.Add(ref s, 3) = x3;
                if (maxN >= 4)
                {
                    double x4 = x2 * x2;
                    Unsafe.Add(ref s, 4) = x4;
                    if (maxN >= 5)
                    {
                        Unsafe.Add(ref s, 5) = x * x4;
                        if (maxN >= 6)
                        {
                            Unsafe.Add(ref s, 6) = x2 * x4;
                            if (maxN >= 7)
                            {
                                Unsafe.Add(ref s, 7) = x3 * x4;
                                if (maxN >= 8)
                                {
                                    Unsafe.Add(ref s, 8) = x4 * x4;
                                    byte[] lower = _lower, upper = _upper;
                                    for (int n = 9; n <= maxN; n++)
                                        Unsafe.Add(ref s, n) = Unsafe.Add(ref s, lower[n - 2]) * Unsafe.Add(ref s, upper[n - 2]);
                                }
                            }
                        }
                    }
                }
            }
        }

        PowerPlan[] extra = _extra;
        if (extra.Length == 0)
            return;

        double sqrtX = _needsSqrt ? Math.Sqrt(x) : 0.0;
        double fourthRootX = _needsFourthRoot ? Math.Sqrt(sqrtX) : 0.0;
        int first = maxN + 1;
        for (int k = 0; k < extra.Length; k++)
            Unsafe.Add(ref s, first + k) = extra[k].Evaluate(scratch, x, sqrtX, fourthRootX);
    }
}
