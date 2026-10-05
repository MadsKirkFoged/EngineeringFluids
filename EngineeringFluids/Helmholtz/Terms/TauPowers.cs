using System;
using System.Collections.Generic;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// tau^t for a fixed set of exponents t, each by its cheapest route: integer exponents and multiples of 1/8 as products
/// of small tables of powers of tau (multiplications and at most three Math.Sqrt, no exp/log), any other exponent as
/// exp(t*lnTau). The plan is built once per term set; <see cref="Fill"/> then writes every power into a buffer at the
/// slot <see cref="SlotOf"/> gave its exponent.
/// </summary>
/// <remarks>
/// The tables: tau^0..tau^7, tau^0, tau^8 .. tau^56, tau^(j/8) for j = 0..7 (from sqrt(tau), its square root and that
/// one's), and 1/tau. tau^(8a + b + j/8) is then the product of one entry of each, so every exponent of the plan is one
/// or two multiplications away from the tables, and the tables themselves are straight-line code with short dependency
/// chains. IAPWS-95 (21 distinct integer exponents up to 50, five multiples of 1/8 from -0.5 to 0.875): 13 + 4 table
/// multiplications, three square roots and one division, then 11 multiplications - instead of 26 exp calls. A product of
/// k roundings is within ~k ulp of the exact power, against ~|t*lnTau| ulp for exp(t*lnTau).
/// </remarks>
internal sealed class TauPowers
{
    /// <summary>The buffer size every plan fits in (checked when a plan is built)</summary>
    internal const int MaxSlots = 64;

    // Table slots: tau^b (b = 0..7), tau^(8a) (a = 0..7), tau^(j/8) (j = 0..7), 1/tau; the plan's own slots follow
    private const int Base = 0, Octave = 8, Fraction = 16, Inverse = 24, FirstFree = 25;

    // The largest |exponent| computed by multiplication (8*7 + 7); beyond it exp(t*lnTau)
    private const double MaxMultiplied = 63;

    private readonly bool _inverse, _fractions;
    private readonly double[] _expExponent;   // exponents evaluated as exp(t*lnTau) ...
    private readonly int[] _expSlot;          // ... and their slots
    private readonly int[] _products;         // slot[dst] = slot[a] * slot[b], packed dst | a << 8 | b << 16, in dependency order
    private readonly Dictionary<double, int> _slotOfExponent = new();

    /// <summary>The number of buffer slots <see cref="Fill"/> writes</summary>
    internal int SlotCount { get; }

    internal TauPowers(IEnumerable<double> exponents)
    {
        var products = new List<int>();
        var expExponent = new List<double>();
        var expSlot = new List<int>();
        var productSlot = new Dictionary<(int, int), int>();
        int next = FirstFree;

        int NewSlot()
        {
            if (next >= MaxSlots)
                throw new ArgumentException($"More than {MaxSlots - FirstFree} distinct tau powers.");
            return next++;
        }

        // slot a * slot b, either of which may be the constant 1 (Base + 0)
        int Product(int a, int b)
        {
            if (a == Base)
                return b;
            if (b == Base)
                return a;
            if (!productSlot.TryGetValue((a, b), out int slot))
            {
                slot = NewSlot();
                products.Add(slot | a << 8 | b << 16);
                productSlot[(a, b)] = slot;
            }
            return slot;
        }

        foreach (double t in new SortedSet<double>(exponents))
        {
            double eighths = 8 * t;
            if (eighths == Math.Floor(eighths) && t >= -1 && t <= MaxMultiplied)
            {
                int whole = (int)Math.Floor(t);
                int j = (int)(eighths - 8.0 * whole);
                _fractions |= j != 0;
                int fraction = j == 0 ? Base : Fraction + j;
                if (whole < 0)
                {
                    _inverse = true;
                    _slotOfExponent[t] = Product(Inverse, fraction);
                }
                else
                {
                    // tau^whole = tau^(whole mod 8) * tau^(8 * (whole div 8)); the octave's tau^0 is the constant 1 too
                    int octave = whole >> 3 == 0 ? Base : Octave + (whole >> 3);
                    _slotOfExponent[t] = Product(Product(Base + (whole & 7), octave), fraction);
                }
                continue;
            }

            int slot = NewSlot();
            expExponent.Add(t);
            expSlot.Add(slot);
            _slotOfExponent[t] = slot;
        }

        _expExponent = expExponent.ToArray();
        _expSlot = expSlot.ToArray();
        _products = products.ToArray();
        SlotCount = next;
    }

    /// <summary>The buffer slot of tau^t (t must be one of the plan's exponents)</summary>
    internal int SlotOf(double t) => _slotOfExponent[t];

    /// <summary>Every power of the plan into <paramref name="powers"/> (at least <see cref="SlotCount"/> long); lnTau = Math.Log(tau)</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal void Fill(double tau, double lnTau, Span<double> powers)
    {
        ref double p = ref MemoryMarshal.GetReference(powers);

        // tau^0 .. tau^7 and tau^0, tau^8 .. tau^56
        double t2 = tau * tau, t4 = t2 * t2, t8 = t4 * t4, t16 = t8 * t8, t32 = t16 * t16;
        p = 1.0;
        Unsafe.Add(ref p, Base + 1) = tau;
        Unsafe.Add(ref p, Base + 2) = t2;
        Unsafe.Add(ref p, Base + 3) = t2 * tau;
        Unsafe.Add(ref p, Base + 4) = t4;
        Unsafe.Add(ref p, Base + 5) = t4 * tau;
        Unsafe.Add(ref p, Base + 6) = t4 * t2;
        Unsafe.Add(ref p, Base + 7) = t4 * (t2 * tau);
        Unsafe.Add(ref p, Octave) = 1.0;
        Unsafe.Add(ref p, Octave + 1) = t8;
        Unsafe.Add(ref p, Octave + 2) = t16;
        Unsafe.Add(ref p, Octave + 3) = t16 * t8;
        Unsafe.Add(ref p, Octave + 4) = t32;
        Unsafe.Add(ref p, Octave + 5) = t32 * t8;
        Unsafe.Add(ref p, Octave + 6) = t32 * t16;
        Unsafe.Add(ref p, Octave + 7) = t32 * (t16 * t8);

        // tau^(j/8) from the square-root chain r2 = tau^(1/2), r4 = tau^(1/4), r8 = tau^(1/8)
        if (_fractions)
        {
            double r2 = Math.Sqrt(tau), r4 = Math.Sqrt(r2), r8 = Math.Sqrt(r4), r24 = r2 * r4;
            Unsafe.Add(ref p, Fraction) = 1.0;
            Unsafe.Add(ref p, Fraction + 1) = r8;
            Unsafe.Add(ref p, Fraction + 2) = r4;
            Unsafe.Add(ref p, Fraction + 3) = r4 * r8;
            Unsafe.Add(ref p, Fraction + 4) = r2;
            Unsafe.Add(ref p, Fraction + 5) = r2 * r8;
            Unsafe.Add(ref p, Fraction + 6) = r24;
            Unsafe.Add(ref p, Fraction + 7) = r24 * r8;
        }
        if (_inverse)
            Unsafe.Add(ref p, Inverse) = 1.0 / tau;

        double[] expExponent = _expExponent;
        int[] expSlot = _expSlot;
        for (int i = 0; i < expExponent.Length && i < expSlot.Length; i++)
            Unsafe.Add(ref p, expSlot[i]) = Math.Exp(expExponent[i] * lnTau);

        foreach (int packed in _products)
            Unsafe.Add(ref p, packed & 0xFF) = Unsafe.Add(ref p, (packed >> 8) & 0xFF) * Unsafe.Add(ref p, packed >> 16);
    }
}

/// <summary>A stack buffer for <see cref="TauPowers.Fill"/></summary>
[InlineArray(TauPowers.MaxSlots)]
internal struct TauPowerBuffer
{
    private double _element0;
}
