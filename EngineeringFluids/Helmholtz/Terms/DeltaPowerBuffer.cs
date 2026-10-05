using System;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>delta^0 .. delta^MaxPower on the stack, for the integer delta exponents of the residual terms</summary>
[InlineArray(MaxPower + 1)]
internal struct DeltaPowerBuffer
{
    /// <summary>The highest integer power of delta the term classes take (d and l of every term)</summary>
    internal const int MaxPower = 31;

    private double _element0;

    /// <summary>delta^0 .. delta^max into <paramref name="powers"/>, each one multiplication from two lower ones</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static void Fill(double delta, int max, Span<double> powers)
    {
        ref double p = ref MemoryMarshal.GetReference(powers);
        p = 1.0;
        Unsafe.Add(ref p, 1) = delta;
        for (int k = 2; k <= max; k++)
            Unsafe.Add(ref p, k) = Unsafe.Add(ref p, k >> 1) * Unsafe.Add(ref p, k - (k >> 1));
    }
}
