using EngineeringFluids.Helmholtz;
using System;

namespace EngineeringFluids.Fluids;

/// <summary>IAPWS-95 (Wagner and Pruss 2002) as CoolProp has it. STUB - to be implemented.</summary>
public static class WaterEos
{
    public static void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual)
        => throw new NotImplementedException("IAPWS-95 not implemented yet");

    /// <summary>The tau-only factors of the residual part at one temperature; evaluates alphaR and its delta derivatives along that isotherm.</summary>
    public readonly struct Isotherm
    {
        public Isotherm(double tau, double lnTau) { }

        public void ResidualDelta(double delta, out double dDelta, out double dDelta2)
            => throw new NotImplementedException("IAPWS-95 not implemented yet");

        public void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2)
            => throw new NotImplementedException("IAPWS-95 not implemented yet");
    }
}
