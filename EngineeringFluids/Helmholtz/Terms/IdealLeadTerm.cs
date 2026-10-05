using System;

namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>The ideal-gas lead term alpha0 = ln(delta) + a1 + a2*tau (CoolProp's IdealGasHelmholtzLead)</summary>
public sealed class IdealLeadTerm
{
    private readonly double _a1, _a2;

    public IdealLeadTerm(double a1, double a2)
    {
        _a1 = a1;
        _a2 = a2;
    }

    /// <summary>alpha0 and its tau derivatives at (delta, tau); lnTau is not used (kept for the common term signature)</summary>
    public IdealDerivatives Evaluate(double delta, double tau, double lnTau)
        => new IdealDerivatives(Math.Log(delta) + _a1 + _a2 * tau, _a2, 0.0);
}
