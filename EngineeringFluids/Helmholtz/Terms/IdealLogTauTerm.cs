namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>The ideal-gas term alpha0 = a*ln(tau) (CoolProp's IdealGasHelmholtzLogTau)</summary>
public sealed class IdealLogTauTerm
{
    private readonly double _a;

    public IdealLogTauTerm(double a) => _a = a;

    /// <summary>alpha0 and its tau derivatives at tau; lnTau = Math.Log(tau), delta is not used</summary>
    public IdealDerivatives Evaluate(double delta, double tau, double lnTau)
    {
        double invTau = 1.0 / tau;
        double aOverTau = _a * invTau;
        return new IdealDerivatives(_a * lnTau, aOverTau, -aOverTau * invTau);
    }
}
