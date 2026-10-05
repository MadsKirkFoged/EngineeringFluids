namespace EngineeringFluids.Helmholtz.Terms;

/// <summary>
/// The ideal-gas term alpha0 = a1 + a2*tau (CoolProp's IdealGasHelmholtzEnthalpyEntropyOffset): it moves the zero of
/// entropy (a1) and of enthalpy (a2) to the fluid file's reference state - "IIR" is h = 200 kJ/kg and s = 1 kJ/kg/K for
/// the saturated liquid at 0 C. CoolProp adds it as a term of its own after the lead term (its
/// EnthalpyEntropyOffsetCore), so it is kept separate here too rather than folded into the lead term's a1 and a2.
/// </summary>
public sealed class IdealEnthalpyEntropyOffsetTerm
{
    private readonly double _a1, _a2;

    /// <param name="a1">"a1"</param>
    /// <param name="a2">"a2"</param>
    /// <param name="reference">"reference", the name of the reference state (documentation only, as in CoolProp)</param>
    public IdealEnthalpyEntropyOffsetTerm(double a1, double a2, string reference)
    {
        _a1 = a1;
        _a2 = a2;
        Reference = reference;
    }

    /// <summary>The reference state the offset moves h and s to (e.g. "IIR", "NBP", "ASHRAE")</summary>
    public string Reference { get; }

    /// <summary>alpha0 and its tau derivatives at tau; delta and lnTau are not used</summary>
    public IdealDerivatives Evaluate(double delta, double tau, double lnTau)
        => new IdealDerivatives(_a1 + _a2 * tau, _a2, 0.0);
}
