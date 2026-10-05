namespace EngineeringFluids.Transport;

/// <summary>
/// The thermodynamic state the generic transport correlations (<see cref="ViscosityModel"/>, <see cref="ConductivityModel"/>)
/// read, in plain SI numbers. <see cref="HelmholtzTransportState{TModel}"/> supplies it from a
/// <see cref="Fluids.HelmholtzFluid{TModel}"/>; a test can supply it from CoolProp.
/// </summary>
/// <remarks>
/// The correlations are generic over the implementing struct, so the JIT compiles them per state type with these
/// members inlined - no interface dispatch at runtime. Each correlation reads only what its form needs: most need just
/// the temperature and density, so the equation-of-state members (derivatives, cp, cv, ...) are only evaluated for the
/// few forms that use them (friction theory, Olchowy-Sengers critical enhancement, ...).
/// </remarks>
public interface ITransportState
{
    /// <summary>T [K]</summary>
    double Temperature { get; }

    /// <summary>rho [mol/m3]</summary>
    double MolarDensity { get; }

    /// <summary>rho [kg/m3]</summary>
    double MassDensity { get; }

    /// <summary>The EOS's tau = T_reducing / T</summary>
    double Tau { get; }

    /// <summary>The EOS's delta = rho / rho_reducing</summary>
    double Delta { get; }

    /// <summary>p [Pa] (friction theory)</summary>
    double Pressure { get; }

    /// <summary>(dp/dT) at constant density [Pa/K] (friction theory)</summary>
    double DpDTConstantDensity { get; }

    /// <summary>The EOS's gas constant R [J/mol/K]</summary>
    double GasConstant { get; }

    /// <summary>cp [J/mol/K] (critical enhancement)</summary>
    double MolarCp { get; }

    /// <summary>cv [J/mol/K] (critical enhancement)</summary>
    double MolarCv { get; }

    /// <summary>The full viscosity at this state [Pa s] (critical enhancement of the conductivity)</summary>
    double Viscosity { get; }

    /// <summary>d2(alpha0)/d(tau)2 of the EOS (Ethane's dilute conductivity)</summary>
    double Alpha0_dTau2 { get; }

    /// <summary>alphar of the EOS (the residual entropy of the rho*sr viscosity)</summary>
    double AlphaR { get; }

    /// <summary>d(alphar)/d(tau) of the EOS (the residual entropy of the rho*sr viscosity)</summary>
    double AlphaR_dTau { get; }

    /// <summary>d(alphar)/d(delta) of the EOS (critical enhancement)</summary>
    double AlphaR_dDelta { get; }

    /// <summary>d2(alphar)/d(delta)2 of the EOS (critical enhancement)</summary>
    double AlphaR_dDelta2 { get; }

    /// <summary>
    /// d(alphar)/d(delta) and d2(alphar)/d(delta)2 at this state's delta and another <paramref name="tau"/> - CoolProp's
    /// calc_alphar_deriv_nocache, which the Olchowy-Sengers critical enhancement calls at its reference temperature.
    /// </summary>
    void AlphaR_DeltaDerivativesAtTau(double tau, out double dDelta, out double dDelta2);
}
