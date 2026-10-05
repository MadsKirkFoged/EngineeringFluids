using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// Thermal conductivity of water, IAPWS 2011 (Huber et al., J. Phys. Chem. Ref. Data 41 (2012) 033102), including its
/// critical enhancement: a line-by-line port of CoolProp 6.4's TransportRoutines::conductivity_hardcoded_water (source
/// commit c2bd2d9), with its constants (pi to 10 digits, R = 461.51805 J/kg/K) and its order of operations.
/// </summary>
/// <remarks>
/// The correlation is written in fixed units, so it works on plain numbers internally. Its critical enhancement needs
/// from the EOS (d rho/d p)_T at the state and at the reference temperature T_R = 1.5 Tc, cp, cv and the viscosity:
/// the state overload gathers those inputs (the viscosity is the state's cached one), and
/// <see cref="Conductivity(Temperature, Density, double, double, double, double, double, SpecificHeatCapacity, SpecificHeatCapacity, DynamicViscosity)"/>
/// is the correlation itself.
/// <para>
/// In two-phase the state is the bulk one - the saturation temperature and the mixture density, with cp, cv, the
/// viscosity and the EOS derivatives there - exactly as CoolProp does.
/// </para>
/// <para>
/// One deliberate difference from CoolProp's source: the dilute-gas term's Tbar^2, Tbar^3 and Tbar^4 are products, not
/// pow() calls, which would cost more than the whole rest of the correlation. The result is still CoolProp's to within
/// 4e-16 (and bit-identical at most states).
/// </para>
/// </remarks>
public static class WaterThermalConductivity
{
    // Reducing values (lambda* = 1e-3 W/m/K, mu* = 1e-6 Pa s)
    private const double Tstar = 647.096, RhoStar = 322, PStar = 22064000, LambdaStar = 1e-3, MuStar = 1e-6;
    private const double R = 461.51805; // J/kg/K - CoolProp's literal here, not gas_constant/molar_mass

    // Finite density: lambdabar_1 = exp(rhobar * sum L_ij * (1/Tbar - 1)^i * (rhobar - 1)^j), L_34 = L_35 = 0
    private const double L00 = 1.60397357, L01 = -0.646013523, L02 = 0.111443906, L03 = 0.102997357, L04 = -0.0504123634, L05 = 0.00609859258;
    private const double L10 = 2.33771842, L11 = -2.78843778, L12 = 1.53616167, L13 = -0.463045512, L14 = 0.0832827019, L15 = -0.00719201245;
    private const double L20 = 2.19650529, L21 = -4.54580785, L22 = 3.55777244, L23 = -1.40944978, L24 = 0.275418278, L25 = -0.0205938816;
    private const double L30 = -1.21051378, L31 = 1.60812989, L32 = -0.621178141, L33 = 0.0716373224;
    private const double L40 = -2.7203370, L41 = 4.57586331, L42 = -3.18369245, L43 = 1.1168348, L44 = -0.19268305, L45 = 0.012913842;

    // Critical enhancement (CoolProp's names: GAMMA is the amplitude, gamma the exponent)
    private const double Nu = 0.630, GAMMA = 177.8514, Gamma = 1.239, Xi0 = 0.13, Lambda0 = 0.06, TrBar = 1.5, QdBar = 1 / 0.4;
    private const double Pi = 3.141592654; // as in CoolProp

    // alphaR on the reference isotherm tau = 1/1.5 (its tau-only factors computed once)
    private static readonly WaterModel ReferenceIsotherm = WaterModel.AtTau(1 / TrBar, Math.Log(1 / TrBar));

    /// <summary>Thermal conductivity at the state's (T, rho)</summary>
    public static ThermalConductivity Conductivity(HelmholtzFluid<WaterModel> state)
    {
        // CoolProp evaluates the reference derivatives here at the EOS delta, which is at most one bit from the delta
        // the viscosity evaluated them at (rho / 322 kg/m3) - so the viscosity's are reused (it is needed anyway), which
        // changes the conductivity by ~1e-16 and saves one evaluation of the residual Helmholtz energy
        DynamicViscosity viscosity = state.DynamicViscosity;
        double delta = state.Delta;
        if (!state.TryGetTransportShared(out double referenceDDelta, out double referenceDDelta2))
            ReferenceIsotherm.ResidualDelta(delta, out referenceDDelta, out referenceDDelta2);
        return Conductivity(state.Temperature, state.Density, delta, state.AlphaR_dDelta, state.AlphaR_dDelta2,
                            referenceDDelta, referenceDDelta2, state.Cp, state.Cv, viscosity);
    }

    /// <summary>
    /// Thermal conductivity from the EOS inputs: the EOS's reduced density <paramref name="delta"/>, d(alphaR)/d(delta)
    /// and d2(alphaR)/d(delta)2 at the state and the same at the reference temperature (tau = 1/1.5, same delta), cp,
    /// cv and the viscosity at the state.
    /// </summary>
    public static ThermalConductivity Conductivity(Temperature temperature, Density density, double delta,
                                                   double alphaR_dDelta, double alphaR_dDelta2,
                                                   double referenceAlphaR_dDelta, double referenceAlphaR_dDelta2,
                                                   SpecificHeatCapacity cp, SpecificHeatCapacity cv, DynamicViscosity viscosity)
    {
        double T = temperature.Kelvin;
        double Tbar = T / Tstar;
        double rhobar = density.KilogramPerCubicMeter / RhoStar;

        // Dilute gas
        double Tbar2 = Tbar * Tbar;
        double lambdabar_0 = Math.Sqrt(Tbar) / (2.443221e-3 + 1.323095e-2 / Tbar + 6.770357e-3 / Tbar2 - 3.454586e-3 / (Tbar2 * Tbar) + 4.096266e-4 / (Tbar2 * Tbar2));

        // Finite density: the terms (L_ij * a^i) * b^j summed i outer, j inner, as CoolProp does (powInt is repeated
        // multiplication); it adds the zero L_34 and L_35 too, which changes nothing
        double a = 1.0 / Tbar - 1.0;
        double a2 = a * a, a3 = a2 * a, a4 = a3 * a;
        double b = rhobar - 1;
        double b2 = b * b, b3 = b2 * b, b4 = b3 * b, b5 = b4 * b;
        double sum = L00;
        sum += L01 * b;
        sum += L02 * b2;
        sum += L03 * b3;
        sum += L04 * b4;
        sum += L05 * b5;
        sum += L10 * a;
        sum += L11 * a * b;
        sum += L12 * a * b2;
        sum += L13 * a * b3;
        sum += L14 * a * b4;
        sum += L15 * a * b5;
        sum += L20 * a2;
        sum += L21 * a2 * b;
        sum += L22 * a2 * b2;
        sum += L23 * a2 * b3;
        sum += L24 * a2 * b4;
        sum += L25 * a2 * b5;
        sum += L30 * a3;
        sum += L31 * a3 * b;
        sum += L32 * a3 * b2;
        sum += L33 * a3 * b3;
        sum += L40 * a4;
        sum += L41 * a4 * b;
        sum += L42 * a4 * b2;
        sum += L43 * a4 * b3;
        sum += L44 * a4 * b4;
        sum += L45 * a4 * b5;
        double lambdabar_1 = Math.Exp(rhobar * sum);

        // Critical enhancement. The state's alphaR derivatives are multiplied by rhobar, the reference second
        // derivative by delta - as in CoolProp.
        double drhodp = 1 / (R * T * (1 + 2 * rhobar * alphaR_dDelta + rhobar * rhobar * alphaR_dDelta2));
        double drhobar_dpbar = PStar / RhoStar * drhodp;
        double drhodp_Trbar = 1 / (R * TrBar * Tstar * (1 + 2 * rhobar * referenceAlphaR_dDelta + delta * delta * referenceAlphaR_dDelta2));
        double drhobar_dpbar_Trbar = PStar / RhoStar * drhodp_Trbar;
        double cpSI = cp.JoulePerKilogramKelvin;
        double cvSI = cv.JoulePerKilogramKelvin;
        double cpbar = cpSI / R;
        double mubar = viscosity.PascalSecond / MuStar;
        double DELTAchibar_T = rhobar * (drhobar_dpbar - drhobar_dpbar_Trbar * TrBar / Tbar);
        double xi = DELTAchibar_T < 0 ? 0 : Xi0 * Math.Pow(DELTAchibar_T / Lambda0, Nu / Gamma);
        double y = QdBar * xi;

        double Z;
        double kappa = cpSI / cvSI;
        if (y < 1.2e-7)
            Z = 0;
        else
            Z = 2 / (Pi * y) * (((1 - 1 / kappa) * Math.Atan(y) + y / kappa) - (1 - Math.Exp(-1 / (1 / y + y * y / 3 / rhobar / rhobar))));

        double lambdabar_2 = GAMMA * rhobar * cpbar * Tbar / mubar * Z;

        return ThermalConductivity.FromWattPerMeterKelvin((lambdabar_0 * lambdabar_1 + lambdabar_2) * LambdaStar);
    }
}
