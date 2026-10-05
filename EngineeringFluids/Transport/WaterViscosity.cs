using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// Viscosity of water, IAPWS 2008 (Huber et al., J. Phys. Chem. Ref. Data 38 (2009) 101), including its critical
/// enhancement: a line-by-line port of CoolProp 6.4's TransportRoutines::viscosity_water_hardcoded and visc_Helper
/// (source commit c2bd2d9), with its constants and its order of operations.
/// </summary>
/// <remarks>
/// The correlation is written in fixed units, so it works on plain numbers internally. Its critical enhancement needs
/// the EOS's (d rho/d p)_T at the state and at the reference temperature T_R = 1.5 Tc: the state overload gathers those
/// inputs, and <see cref="Viscosity(Temperature, Density, double, double, double, double)"/> is the correlation itself.
/// <para>
/// In two-phase the state is the bulk one - the saturation temperature and the mixture density, with the EOS
/// derivatives there - exactly as CoolProp does.
/// </para>
/// </remarks>
public static class WaterViscosity
{
    // Reducing values (mu* = 1e-6 Pa s)
    private const double Tstar = 647.096;  // K
    private const double RhoStar = 322;    // kg/m3
    private const double PStar = 22.064e6; // Pa

    // CoolProp computes it as gas_constant/molar_mass of the EOS (the conductivity routine uses the literal 461.51805)
    private const double RWater = 8.314371357587 / 0.018015268; // J/kg/K

    // Finite density: mubar_1 = exp(rhobar * sum H_ij * (1/Tbar - 1)^i * (rhobar - 1)^j), the 21 nonzero H_ij
    private const double H00 = 5.20094e-1, H10 = 8.50895e-2, H20 = -1.08374, H30 = -2.89555e-1;
    private const double H01 = 2.22531e-1, H11 = 9.99115e-1, H21 = 1.88797, H31 = 1.26613, H51 = 1.20573e-1;
    private const double H02 = -2.81378e-1, H12 = -9.06851e-1, H22 = -7.72479e-1, H32 = -4.89837e-1, H42 = -2.57040e-1;
    private const double H03 = 1.61913e-1, H13 = 2.57399e-1;
    private const double H04 = -3.25372e-2, H34 = 6.98452e-2;
    private const double H45 = 8.72102e-3;
    private const double H36 = -4.35673e-3, H56 = -5.93264e-4;

    // Critical enhancement
    private const double XMu = 0.068, Qc = 1 / 1.9, Qd = 1 / 1.1, Nu = 0.630, Gamma = 1.239, Zeta0 = 0.13, Lambda0 = 0.06;
    private const double TbarR = 1.5; // the reference temperature T_R = 1.5 Tc, reduced

    // alphaR on the reference isotherm tau = 1/1.5 (its tau-only factors computed once)
    private static readonly WaterModel ReferenceIsotherm = WaterModel.AtTau(1 / TbarR, Math.Log(1 / TbarR));

    /// <summary>Viscosity at the state's (T, rho)</summary>
    public static DynamicViscosity Viscosity(HelmholtzFluid<WaterModel> state)
    {
        // CoolProp evaluates the reference derivatives at delta = rho / (322 kg/m3), not at the EOS delta
        Density density = state.Density;
        ReferenceIsotherm.ResidualDelta(density.KilogramPerCubicMeter / RhoStar, out double referenceDDelta, out double referenceDDelta2);

        // The conductivity needs the same two numbers (at its own delta, at most one bit from this one): share them
        state.SetTransportShared(referenceDDelta, referenceDDelta2);
        return Viscosity(state.Temperature, density, state.AlphaR_dDelta, state.AlphaR_dDelta2, referenceDDelta, referenceDDelta2);
    }

    /// <summary>
    /// Viscosity from the EOS inputs: d(alphaR)/d(delta) and d2(alphaR)/d(delta)2 at the state, and the same at the
    /// reference temperature (tau = 1/1.5) and delta = rho / (322 kg/m3).
    /// </summary>
    public static DynamicViscosity Viscosity(Temperature temperature, Density density, double alphaR_dDelta, double alphaR_dDelta2,
                                             double referenceAlphaR_dDelta, double referenceAlphaR_dDelta2)
    {
        double T = temperature.Kelvin;
        double Tbar = T / Tstar;
        double rhobar = density.KilogramPerCubicMeter / RhoStar;

        // Dilute gas (CoolProp's powInt is repeated multiplication)
        double mubar_0 = 100.0 * Math.Sqrt(Tbar) / (1.67752 + 2.20462 / Tbar + 0.6366564 / (Tbar * Tbar) - 0.241605 / (Tbar * Tbar * Tbar));

        // Finite density: the terms a^i * (H_ij * b^j) summed i outer, j inner, as CoolProp does; it adds the zero
        // H_ij too, which changes nothing
        double a = 1 / Tbar - 1;
        double a2 = a * a, a3 = a2 * a, a4 = a3 * a, a5 = a4 * a;
        double b = rhobar - 1;
        double b2 = b * b, b3 = b2 * b, b4 = b3 * b, b5 = b4 * b, b6 = b5 * b;
        double sum = H00;
        sum += H01 * b;
        sum += H02 * b2;
        sum += H03 * b3;
        sum += H04 * b4;
        sum += a * H10;
        sum += a * (H11 * b);
        sum += a * (H12 * b2);
        sum += a * (H13 * b3);
        sum += a2 * H20;
        sum += a2 * (H21 * b);
        sum += a2 * (H22 * b2);
        sum += a3 * H30;
        sum += a3 * (H31 * b);
        sum += a3 * (H32 * b2);
        sum += a3 * (H34 * b4);
        sum += a3 * (H36 * b6);
        sum += a4 * (H42 * b2);
        sum += a4 * (H45 * b5);
        sum += a5 * (H51 * b);
        sum += a5 * (H56 * b6);
        double mubar_1 = Math.Exp(rhobar * sum);

        // Critical enhancement. CoolProp's "delta" here is rhobar, though the alphaR derivatives are in the EOS's delta.
        double delta = rhobar;
        double drhodp = 1 / (RWater * T * (1 + 2 * delta * alphaR_dDelta + delta * delta * alphaR_dDelta2));
        double drhobar_dpbar = PStar / RhoStar * drhodp;
        double drhodp_R = 1 / (RWater * TbarR * Tstar * (1 + 2 * rhobar * referenceAlphaR_dDelta + delta * delta * referenceAlphaR_dDelta2));
        double drhobar_dpbar_R = PStar / RhoStar * drhodp_R;
        double DeltaChibar = rhobar * (drhobar_dpbar - drhobar_dpbar_R * TbarR / Tbar);

        // CoolProp clamps DeltaChibar at 0, where zeta = 0, Y = 0 and mubar_2 = exp(0) = 1 exactly (a NaN goes on through)
        double mubar_2 = 1;
        if (!(DeltaChibar <= 0))
        {
            double zeta = Zeta0 * Math.Pow(DeltaChibar / Lambda0, Nu / Gamma);
            double Y;
            if (zeta < 0.3817016416)
            {
                double qdZeta = Qd * zeta;
                double qcZeta = Qc * zeta;
                Y = 1.0 / 5.0 * Qc * zeta * (qdZeta * qdZeta * qdZeta * qdZeta * qdZeta) * (1 - qcZeta + qcZeta * qcZeta - 765.0 / 504.0 * (qdZeta * qdZeta));
            }
            else
            {
                double qdZeta = Qd * zeta;
                double qcZeta = Qc * zeta;
                double qcZeta2 = qcZeta * qcZeta;
                double psi_D = Math.Acos(Math.Pow(1 + qdZeta * qdZeta, -1.0 / 2.0));
                double w = Math.Sqrt(Math.Abs((qcZeta - 1) / (qcZeta + 1))) * Math.Tan(psi_D / 2.0);
                double L = qcZeta > 1 ? Math.Log((1 + w) / (1 - w)) : 2 * Math.Atan(Math.Abs(w));
                Y = 1.0 / 12.0 * Math.Sin(3 * psi_D) - 1 / (4 * Qc * zeta) * Math.Sin(2 * psi_D)
                    + 1.0 / qcZeta2 * (1 - 5.0 / 4.0 * qcZeta2) * Math.Sin(psi_D)
                    - 1.0 / (qcZeta2 * qcZeta) * ((1 - 3.0 / 2.0 * qcZeta2) * psi_D - Math.Pow(Math.Abs(qcZeta2 - 1), 3.0 / 2.0) * L);
            }
            mubar_2 = Math.Exp(XMu * Y);
        }

        return DynamicViscosity.FromPascalSecond(mubar_0 * mubar_1 * mubar_2 / 1e6);
    }
}
