using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The dilute-gas (zero-density) viscosity eta0(T) [Pa s]: CoolProp's TRANSPORT.viscosity.dilute forms
/// (TransportRoutines::viscosity_dilute_*; unchanged from CoolProp 6.4 to 8.0, which adds CO2's Laesecke-Muzny form). Built from a fluid file's coefficients through the factory methods, which
/// are named after the JSON "type" (or "hardcoded") value.
/// </summary>
public sealed class ViscosityDilute
{
    private enum Kind : byte { CollisionIntegral, KineticTheory, PowersOfT, PowersOfTr, CollisionIntegralPowersOfTstar, Ethane, Cyclohexane, CarbonDioxideLaesecke2017 }

    private readonly Kind _kind;
    private readonly PowerSum? _sum;
    private readonly double _epsilonOverK;   // K
    private readonly double _molarMassKgKmol; // kg/kmol
    private readonly double _sigmaNm2;       // nm^2
    private readonly double _c;              // the form's leading constant
    private readonly double _tReducing;      // K

    private ViscosityDilute(Kind kind, PowerSum? sum = null, double epsilonOverK = double.NaN, double molarMassKgKmol = double.NaN,
                            double sigmaNm2 = double.NaN, double c = double.NaN, double tReducing = double.NaN)
    {
        _kind = kind;
        _sum = sum;
        _epsilonOverK = epsilonOverK;
        _molarMassKgKmol = molarMassKgKmol;
        _sigmaNm2 = sigmaNm2;
        _c = c;
        _tReducing = tReducing;
    }

    /// <summary>
    /// "collision_integral": eta0 = C sqrt(M T) / (sigma^2 S), ln S = sum a_i (ln T*)^t_i, T* = T/(epsilon/k), with M in
    /// kg/kmol and sigma in nm.
    /// </summary>
    /// <param name="a">a_i</param>
    /// <param name="t">t_i</param>
    /// <param name="C">The JSON's "C" [Pa s with M in kg/kmol, sigma in nm]</param>
    /// <param name="molarMass">The JSON's "molar_mass" - the correlation's own, not necessarily the EOS's</param>
    /// <param name="sigmaEta">TRANSPORT.viscosity.sigma_eta</param>
    /// <param name="epsilonOverK">TRANSPORT.viscosity.epsilon_over_k</param>
    public static ViscosityDilute CollisionIntegral(double[] a, double[] t, double C, MolarMass molarMass, Length sigmaEta, Temperature epsilonOverK)
        => new(Kind.CollisionIntegral, new PowerSum(a, t), epsilonOverK.Kelvin, molarMass.KilogramPerMole * 1000,
               Math.Pow(sigmaEta.Meter * 1e9, 2), C);

    /// <summary>
    /// "kinetic_theory": Chapman-Enskog with Neufeld's empirical collision integral,
    /// eta0 = 26.692e-9 sqrt(M T) / (sigma^2 Omega22(T*)), M in kg/kmol (the EOS's molar mass), sigma in nm.
    /// </summary>
    public static ViscosityDilute KineticTheory(MolarMass eosMolarMass, Length sigmaEta, Temperature epsilonOverK)
        => new(Kind.KineticTheory, null, epsilonOverK.Kelvin, eosMolarMass.KilogramPerMole * 1000, Math.Pow(sigmaEta.Meter * 1e9, 2), 26.692e-9);

    /// <summary>
    /// "kinetic_theory" with the Lennard-Jones parameters CoolProp estimates (default_transport, Chung's method) when the
    /// fluid file gives none: sigma = 0.809 / (rho_reducing [mol/L])^(1/3) nm, epsilon/k = T_reducing / 1.2593, from the
    /// EOS's reducing state. The rho*sr viscosity of the refrigerants uses this.
    /// </summary>
    public static ViscosityDilute KineticTheoryChung(MolarMass eosMolarMass, Temperature reducingTemperature, Molarity reducingMolarDensity)
    {
        double rhoCritMolL = reducingMolarDensity.MolesPerCubicMeter / 1000.0;
        double sigma = 0.809 / Math.Pow(rhoCritMolL, 1.0 / 3.0) / 1e9; // m
        double epsilonOverK = reducingTemperature.Kelvin / 1.2593;       // K
        return KineticTheory(eosMolarMass, Length.FromMeter(sigma), Temperature.FromKelvin(epsilonOverK));
    }

    /// <summary>"powers_of_T": eta0 = sum a_i T^t_i</summary>
    public static ViscosityDilute PowersOfT(double[] a, double[] t)
        => new(Kind.PowersOfT, new PowerSum(a, t));

    /// <summary>"powers_of_Tr": eta0 = sum a_i (T/T_reducing)^t_i</summary>
    public static ViscosityDilute PowersOfTr(double[] a, double[] t, Temperature reducingTemperature)
        => new(Kind.PowersOfTr, new PowerSum(a, t), tReducing: reducingTemperature.Kelvin);

    /// <summary>"collision_integral_powers_of_Tstar": eta0 = C sqrt(T) / sum a_i (T/T_reducing)^t_i</summary>
    public static ViscosityDilute CollisionIntegralPowersOfTstar(double[] a, double[] t, Temperature reducingTemperature, double C)
        => new(Kind.CollisionIntegralPowersOfTstar, new PowerSum(a, t), c: C, tReducing: reducingTemperature.Kelvin);

    /// <summary>"hardcoded": "Ethane" - Friend, Ingham and Ely, JPCRD 20 (1991) 275 (TransportRoutines::viscosity_dilute_ethane)</summary>
    public static ViscosityDilute Ethane { get; } = new(Kind.Ethane, epsilonOverK: 245);

    /// <summary>"hardcoded": "Cyclohexane" - Tariq et al., JPCRD 43 (2014) 033101 (TransportRoutines::viscosity_dilute_cyclohexane)</summary>
    public static ViscosityDilute Cyclohexane { get; } = new(Kind.Cyclohexane);

    /// <summary>
    /// "hardcoded": "CarbonDioxideLaeseckeJPCRD2017" - Laesecke and Muzny, JPCRD 46 (2017) 013107, Eq. 4
    /// (TransportRoutines::viscosity_dilute_CO2_LaeseckeJPCRD2017, CoolProp 8.0)
    /// </summary>
    public static ViscosityDilute CarbonDioxideLaesecke2017 { get; } = new(Kind.CarbonDioxideLaesecke2017);

    /// <summary>eta0 [Pa s] at <paramref name="temperature"/> [K]</summary>
    public double Evaluate(double temperature)
    {
        double T = temperature;
        switch (_kind)
        {
            case Kind.CollisionIntegral:
            {
                double S = Math.Exp(_sum!.Evaluate(Math.Log(T / _epsilonOverK)));
                return _c * Math.Sqrt(_molarMassKgKmol * T) / (_sigmaNm2 * S);
            }
            case Kind.KineticTheory:
            {
                double Tstar = T / _epsilonOverK;
                double OMEGA22 = 1.16145 * Math.Pow(Tstar, -0.14874) + 0.52487 * Math.Exp(-0.77320 * Tstar) + 2.16178 * Math.Exp(-2.43787 * Tstar);
                return _c * Math.Sqrt(_molarMassKgKmol * T) / (_sigmaNm2 * OMEGA22);
            }
            case Kind.PowersOfT:
                return _sum!.Evaluate(T);
            case Kind.PowersOfTr:
                return _sum!.Evaluate(T / _tReducing);
            case Kind.CollisionIntegralPowersOfTstar:
                return _c * Math.Sqrt(T) / _sum!.Evaluate(T / _tReducing);
            case Kind.Ethane:
                return EthaneDilute(T);
            case Kind.Cyclohexane:
            {
                double S_eta = Math.Exp(-1.5093 + 364.87 / T - 39537 / (T * T)); // nm^2
                return 0.19592 * Math.Sqrt(T) / S_eta / 1e6;
            }
            case Kind.CarbonDioxideLaesecke2017:
                return CarbonDioxideLaeseckeDilute(T);
            default:
                throw new InvalidOperationException($"Unknown dilute viscosity form {_kind}.");
        }
    }

    // Laesecke and Muzny 2017, Eq. 4, expression for expression as CoolProp 8.0 has it (with Math.Pow, the C runtime pow
    // CoolProp calls, so the bits agree); pow(T, 1/3), which CoolProp writes three times, is evaluated once
    private static double CarbonDioxideLaeseckeDilute(double T)
    {
        const double a0 = 1749.354893188350, a1 = -369.069300007128, a2 = 5423856.34887691, a3 = -2.21283852168356,
                     a4 = -269503.247933569, a5 = 73145.021531826, a6 = 5.34368649509278;
        double sqrtT = Math.Sqrt(T);
        double cbrtT = Math.Pow(T, 1.0 / 3.0);
        double den = a0 + a1 * Math.Pow(T, 1.0 / 6.0) + a2 * Math.Exp(a3 * cbrtT) + (a4 + a5 * cbrtT) / Math.Exp(cbrtT) + a6 * sqrtT;
        return 0.0010055 * sqrtT / den; // Pa s
    }

    // Omega(2,2) = sum_{i=1..9} C_i (T*)^((i-1)/3 - 1) = (1/T*) sum C_i y^(i-1), y = cbrt(T*): Horner in y instead of
    // CoolProp's nine pow calls (CoolProp's exponents (i-1)/3.0 - 1 are themselves rounded thirds)
    private static double EthaneDilute(double T)
    {
        const double e_k = 245;
        double Tstar = T / e_k;
        double y = Math.Cbrt(Tstar);
        double s = -9.6570437074e-3;
        s = s * y + 0.20966101390;
        s = s * y + -1.8739245042;
        s = s * y + 8.9488430959;
        s = s * y + -24.615921140;
        s = s * y + 41.288861858;
        s = s * y + -37.189364917;
        s = s * y + 16.918880086;
        s = s * y + -3.0328138281;
        double OMEGA_2_2 = s / Tstar;
        return 12.0085 * Math.Sqrt(Tstar) * OMEGA_2_2 / 1e6;
    }
}
