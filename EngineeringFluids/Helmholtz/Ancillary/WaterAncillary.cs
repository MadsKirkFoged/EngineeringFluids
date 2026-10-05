using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Helmholtz.Ancillary;

/// <summary>
/// Saturation ancillaries of water: CoolProp's own (Water.json), the seeds the saturation solvers start from until
/// fitted tables replace them. With theta = 1 - T/Tc:
/// <code>
/// p    = pc   * exp(Tc/T * sum n_i theta^t_i)   max 0.014 % from the EOS dome (CoolProp's figure)
/// rhoL = rhoc * (1 + sum n_i theta^t_i)          max 0.14 %, polished on the EOS below 620 K (see BubbleDensity)
/// rhoV = rhoc * exp(Tc/T * sum n_i theta^t_i)   max 0.25 %
/// </code>
/// Below the triple point the triple-point value is returned, at and above Tc the critical one; NaN stays NaN.
/// <see cref="SaturationTemperature"/> inverts the pressure curve by Newton on ln p (to ~1e-12 K), so the pair is
/// consistent to rounding.
/// </summary>
public static class WaterAncillary
{
    private const double Tc = 647.096;          // K
    private const double Ttriple = 273.16;      // K
    private const double Pc = 22064000.0;       // Pa
    private const double RhoC = 17873.72799560906; // mol/m3
    private const double ThetaMax = 1 - Ttriple / Tc;
    private const double GasConstant = 8.314371357587; // J/mol/K, IAPWS-95 as CoolProp has it
    private const double PolishThetaMin = 1 - 620 / Tc; // BubbleDensity is polished on the EOS below 620 K

    // pS (CoolProp type "pV", exponential, using_tau_r)
    private static ReadOnlySpan<double> PressureN => [-9.75639641045262, 3.3357600887120102, -1.10029278432831, 0.02037617155190105, -2.6668589845604367, 6.676721087238668];
    private static ReadOnlySpan<double> PressureT => [1.018, 1.206, 2.327, 5.753, 4.215, 14.951];

    // rhoL (type "rhoLnoexp")
    private static ReadOnlySpan<double> LiquidN => [0.8157021355019343, 2.0434712177006693, -78.58278372496308, 1026.4273940070307, -2290.5642779377695, 8420.141408210317];
    private static ReadOnlySpan<double> LiquidT => [0.276, 0.455, 7.127, 9.846, 11.707, 17.805];

    // rhoV (type "rhoV", exponential, using_tau_r)
    private static ReadOnlySpan<double> VaporN => [0.9791749335365787, -2.6190679042770215, -3.9166443712365235, -20.313306821636637, 16.497589490043744, -125.36580458432083];
    private static ReadOnlySpan<double> VaporT => [0.21, 0.262, 0.701, 3.909, 4.076, 17.459];

    // ln(p/pc) at the triple point, the lower end of SaturationTemperature's range
    private static readonly double LnPressureRatioTriple = LnPressureRatio(ThetaMax, out _);

    // theta = 1 - T/Tc clamped to [0, ThetaMax]; NaN stays NaN
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static double Theta(Temperature t)
    {
        double theta = 1.0 - t.Kelvin / Tc;
        return theta < 0 ? 0 : theta > ThetaMax ? ThetaMax : theta;
    }

    // sum n_i theta^t_i, theta^t = exp(t ln theta) (theta = 0 gives 0: every t > 0)
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static double Sum(ReadOnlySpan<double> n, ReadOnlySpan<double> t, double lnTheta)
    {
        double sum = 0;
        for (int i = 0; i < n.Length && i < t.Length; i++)
            sum += n[i] * Math.Exp(t[i] * lnTheta);
        return sum;
    }

    // ln(p/pc) = sum n_i theta^t_i / (1 - theta) and its theta derivative
    private static double LnPressureRatio(double theta, out double dTheta)
    {
        ReadOnlySpan<double> n = PressureN, t = PressureT;
        double lnTheta = Math.Log(theta);
        double sum = 0, dSum = 0;
        for (int i = 0; i < n.Length && i < t.Length; i++)
        {
            double term = n[i] * Math.Exp(t[i] * lnTheta);
            sum += term;
            dSum += term * t[i];
        }
        double invOneMinusTheta = 1.0 / (1.0 - theta);
        dTheta = (dSum / theta + sum * invOneMinusTheta) * invOneMinusTheta;
        return sum * invOneMinusTheta;
    }

    public static Pressure SaturationPressure(Temperature t)
    {
        double theta = Theta(t);
        return Pressure.FromPascal(Pc * Math.Exp(Sum(PressureN, PressureT, Math.Log(theta)) / (1.0 - theta)));
    }

    /// <summary>The inverse of <see cref="SaturationPressure"/>: Newton on ln p in theta, from a Clausius-Clapeyron start, kept inside a bisection bracket</summary>
    public static Temperature SaturationTemperature(Pressure p)
    {
        double pa = p.Pascal;
        if (double.IsNaN(pa))
            return Temperature.FromKelvin(double.NaN);

        double y = Math.Log(pa / Pc);
        if (!(y < 0))
            return Temperature.FromKelvin(Tc);
        if (!(y > LnPressureRatioTriple))
            return Temperature.FromKelvin(Ttriple);

        // ln(p/pc) is close to linear in 1/T = (1 - theta)/Tc between the triple and the critical point
        double invT = 1.0 / Tc - y / LnPressureRatioTriple * (1.0 / Tc - 1.0 / Ttriple);
        double theta = Math.Clamp(1.0 - 1.0 / (invT * Tc), 0, ThetaMax);
        double low = 0, high = ThetaMax; // ln(p/pc) falls with theta: above y at low, below at high

        for (int iter = 0; iter < 50; iter++)
        {
            double f = LnPressureRatio(theta, out double df) - y;
            if (f > 0)
                low = theta;
            else
                high = theta;

            double next = theta - f / df;
            if (!(next > low && next < high))
                next = 0.5 * (low + high);

            // Newton converges quadratically, so a step of 1e-14 theta leaves the next one at rounding level
            bool converged = Math.Abs(next - theta) <= 1e-14 * theta;
            theta = next;
            if (converged)
                break;
        }
        return Temperature.FromKelvin(Tc * (1.0 - theta));
    }

    /// <summary>
    /// The saturated-liquid density: CoolProp's rhoL ancillary, then (below 620 K) two Newton steps on the EOS liquid
    /// isotherm toward the pressure of <see cref="SaturationPressure"/>.
    /// </summary>
    /// <remarks>
    /// The polish is what makes this a usable start for SaturationSolver.SolveAtT. Liquid water is so stiff that the
    /// fit's error (-0.087 % .. +0.095 % below 620 K) is MPa: a few hundredths of a percent too low is stretched liquid at
    /// negative pressure, where ln(phi) does not exist (at 1 bar CoolProp's rhoL gives Z = -0.006), and SolveAtT fails
    /// below ~400 K. Newton starts 0.2 % above the fit, on compressed liquid, where the isotherm is convex, so it
    /// approaches the root from above without stepping into the stretched region: within 2.8e-5 after one step, and
    /// after the second at the limit the pressure fit's error (up to 1e-4) sets through dp/K_T - below 1e-8 up to
    /// 500 K, 7e-6 at 600 K (measured against CoolProp). Closer to Tc the liquid is compressible enough that this exceeds
    /// the fit's own error (1.3e-3 at 646 K), and there the fit is a working start as it is.
    /// Cost: one isotherm set-up and two residual evaluations, ~0.5 microseconds - the fitted tables will remove it.
    /// </remarks>
    public static Molarity BubbleDensity(Temperature t)
    {
        double theta = Theta(t);
        double seed = RhoC * (1.0 + Sum(LiquidN, LiquidT, Math.Log(theta)));
        if (!(theta > PolishThetaMin))
            return Molarity.FromMolesPerCubicMeter(seed); // NaN, or above 620 K

        double pSat = Pc * Math.Exp(Sum(PressureN, PressureT, Math.Log(theta)) / (1.0 - theta));
        double tau = 1.0 / (1.0 - theta);
        double rt = GasConstant * Tc * (1.0 - theta);
        WaterModel isotherm = WaterModel.AtTau(tau, Math.Log(tau));

        double rho = 1.002 * seed;
        for (int step = 0; step < 2; step++)
        {
            double delta = rho / RhoC;
            isotherm.ResidualDelta(delta, out double a1, out double a2);
            double p = rho * rt * (1.0 + delta * a1);
            double dpdrho = rt * (1.0 + 2.0 * delta * a1 + delta * delta * a2);
            if (!(dpdrho > 0))
                return Molarity.FromMolesPerCubicMeter(seed);
            rho -= (p - pSat) / dpdrho;
        }
        return Molarity.FromMolesPerCubicMeter(rho);
    }

    public static Molarity DewDensity(Temperature t)
    {
        double theta = Theta(t);
        return Molarity.FromMolesPerCubicMeter(RhoC * Math.Exp(Sum(VaporN, VaporT, Math.Log(theta)) / (1.0 - theta)));
    }
}
