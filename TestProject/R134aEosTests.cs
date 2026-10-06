using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

namespace TestProject;

// The generated R134a model (Fluids/R134a.cs: Tillner-Roth and Baehr as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms one by one, numerical derivatives, the isotherm path against the
// full evaluation, the saturation solver against CoolProp's QT flash, the generated ancillary tables, and the fast
// two-phase flashes against the exact ones.
//
// CoolProp is never asked inside the dome at (T, rho), and never exactly at the critical point. Above 371.568 K CoolProp
// 6.4's saturation read R134a.json's critical-region splines (CoolProp 8's superancillary does not, see R134aParityTests),
// so from there to Tc the dome is checked against the EOS itself (equal pressure and Gibbs energy) and against the
// ancillary tables, which Tools/AncillaryGenerator fitted to the dome as it traced it independently, by continuation.
//
// CoolProp 6.4's tabulated critical point (374.21 K, 5017.053 mol/m3, 4059280 Pa) is not Tillner-Roth's: the EOS's own is
// 1.97 mK hotter, and the dome is still open at 374.21 K. CoolProp 8 locates the critical point on the EOS and states that
// one, and the model carries it; the ancillary tables close there.
[TestClass]
public class R134aEosTests
{
    // CoolProp 6.4's tabulated critical point
    private const double Tc = 374.21;
    private const double Ttriple = 169.85;
    private const double RhoCrit = 5017.053;    // mol/m3
    private const double MolarMass = 0.102032;  // kg/mol

    // Tillner-Roth's own critical point (Tools/AncillaryGenerator: dp/drho = d2p/drho2 = 0 from the tabulated one; CoolProp
    // 8's, as the model carries it, agrees to 8e-15 in T, 9e-9 in density)
    private const double TcEos = 374.2119665849483;
    private const double RhoCritEos = 5017.495576214297;  // mol/m3
    private const double PcEos = 4059276.3737908043;      // Pa

    // CoolProp 6.4's saturation read its critical-region splines from here
    private const double SplinesTmin = R134aParityTests.SplinesTmin;

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static R134a StateAt(double T, double rho)
        => new R134a { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over Tillner-Roth's whole range - triple point to 455 K, dilute gas to 1600 kg/m3 (p up to 70 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out. No temperature between
    // 374.17 K and the EOS's own Tc: there CoolProp's Tc and the EOS's dome disagree.
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            170, 175, 185, 200, 215, 233.15, 250, 263.15, 273.15, 283.15, 293.15, 303.15, 313.15, 323.15, 333.15, 343.15,
            353.15, 363.15, 368, 371, 372.5, 373.5, 374, 374.15, 374.25, 374.5, 375, 376, 378, 382, 390, 400, 420, 440, 454,
        ];
        double[] densities =
        [
            1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 200, 250, 300, 350, 400, 450, 480, 511.9, 540, 580, 620, 680, 750,
            820, 900, 980, 1050, 1120, 1180, 1240, 1300, 1350, 1400, 1450, 1500, 1540, 1580, 1600,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < TcEos)
                {
                    double rhoL = R134aModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = R134aModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                // Only states inside the EOS's range (p <= 70 MPa) with a positive pressure
                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 7e7))
                    continue;

                yield return (T, rho);
            }
        }
    }

    // Near the critical point cp, cv and w carry the cancellation of 1 + 2 delta alphaR_delta + ... (cp diverges): there
    // two evaluations of the same EOS differ by more than elsewhere
    private static bool NearCritical(double T, double rho) => Math.Abs(T - Tc) < 1 && Math.Abs(rho / (RhoCrit * MolarMass) - 1) < 0.15;

    [TestMethod]
    public void SinglePhaseProperties_MatchCoolProp()
    {
        var checks = new (string Name, Func<R134a, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
        {
            ("p", c => c.Pressure.Pascal, s => s.P, 1),
            ("h", c => c.Enthalpy.JoulePerKilogram, s => s.Hmass, 1e3),
            ("s", c => c.Entropy.JoulePerKilogramKelvin, s => s.Smass, 1),
            ("u", c => c.InternalEnergy.JoulePerKilogram, s => s.Umass, 1e3),
            ("cv", c => c.Cv.JoulePerKilogramKelvin, s => s.Cvmass, 1),
            ("cp", c => c.Cp.JoulePerKilogramKelvin, s => s.Cpmass, 1),
            ("w", c => c.SoundSpeed.MeterPerSecond, s => s.SpeedSound, 1),
            ("mu", c => c.DynamicViscosity.PascalSecond, s => s.Viscosity, 1e-9),
            ("k", c => c.Conductivity.WattPerMeterKelvin, s => s.Conductivity, 1e-6),
        };

        // [0] away from the critical point, [1] within 1 K and 15 % of rhoc
        var worst = new[] { checks.ToDictionary(c => c.Name, _ => (Err: 0.0, At: "")), checks.ToDictionary(c => c.Name, _ => (Err: 0.0, At: "")) };
        int points = 0;
        using var cp = new CoolPropAbstractState("R134a");
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            R134a c = StateAt(T, rho);
            int band = NearCritical(T, rho) ? 1 : 0;
            points++;
            foreach (var check in checks)
            {
                double expected = check.CoolProp(cp);
                Assert.IsTrue(double.IsFinite(expected), $"CoolProp gave {expected} for {check.Name} at {At(T, rho)}");
                double err = Math.Abs(check.Get(c) - expected) / Math.Max(Math.Abs(expected), check.Floor);
                if (err > worst[band][check.Name].Err)
                    worst[band][check.Name] = (err, At(T, rho));
            }
        }

        for (int band = 0; band < 2; band++)
        {
            foreach (var c in checks)
                Console.WriteLine($"{(band == 0 ? "" : "near Tc ")}{c.Name,-3} max rel dev {worst[band][c.Name].Err:E2} at {worst[band][c.Name].At}");
        }
        Console.WriteLine($"{points} points");

        Assert.IsTrue(points > 550, $"only {points} grid points");
        foreach (var c in checks)
        {
            // State functions to ~1e-12; the derived properties (and the conductivity's critical enhancement) to 1e-10, and
            // within 1 K of Tc to 1e-8
            double tol = c.Name is "cp" or "w" or "cv" or "k" ? 1e-10 : 1e-11;
            Assert.IsTrue(worst[0][c.Name].Err < tol, $"{c.Name}: {worst[0][c.Name].Err:E2} at {worst[0][c.Name].At}");
            Assert.IsTrue(worst[1][c.Name].Err < 1e-8, $"{c.Name} near Tc: {worst[1][c.Name].Err:E2} at {worst[1][c.Name].At}");
        }
    }

    // alpha0, alphaR and every derivative the properties use, term sum against term sum: the ideal part checks the lead,
    // ln(tau) and the two tau^t power terms (Tillner-Roth's cp0, no enthalpy/entropy offset: its constants are the IIR
    // reference state), the residual part the 21 power terms (one with t = -0.5). Relative to the value, with an absolute
    // floor of 1e-6 (alphaR and its derivatives vanish in the dilute gas).
    [TestMethod]
    public void HelmholtzTerms_MatchCoolProp()
    {
        using var cp = new CoolPropAbstractState("R134a");
        // [0] the values and first derivatives, [1] the second derivatives
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            double tau = cp.Tau, delta = cp.Delta;
            R134aModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
            foreach (var (name, ours, theirs) in new[]
            {
                ("alpha0", ideal.Value, cp.Alpha0), ("alpha0_tau", ideal.dTau, cp.Alpha0_dTau), ("alpha0_tautau", ideal.dTau2, cp.Alpha0_dTau2),
                ("alphar", residual.Value, cp.AlphaR), ("alphar_delta", residual.dDelta, cp.AlphaR_dDelta), ("alphar_tau", residual.dTau, cp.AlphaR_dTau),
                ("alphar_deltadelta", residual.dDelta2, cp.AlphaR_dDelta2), ("alphar_tautau", residual.dTau2, cp.AlphaR_dTau2),
                ("alphar_deltatau", residual.dDeltadTau, cp.AlphaR_dDeltadTau),
            })
            {
                double err = Math.Abs(ours - theirs) / Math.Max(Math.Abs(theirs), 1e-6);
                int k = name.EndsWith("tautau") || name.EndsWith("deltadelta") || name.EndsWith("deltatau") ? 1 : 0;
                if (err > worst[k])
                {
                    worst[k] = err;
                    worstAt[k] = $"{name} at {At(T, rho)}: {ours:R} vs {theirs:R}";
                }
            }
        }
        Console.WriteLine($"max rel dev of the Helmholtz terms: {worst[0]:E2} at {worstAt[0]}; second derivatives {worst[1]:E2} at {worstAt[1]}");
        Assert.IsTrue(worst[0] < 1e-12, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-10, $"{worst[1]:E2} at {worstAt[1]}");

        // The reference state Tillner-Roth's constants encode (IIR): h = 200 kJ/kg and s = 1 kJ/kg/K for the saturated
        // liquid at 0 C, to the constants' rounding
        var c = new R134a();
        c.UpdateXTExact(0, Temperature.FromKelvin(273.15));
        Console.WriteLine($"saturated liquid at 0 C: h = {c.Enthalpy.JoulePerKilogram:R} J/kg, s = {c.Entropy.JoulePerKilogramKelvin:R} J/kg/K");
        Assert.AreEqual(200e3, c.Enthalpy.JoulePerKilogram, 0.05);
        Assert.AreEqual(1e3, c.Entropy.JoulePerKilogramKelvin, 1e-4);
        Assert.AreEqual(CoolPropFunctions.PropsSI("H", "T", 273.15, "Q", 0, "R134a"), c.Enthalpy.JoulePerKilogram, 1e-9 * 200e3);
        Assert.AreEqual(CoolPropFunctions.PropsSI("S", "T", 273.15, "Q", 0, "R134a"), c.Entropy.JoulePerKilogramKelvin, 1e-9 * 1e3);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 300.0, 1e-3 };   // dilute gas
        yield return new object[] { 250.0, 0.02 };   // vapor
        yield return new object[] { 170.0, 3.13 };   // the triple-point liquid (the d = 10, l = 4 term)
        yield return new object[] { 273.15, 2.6 };   // liquid
        yield return new object[] { 371.0, 1.4 };    // near-critical liquid
        yield return new object[] { 375.0, 1.0 };    // just above Tc, at the critical density
        yield return new object[] { 374.5, 0.9 };    // near-critical, gas side
        yield return new object[] { 340.0, 0.3 };    // condenser vapor
        yield return new object[] { 454.0, 0.5 };    // hot
        yield return new object[] { 454.0, 2.9 };    // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        R134aModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        R134aModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
        return i;
    }

    [DataTestMethod]
    [DynamicData(nameof(DerivativePoints), DynamicDataSourceType.Method)]
    public void Derivatives_MatchFiniteDifferences(double T, double delta)
    {
        double tau = 374.18 / T;
        double hT = 1e-6 * tau, hD = 1e-6 * delta;
        ResidualDerivatives at = ResidualAt(tau, delta);
        ResidualDerivatives tp = ResidualAt(tau + hT, delta), tm = ResidualAt(tau - hT, delta);
        ResidualDerivatives dp = ResidualAt(tau, delta + hD), dm = ResidualAt(tau, delta - hD);

        void Near(double numerical, double analytic, string name)
            => Assert.AreEqual(numerical, analytic, 1e-6 * Math.Max(1e-3, Math.Abs(analytic)), $"{name} at T={T}, delta={delta}");

        Near((dp.Value - dm.Value) / (2 * hD), at.dDelta, "alphaR_delta");
        Near((tp.Value - tm.Value) / (2 * hT), at.dTau, "alphaR_tau");
        Near((dp.dDelta - dm.dDelta) / (2 * hD), at.dDelta2, "alphaR_deltadelta");
        Near((tp.dTau - tm.dTau) / (2 * hT), at.dTau2, "alphaR_tautau");
        Near((tp.dDelta - tm.dDelta) / (2 * hT), at.dDeltadTau, "alphaR_deltatau (via tau)");
        Near((dp.dTau - dm.dTau) / (2 * hD), at.dDeltadTau, "alphaR_deltatau (via delta)");

        IdealDerivatives i0 = IdealAt(tau, delta), ip = IdealAt(tau + hT, delta), im = IdealAt(tau - hT, delta);
        Near((ip.Value - im.Value) / (2 * hT), i0.dTau, "alpha0_tau");
        Near((ip.dTau - im.dTau) / (2 * hT), i0.dTau2, "alpha0_tautau");
    }

    [TestMethod]
    public void IsothermPath_MatchesFullEvaluation()
    {
        double worst = 0;
        string worstAt = "";
        var rng = new Random(134);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.822 (455 K) .. 2.203 (169.85 K), log-uniform delta 1e-6 .. 3.3; every 10th near the critical point
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.822 + (2.203 - 0.822) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.3) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            R134aModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            R134aModel isotherm = R134aModel.AtTau(tau, lnTau);
            isotherm.ResidualDelta(delta, out double value, out double dDelta, out double dDelta2);
            isotherm.ResidualDelta(delta, out double dDeltaOnly, out double dDelta2Only);

            Assert.AreEqual(dDelta, dDeltaOnly, 0.0, "the two ResidualDelta overloads");
            Assert.AreEqual(dDelta2, dDelta2Only, 0.0, "the two ResidualDelta overloads");

            foreach (var (a, b) in new[] { (value, full.Value), (dDelta, full.dDelta), (dDelta2, full.dDelta2) })
            {
                double err = Math.Abs(a - b) / Math.Max(Math.Abs(b), 1e-3);
                if (err > worst)
                {
                    worst = err;
                    worstAt = $"tau={tau:R}, delta={delta:R}: {a:R} vs {b:R}";
                }
            }
        }
        // The two sum the same 21 power terms in different orders (grouped by (l, d) on the isotherm)
        Console.WriteLine($"max rel dev isotherm vs full: {worst:E2} at {worstAt}");
        Assert.IsTrue(worst < 1e-12, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp's QT flash below its critical-region splines, and against the EOS itself above
    // ------------------------------------------------------------------
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToTheCriticalSplines()
    {
        var r = new R134a();
        // worst relative deviation of p, rhoL, rhoV: [0] triple point .. 200 K (psat 0.4 - 8 kPa), [1] 200 K .. 371.5 K
        var worst = new double[2, 3];
        var worstAt = new string[2, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 400).Select(i => Ttriple + i * (371.5 - Ttriple) / 399)
            .Concat(Enumerable.Range(0, 200).Select(i => Ttriple + i * 0.15));
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = r.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "R134a");
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "R134a");
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "R134a");

            int region = T < 200 ? 0 : 1;
            double[] err = [Math.Abs(sat.Psat.Pascal / p - 1), Math.Abs(sat.RhomolarL.MolesPerCubicMeter / rhoL - 1), Math.Abs(sat.RhomolarV.MolesPerCubicMeter / rhoV - 1)];
            for (int k = 0; k < 3; k++)
            {
                if (err[k] > worst[region, k])
                {
                    worst[region, k] = err[k];
                    worstAt[region, k] = $"{T:R} K";
                }
            }
        }
        string[] names = ["p", "rhoL", "rhoV"];
        for (int region = 0; region < 2; region++)
        {
            Console.WriteLine($"SolveAtT vs CoolProp QT, {(region == 0 ? "triple point .. 200 K" : "200 K .. 371.5 K")}: "
                + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})")));
        }

        Assert.AreEqual(0, failed, $"{failed} temperatures did not converge");
        // Both solve to ~1e-9 in p - near the triple point to the liquid's resolution: one ulp of ln(rhoL) is 2.5e-6 Pa of
        // its pressure, 6e-9 of 390 Pa
        double[,] tolerance = { { 1e-8, 1e-12, 2e-9 }, { 3e-9, 1e-10, 3e-9 } };
        for (int region = 0; region < 2; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{names[k]} {worst[region, k]:E2} at {worstAt[region, k]}");
        }
    }

    // From the critical splines' T_min to CoolProp's Tc, where CoolProp is no oracle: SolveAtT's states are phase equilibria
    // of the EOS (equal pressure and Gibbs energy, the EOS itself being CoolProp's to 1e-12) and lie on the ancillary
    // tables, which the generator fitted to the dome it traced by continuation, without SolveAtT
    [TestMethod]
    public void SolveAtT_IsThePhaseEquilibrium_UpToTc()
    {
        var r = new R134a();
        double worstP = 0, worstG = 0, worstTable = 0;
        foreach (double T in Enumerable.Range(0, 60).Select(i => SplinesTmin + i * (Tc - 2e-3 - SplinesTmin) / 59).Concat([Tc - 1e-3, Tc - 1e-4, Tc - 1e-5]))
        {
            SaturationSolver.SatResult sat = r.SolveAtT(Temperature.FromKelvin(T));
            var l = new R134a { Temperature = Temperature.FromKelvin(T), Density = sat.RhomolarL * r.MolarMass };
            var v = new R134a { Temperature = Temperature.FromKelvin(T), Density = sat.RhomolarV * r.MolarMass };
            worstP = Math.Max(worstP, Math.Abs(l.Pressure.Pascal / v.Pressure.Pascal - 1));
            worstG = Math.Max(worstG, Math.Abs((double)((l.Gibbsmolar - v.Gibbsmolar) / (r.GasConstant * Temperature.FromKelvin(T)))));
            Assert.IsTrue(sat.RhomolarL.MolesPerCubicMeter > 1.004 * sat.RhomolarV.MolesPerCubicMeter, $"a trivial root at {T} K");

            double tableL = R134aModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = R134aModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            worstTable = Math.Max(worstTable, Math.Max(Math.Abs(sat.RhomolarL.MolesPerCubicMeter / tableL - 1), Math.Abs(sat.RhomolarV.MolesPerCubicMeter / tableV - 1)));
        }
        Console.WriteLine($"371.568 K .. Tc - 10 microK: p_L/p_V - 1 {worstP:E2}, (g_L - g_V)/RT {worstG:E2}, densities vs the tables {worstTable:E2}");
        Assert.IsTrue(worstP < 1e-9, $"p {worstP:E2}");
        Assert.IsTrue(worstG < 1e-9, $"g {worstG:E2}");
        Assert.IsTrue(worstTable < 1e-8, $"tables {worstTable:E2}");
    }

    // CoolProp's tabulated critical point is not the EOS's: p_EOS(374.21 K, 5017.053 mol/m3) is 4.2e-5 below the tabulated
    // 4059280 Pa, and the dome is still 0.7% wide at 374.21 K - it closes at 374.2119666 K, 5017.4956 mol/m3, 4059276.37 Pa,
    // where the ancillary tables end
    [TestMethod]
    public void TabulatedCriticalPoint_IsNotTheEosCriticalPoint()
    {
        Assert.AreEqual(4059111.5388, StateAt(Tc, RhoCrit * MolarMass).Pressure.Pascal, 1e-3);

        // The EOS's own critical point: dp/drho and d2p/drho2 vanish there (relative to RT and RT/rhoc)
        double D(double rho) => (double)(StateAt(TcEos, rho * MolarMass).dp_drhomolar_constT / (r134aR * Temperature.FromKelvin(TcEos)));
        double h = 1e-4 * RhoCritEos;
        Assert.AreEqual(0, D(RhoCritEos), 1e-9);
        Assert.AreEqual(0, (D(RhoCritEos + h) - D(RhoCritEos - h)) / (2 * h) * RhoCritEos, 1e-6);
        Assert.AreEqual(PcEos, StateAt(TcEos, RhoCritEos * MolarMass).Pressure.Pascal, 1e-3);

        // The dome right below CoolProp's Tc
        var sat = new R134a().SolveAtT(Temperature.FromKelvin(Tc - 1e-6));
        Assert.IsTrue((double)(sat.RhomolarL / sat.RhomolarV) - 1 > 5e-3, $"rhoL {sat.RhomolarL.MolesPerCubicMeter}, rhoV {sat.RhomolarV.MolesPerCubicMeter}");
        Assert.AreEqual(4059111.3, sat.Psat.Pascal, 1);

        // The tables close at the EOS's own critical point, and are clamped there
        Assert.AreEqual(TcEos, R134aModel.SaturationTemperature(Pressure.FromPascal(1e7)).Kelvin, 1e-9);
        Assert.AreEqual(PcEos, R134aModel.SaturationPressure(Temperature.FromKelvin(400)).Pascal, 1e-3);
        Assert.AreEqual(RhoCritEos, R134aModel.BubbleDensity(Temperature.FromKelvin(TcEos)).MolesPerCubicMeter, 1e-6 * RhoCritEos);
        Assert.AreEqual(RhoCritEos, R134aModel.DewDensity(Temperature.FromKelvin(TcEos)).MolesPerCubicMeter, 1e-6 * RhoCritEos);
    }

    private static readonly MolarEntropy r134aR = MolarEntropy.FromJoulePerMoleKelvin(8.314471);

    [TestMethod]
    public void SolveAtT_ConvergesCloseToTc()
    {
        var r = new R134a();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 1e-7 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = r.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below Tc: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome, closing monotonically toward the EOS's rhoc (still 0.7% wide at CoolProp's Tc), on the tables
            Assert.IsTrue(rhoL > RhoCritEos && rhoV < RhoCritEos, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            double tableL = R134aModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = R134aModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            Assert.AreEqual(tableL, rhoL, 1e-7 * tableL, $"rhoL vs the table at Tc - {gap} K");
            Assert.AreEqual(tableV, rhoV, 1e-7 * tableV, $"rhoV vs the table at Tc - {gap} K");
            prevL = rhoL;
            prevV = rhoV;
            closest = gap;
        }
        Console.WriteLine($"closest to Tc: {closest:G2} K");
        Assert.AreEqual(1e-7, closest, 0.0, $"SolveAtT only converges down to {closest} K below Tc");
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator r134a), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackCoolProp()
    {
        double worstT = 0, worstP = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (371.5 - Ttriple) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = R134aModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(R134aModel.SaturationTemperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "R134a") - 1));
            worstL = Math.Max(worstL, Math.Abs(R134aModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "R134a") - 1));
            worstV = Math.Max(worstV, Math.Abs(R134aModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "R134a") - 1));
        }
        // and the round trip on to CoolProp's Tc
        foreach (double T in Enumerable.Range(0, 100).Select(i => 371.5 + i * (Tc - 1e-3 - 371.5) / 99))
            worstT = Math.Max(worstT, Math.Abs(R134aModel.SaturationTemperature(R134aModel.SaturationPressure(Temperature.FromKelvin(T))).Kelvin - T));
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, vs CoolProp below 371.5 K: p {worstP:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 2e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-9, $"p {worstP:E2}");
        Assert.IsTrue(worstL < 2e-10, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 2e-9, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, the EOS's Tc], NaN through
        Assert.AreEqual(R134aModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal, R134aModel.SaturationPressure(Temperature.FromKelvin(150)).Pascal);
        Assert.AreEqual(Ttriple, R134aModel.SaturationTemperature(Pressure.FromPascal(100)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(R134aModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -40 .. +70 C evaporator and condenser range included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(Enumerable.Range(0, 23).Select(i => 233.15 + 5.0 * i))
            .Concat(new[] { Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new R134a();
                var exact = new R134a();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                Pressure p = Pressure.Max(exact.Pressure, exact.LimitPressureMin);
                var fastP = new R134a();
                var exactP = new R134a();
                fastP.UpdatePX(p, q);
                exactP.UpdatePXExact(p, q);
                foreach (var (f, e) in new[] { (fast, exact), (fastP, exactP) })
                {
                    foreach (var (name, x, y) in new[] { ("p", e.Pressure.Pascal, f.Pressure.Pascal), ("T", e.Temperature.Kelvin, f.Temperature.Kelvin),
                        ("rho", e.Density.KilogramPerCubicMeter, f.Density.KilogramPerCubicMeter), ("h", e.Enthalpy.JoulePerKilogram, f.Enthalpy.JoulePerKilogram),
                        ("s", e.Entropy.JoulePerKilogramKelvin, f.Entropy.JoulePerKilogramKelvin) })
                    {
                        double err = Math.Abs(y / x - 1);
                        if (err > worst[band])
                        {
                            worst[band] = err;
                            worstAt[band] = $"{name} at T={T:R} K, q={q}: exact {x:R}, fast {y:R}";
                        }
                    }
                }
            }
        }
        Console.WriteLine($"fast vs exact: {worst[0]:E2} at {worstAt[0]}; within 10 mK of Tc {worst[1]:E2} at {worstAt[1]}");
        Assert.IsTrue(worst[0] < 2e-9, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-7, $"{worst[1]:E2} at {worstAt[1]}");
    }
}
