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

// The generated propane model (Fluids/NPropane.cs: Lemmon-JCED-2009 as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms, numerical derivatives, the isotherm path against the full
// evaluation, the saturation solver against CoolProp, the generated ancillary tables, and the fast two-phase flashes
// against the exact ones. (The term classes on other fluids' coefficients: GenericEosTests.)
//
// Propane's dome spans nine decades of pressure, from 0.17 mPa at its triple point (85.5 K), where the saturated
// liquid's compressibility is 1.5e-11. The saturation pressure CoolProp 8's QT flash reports is off the dome there (see
// NPropaneParityTests), so below 160 K the solver is checked against CoolProp's densities and the pressure its EOS gives
// its saturated vapour instead.
//
// CoolProp is never asked inside the dome at (T, rho), and never exactly at the critical point.
[TestClass]
public class NPropaneEosTests
{
    // The critical point CoolProp 6.4 tabulated (STATES.critical, also the EOS's reducing state), 9 microK below the EOS's own
    private const double Tc = 369.89;
    private const double Ttriple = 85.525;
    private const double RhoCrit = 5000.000000000001; // mol/m3
    private const double MolarMass = 0.04409562;     // kg/mol
    private const double PcEos = 4251164.634112137;  // Pa, the EOS's own pressure at (Tc, rhoc)
    // The EOS's own critical point, 9 microK above the tabulated one - CoolProp 8 locates it on the EOS and states it as Tc,
    // and the model carries it - where the ancillary tables close, and the EOS's pressure there
    private static readonly double TcEos = NPropaneModel.Critical.Temperature.Kelvin;
    private static readonly double RhoCritEos = NPropaneModel.Critical.MolarDensity.MolesPerCubicMeter;
    private static readonly double PcAtTcEos = NPropaneModel.Critical.Pressure.Pascal;
    private const string Fluid = "n-Propane";

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static NPropane StateAt(double T, double rho)
        => new NPropane { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over Lemmon's range - triple point to 650 K, dilute gas to 790 kg/m3 (p up to 1 GPa) - with the
    // near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            86, 90, 100, 120, 150, 180, 200, 230, 260, 290, 320, 340, 355, 365, 368, 369.5, 369.85, 369.95, 370.5, 372, 375,
            380, 400, 430, 470, 520, 580, 649,
        ];
        double[] densities =
        [
            1e-4, 1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 180, 200, 220.48, 240, 260, 300, 350, 400, 450, 500, 550, 600,
            650, 700, 730, 760, 790,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = NPropaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = NPropaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                // Only states inside the EOS's range (p <= 1 GPa) with a positive pressure
                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 1e9))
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
        var checks = new (string Name, Func<NPropane, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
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
        using var cp = new CoolPropAbstractState(Fluid);
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            NPropane c = StateAt(T, rho);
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

        Assert.IsTrue(points > 500, $"only {points} grid points");
        foreach (var c in checks)
        {
            // State functions to ~1e-12; the derived properties (and the conductivity's critical enhancement) to 1e-10, and
            // within 1 K of Tc to 1e-8
            double tol = c.Name is "cp" or "w" or "cv" or "k" ? 1e-10 : 1e-11;
            Assert.IsTrue(worst[0][c.Name].Err < tol, $"{c.Name}: {worst[0][c.Name].Err:E2} at {worst[0][c.Name].At}");
            Assert.IsTrue(worst[1][c.Name].Err < 1e-8, $"{c.Name} near Tc: {worst[1][c.Name].Err:E2} at {worst[1][c.Name].At}");
        }
    }

    // alpha0, alphaR and every derivative the properties use, term sum against term sum: the ideal part checks the lead
    // (which carries CoolProp's IIR reference state for propane) and the Planck-Einstein sign convention, the residual part
    // the power and Gaussian terms. Relative to the value, with an absolute floor of 1e-6 (alphaR and its derivatives
    // vanish in the dilute gas).
    [TestMethod]
    public void HelmholtzTerms_MatchCoolProp()
    {
        using var cp = new CoolPropAbstractState(Fluid);
        // [0] the values and first derivatives, [1] the second derivatives: up to 1e-9 of these are rounding where they are
        // a remainder of much larger terms (alphaR_deltadelta of the dilute gas)
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            double tau = cp.Tau, delta = cp.Delta;
            NPropaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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
        Assert.IsTrue(worst[0] < 1e-11, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-9, $"{worst[1]:E2} at {worstAt[1]}");

        // The reference state itself: h = 200 kJ/kg and s = 1 kJ/kg/K for the saturated liquid at 0 C (IIR), as CoolProp has
        // it (6e-3 J/kg and 3e-5 J/kg/K short of it - the lead's coefficients are rounded)
        var c = new NPropane();
        c.UpdateXTExact(0, Temperature.FromKelvin(273.15));
        Assert.AreEqual(200e3, c.Enthalpy.JoulePerKilogram, 1e-2);
        Assert.AreEqual(1e3, c.Entropy.JoulePerKilogramKelvin, 1e-4);
        // (to SolveAtT's convergence: its Gibbs residual of up to 1e-10 leaves ln(rhoL) free by 1e-10 / (rho dp/drho / rho R T)
        // = 1e-11 here, which moves h by 1.5e-6 J/kg and s by 1.4e-8 J/kg/K (measured dh/dln rho = 1.4e5 J/kg, ds/dln rho =
        // -1.3e3 J/kg/K). Two converged solves from different starts - the ancillary tables before and after they were
        // regenerated at the EOS's critical point - gave h 5e-9 J/kg and s 4.6e-10 J/kg/K apart; 1e-9 and 1e-11 had held by
        // luck.)
        Assert.AreEqual(CoolPropFunctions.PropsSI("Hmass", "T", 273.15, "Q", 0, Fluid), c.Enthalpy.JoulePerKilogram, 1.5e-6);
        Assert.AreEqual(CoolPropFunctions.PropsSI("Smass", "T", 273.15, "Q", 0, Fluid), c.Entropy.JoulePerKilogramKelvin, 1.5e-8);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 300.0, 1e-3 };   // dilute gas
        yield return new object[] { 250.0, 0.02 };   // vapor
        yield return new object[] { 86.0, 3.3 };     // liquid at the triple point
        yield return new object[] { 230.0, 2.6 };    // liquid at -43 C
        yield return new object[] { 365.0, 1.6 };    // near-critical liquid (the Gaussian terms)
        yield return new object[] { 371.0, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 370.0, 0.9 };    // closer still
        yield return new object[] { 400.0, 1.5 };    // supercritical
        yield return new object[] { 649.0, 0.5 };    // hot
        yield return new object[] { 649.0, 3.2 };    // hot and dense (~1 GPa)
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        NPropaneModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        NPropaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
        return i;
    }

    [DataTestMethod]
    [DynamicData(nameof(DerivativePoints), DynamicDataSourceType.Method)]
    public void Derivatives_MatchFiniteDifferences(double T, double delta)
    {
        double tau = Tc / T;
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
        var rng = new Random(290);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.569 (650 K) .. 4.33 (85.5 K), log-uniform delta 1e-9 .. 3.6; every 10th near the critical point
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.569 + (4.33 - 0.569) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-9) + (Math.Log(3.6) - Math.Log(1e-9)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            NPropaneModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            NPropaneModel isotherm = NPropaneModel.AtTau(tau, lnTau);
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
        Console.WriteLine($"max rel dev isotherm vs full: {worst:E2} at {worstAt}");
        Assert.IsTrue(worst < 1e-12, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp, from the triple point to near Tc
    // ------------------------------------------------------------------
    // From 160 K against CoolProp's QT flash (p, rhoL, rhoV), with a looser band from 360 K on; below 160 K, where the
    // saturation pressure CoolProp 8 reports (its superancillary's) is off the dome - 5.7e-4 at the triple point, see
    // NPropaneParityTests - against its saturated densities, which are on it, and the pressure CoolProp's EOS gives its own
    // saturated vapour. (CoolProp 6.4's QT pressure carried its liquid's rounding there, and its PQ flash was the reference.)
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var propane = new NPropane();
        using var coolProp = new CoolPropAbstractState(Fluid);
        // worst relative deviation of p, rhoL, rhoV: [0] triple point .. 90 K, [1] 90 .. 160 K, [2] 160 .. 360 K,
        // [3] 360 K .. Tc - 1 mK
        string[] regions = ["triple point .. 90 K (p of CoolProp's EOS at its rhoV)", "90 .. 160 K (p of CoolProp's EOS at its rhoV)", "160 .. 360 K", "360 K .. Tc - 1 mK"];
        var worst = new double[4, 3];
        var worstAt = new string[4, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 100).Select(i => Ttriple + i * (160.0 - Ttriple) / 100)
            .Concat(Enumerable.Range(0, 200).Select(i => 160.0 + i * (360.0 - 160.0) / 200))
            .Concat(Enumerable.Range(0, 40).Select(i => 360.0 + i * (Tc - 1e-3 - 360.0) / 39))
            .Concat(new[] { Tc - 0.1, Tc - 0.01, Tc - 3e-3 });
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = propane.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            int region = T < 90 ? 0 : T < 160 ? 1 : T < 360 ? 2 : 3;
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, Fluid);
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, Fluid);
            double p;
            if (region <= 1)
            {
                coolProp.UpdateDmolarT(rhoV, T);
                p = coolProp.P;
            }
            else
                p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, Fluid);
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
        string summary = string.Join("\n", Enumerable.Range(0, 4).Select(region => $"SolveAtT vs CoolProp, {regions[region]}: "
            + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})"))));
        Console.WriteLine(summary);

        Assert.AreEqual(0, failed, $"{failed} temperatures did not converge");
        // SolveAtT converges ln(fL/fV) to 1e-10 - it takes the tables' densities when they are that close already - which
        // leaves its densities up to ~1e-10 off
        double[,] tolerance = { { 2e-10, 2e-10, 2e-10 }, { 2e-10, 2e-10, 2e-10 }, { 2e-9, 2e-10, 2e-10 }, { 2e-9, 3e-6, 3e-6 } };
        for (int region = 0; region < 4; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{regions[region]}: {names[k]} {worst[region, k]:E2} at {worstAt[region, k]}\n{summary}");
        }
    }

    // Down to 1 microK below Tc the dome closes monotonically and stays on the tables (fitted to the dome the generator
    // traced to 2^-34 below Tc). Lemmon's EOS - with no non-analytic terms - has its own critical point 9 microK above the
    // tabulated one (and 1.2e-7 above rhoc), so at the tabulated Tc its dome is still 2.3e-3 wide: SolveAtT follows it
    // there, and so do the tables, which close at the EOS's critical point.
    [TestMethod]
    public void SolveAtT_ConvergesCloseToTc()
    {
        var propane = new NPropane();
        double prevL = 0, prevV = double.MaxValue;
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat = propane.SolveAtT(Temperature.FromKelvin(T));
            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            Assert.IsTrue(rhoL > RhoCrit && rhoV < RhoCrit, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            double tableL = NPropaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = NPropaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tol = gap >= 1e-3 ? 1e-7 : 3e-6;
            Assert.AreEqual(tableL, rhoL, tol * tableL, $"rhoL vs the table at Tc - {gap} K");
            Assert.AreEqual(tableV, rhoV, tol * tableV, $"rhoV vs the table at Tc - {gap} K");
            prevL = rhoL;
            prevV = rhoV;
        }

        // 10 nK below the tabulated Tc the EOS's dome is still 2.3e-3 wide
        SaturationSolver.SatResult open = propane.SolveAtT(Temperature.FromKelvin(Tc - 1e-8));
        double width = open.RhomolarL.MolesPerCubicMeter / open.RhomolarV.MolesPerCubicMeter - 1;
        Assert.IsTrue(width > 2e-3, $"rhoL/rhoV - 1 = {width}");
        Assert.AreEqual(PcEos, open.Psat.Pascal, 1e-8 * PcEos);
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator npropane), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackTheDome()
    {
        var propane = new NPropane();
        // T(p(T)) - T in K; against SolveAtT p, rhoL, rhoV; against CoolProp's QT densities rhoL, rhoV - [0] from the triple
        // point to 0.5 K below Tc, [1] from there to 10 mK below Tc
        string[] names = ["T(p(T)) K", "p", "rhoL", "rhoV", "rhoL CoolProp", "rhoV CoolProp"];
        var worst = new double[2, names.Length];
        var worstAt = new double[2, names.Length];
        IEnumerable<double> temperatures = Enumerable.Range(0, 400).Select(i => Ttriple + i * (Tc - 0.5 - Ttriple) / 399)
            .Concat(Enumerable.Range(1, 50).Select(i => Tc - 0.5 + i * (0.5 - 0.01) / 50));
        foreach (double T in temperatures)
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = NPropaneModel.SaturationPressure(t);
            SaturationSolver.SatResult sat = propane.SolveAtT(t);
            double rhoL = NPropaneModel.BubbleDensity(t).MolesPerCubicMeter, rhoV = NPropaneModel.DewDensity(t).MolesPerCubicMeter;
            double[] err =
            [
                Math.Abs(NPropaneModel.SaturationTemperature(p).Kelvin - T),
                Math.Abs(p.Pascal / sat.Psat.Pascal - 1),
                Math.Abs(rhoL / sat.RhomolarL.MolesPerCubicMeter - 1),
                Math.Abs(rhoV / sat.RhomolarV.MolesPerCubicMeter - 1),
                Math.Abs(rhoL / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, Fluid) - 1),
                Math.Abs(rhoV / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, Fluid) - 1),
            ];
            int band = T < Tc - 0.5 ? 0 : 1;
            for (int k = 0; k < names.Length; k++)
            {
                if (err[k] > worst[band, k])
                {
                    worst[band, k] = err[k];
                    worstAt[band, k] = T;
                }
            }
        }
        string summary = string.Join("\n", Enumerable.Range(0, 2).Select(band => $"ancillary tables, {(band == 0 ? "triple point .. Tc - 0.5 K" : "Tc - 0.5 K .. Tc - 10 mK")}: "
            + string.Join(", ", Enumerable.Range(0, names.Length).Select(k => $"{names[k]} {worst[band, k]:E2} ({worstAt[band, k]:R} K)"))));
        Console.WriteLine(summary);

        // The generator's targets (1e-8 K, 1e-10) with the noise of the dome near Tc, and CoolProp's own solve
        double[,] tolerance = { { 2e-8, 3e-10, 3e-10, 3e-10, 3e-10, 3e-10 }, { 2e-8, 3e-10, 1e-8, 1e-8, 1e-7, 1e-7 } };
        for (int band = 0; band < 2; band++)
        {
            for (int k = 0; k < names.Length; k++)
                Assert.IsTrue(worst[band, k] < tolerance[band, k], $"{names[k]}: {worst[band, k]:E2} at {worstAt[band, k]:R} K\n{summary}");
        }

        // Clamped outside [Ttriple, TcEos], NaN through; the tables close at the EOS's critical point (TcEos, RhoCritEos), at
        // the tabulated Tc the dome is still open (as SolveAtT has it)
        Assert.AreEqual(NPropaneModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal, NPropaneModel.SaturationPressure(Temperature.FromKelvin(80)).Pascal);
        Assert.AreEqual(PcAtTcEos, NPropaneModel.SaturationPressure(Temperature.FromKelvin(400)).Pascal, 1e-3);
        Assert.AreEqual(TcEos, NPropaneModel.SaturationTemperature(Pressure.FromPascal(1e7)).Kelvin);
        Assert.AreEqual(Ttriple, NPropaneModel.SaturationTemperature(Pressure.FromPascal(1e-5)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(NPropaneModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        // (to 1e-7: the tables close 4e-8 from the critical density CoolProp 8 locates on the EOS - a flat inflection, whose
        // density double precision fixes only to ~1e-7)
        Assert.AreEqual(RhoCritEos, NPropaneModel.DewDensity(Temperature.FromKelvin(TcEos)).MolesPerCubicMeter, 1e-7 * RhoCritEos);
        Assert.AreEqual(RhoCritEos, NPropaneModel.BubbleDensity(Temperature.FromKelvin(TcEos)).MolesPerCubicMeter, 1e-7 * RhoCritEos);
        SaturationSolver.SatResult atTc = propane.SolveAtT(Temperature.FromKelvin(Tc - 1e-8));
        Assert.AreEqual(atTc.RhomolarL.MolesPerCubicMeter, NPropaneModel.BubbleDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
        Assert.AreEqual(atTc.RhomolarV.MolesPerCubicMeter, NPropaneModel.DewDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -50 .. +60 C evaporator and condenser range included. Relative, h against at least 10 kJ/kg and
    // s against 100 J/kg/K (both cross zero: the IIR reference puts the saturated liquid at 200 kJ/kg at 0 C). At the
    // cold end the fast PX flash's 1e-8 K in T(p) is 4e-9 of the vapor density (d ln rhoV / dT = 0.4/K at 86 K).
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(Enumerable.Range(0, 23).Select(i => 223.15 + 5.0 * i))
            .Concat(new[] { Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new NPropane();
                var exact = new NPropane();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                Pressure p = exact.Pressure;
                var fastP = new NPropane();
                var exactP = new NPropane();
                fastP.UpdatePX(p, q);
                exactP.UpdatePXExact(p, q);
                foreach (var (f, e) in new[] { (fast, exact), (fastP, exactP) })
                {
                    foreach (var (name, x, y, floor) in new[] { ("p", e.Pressure.Pascal, f.Pressure.Pascal, 0.0), ("T", e.Temperature.Kelvin, f.Temperature.Kelvin, 0.0),
                        ("rho", e.Density.KilogramPerCubicMeter, f.Density.KilogramPerCubicMeter, 0.0), ("h", e.Enthalpy.JoulePerKilogram, f.Enthalpy.JoulePerKilogram, 1e4),
                        ("s", e.Entropy.JoulePerKilogramKelvin, f.Entropy.JoulePerKilogramKelvin, 100.0) })
                    {
                        double err = Math.Abs(y - x) / Math.Max(Math.Abs(x), floor);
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
        Assert.IsTrue(worst[0] < 1e-8, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-7, $"{worst[1]:E2} at {worstAt[1]}");
    }
}
