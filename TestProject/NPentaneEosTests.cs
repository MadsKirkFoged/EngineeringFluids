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

// The generated n-pentane model (Fluids/NPentane.cs: Thol et al. 2019 as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms, numerical derivatives, the isotherm path against the full
// evaluation, the saturation solver against CoolProp's QT flash, the generated ancillary tables, and the fast two-phase
// flashes against the exact ones. (The term classes and MeltingLine on the same coefficients: GenericEosTests.)
//
// n-Pentane's dome runs from 0.078 Pa at 143.47 K to 3.37 MPa at 469.7 K. CoolProp is never asked inside the dome at
// (T, rho), and never exactly at the critical point.
[TestClass]
public class NPentaneEosTests
{
    // CoolProp 8's critical point, located on the EOS (469.69999987 K, 3367518.984 Pa, 3209.992 mol/m3; the EOS's
    // reducing point is 469.7 K and 3210 mol/m3), as the model carries it
    private static readonly double Tc = NPentaneModel.Critical.Temperature.Kelvin;
    private const double Ttriple = 143.47;
    private static readonly double Ptriple = NPentaneModel.TripleLiquid.Pressure.Pascal;
    private static readonly double RhoCrit = NPentaneModel.Critical.MolarDensity.MolesPerCubicMeter; // mol/m3
    private const double MolarMass = 0.07214878;      // kg/mol
    private const string CoolPropName = "n-Pentane";

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static NPentane StateAt(double T, double rho)
        => new NPentane { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over the EOS's range - triple point to 650 K, dilute gas to 850 kg/m3 (p up to the EOS's 780 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            143.5, 150, 160, 180, 200, 225, 250, 275, 300, 325, 350, 375, 400, 425, 450, 460, 465, 469, 469.5, 469.9, 470.2,
            471, 473, 475, 485, 500, 550, 600, 650,
        ];
        double[] densities =
        [
            1e-4, 1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 180, 200, 215, 232, 245, 260, 290, 330, 370, 410, 460, 510,
            560, 610, 660, 710, 760, 800, 850,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = NPentaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = NPentaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 7.8e8))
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
        var checks = new (string Name, Func<NPentane, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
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
        using var cp = new CoolPropAbstractState(CoolPropName);
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            NPentane c = StateAt(T, rho);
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

        Assert.IsTrue(points > 300, $"only {points} grid points");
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
    // and Planck-Einstein terms (CoolProp 8's n-pentane has no enthalpy/entropy offset: the reference state is the
    // lead term's own, the saturated liquid at the normal boiling point), the residual part the power and Gaussian
    // terms. Relative to the value, with an absolute floor of 1e-6 (alphaR and its derivatives vanish in the dilute gas).
    // alphar_deltadelta is not compared below delta = 1e-5: there the d = 1 Gaussian terms (n = 4.57) are evaluated - by
    // CoolProp and by the term classes alike - as (d/delta - 2 eta (delta - epsilon))^2 - d/delta^2, whose 1/delta^2 parts
    // cancel, and both are left with rounding of ~2e-16/delta^2 times the term (1.9e-8 of alphar_deltadelta at delta =
    // 4e-7, 1.9e-10 at 4e-5).
    [TestMethod]
    public void HelmholtzTerms_MatchCoolProp()
    {
        using var cp = new CoolPropAbstractState(CoolPropName);
        // [0] the values and first derivatives, [1] the second derivatives
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            double tau = cp.Tau, delta = cp.Delta;
            NPentaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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
                if (name == "alphar_deltadelta" && delta < 1e-5)
                    continue;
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

        // The reference state: h = 0 and s = 0 for the saturated liquid at 1 atm (the normal boiling point), as closely
        // as the lead term's published constants put it there
        var c = new NPentane();
        c.UpdatePXExact(Pressure.FromPascal(101325), 0);
        Console.WriteLine($"saturated liquid at 1 atm: h = {c.Enthalpy.JoulePerKilogram:R} J/kg, s = {c.Entropy.JoulePerKilogramKelvin:R} J/kg/K");
        Assert.AreEqual(CoolPropFunctions.PropsSI("Hmass", "P", 101325, "Q", 0, CoolPropName), c.Enthalpy.JoulePerKilogram, 1e-3);
        Assert.AreEqual(CoolPropFunctions.PropsSI("Smass", "P", 101325, "Q", 0, CoolPropName), c.Entropy.JoulePerKilogramKelvin, 1e-6);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 330.0, 5e-2 };   // dilute gas (at delta = 1e-2 the 1e-8 steps resolve alphaR_deltadelta to 2e-6 only)
        yield return new object[] { 280.0, 0.01 };   // vapor
        yield return new object[] { 150.0, 3.3 };    // cold liquid near the triple point (tau 3.13)
        yield return new object[] { 330.0, 2.5 };    // liquid
        yield return new object[] { 464.0, 1.4 };    // near-critical liquid (Gaussian terms)
        yield return new object[] { 470.7, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 470.2, 0.9 };    // closer still
        yield return new object[] { 550.0, 1.5 };    // supercritical
        yield return new object[] { 650.0, 0.5 };    // hot
        yield return new object[] { 650.0, 2.8 };    // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        NPentaneModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        NPentaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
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
        var rng = new Random(601);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.722 (650 K) .. 3.274 (143.5 K), log-uniform delta 1e-6 .. 3.4; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.722 + (3.274 - 0.722) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.4) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            NPentaneModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            NPentaneModel isotherm = NPentaneModel.AtTau(tau, lnTau);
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
        // The two sum the same terms in different orders; at tau 3 the power terms (tau^13) leave rounding of ~1e-12
        Console.WriteLine($"max rel dev isotherm vs full: {worst:E2} at {worstAt}");
        Assert.IsTrue(worst < 1e-10, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp's QT flash, from the triple point to near Tc
    // ------------------------------------------------------------------
    // Three bands: below 200 K CoolProp 8's saturation pressure - its superancillary's - is up to 7.5e-8 Pa off the
    // pressure the EOS gives its own saturated densities (9.6e-7 relative at the triple point; see NPentaneParityTests'
    // KnownCoolPropDefect_NPentane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities - the pressure is compared
    // beyond 4e-6 Pa), while its densities are on the dome; within 5 K of Tc the dome flattens; and the comparison ends
    // 1 mK below Tc.
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var pentane = new NPentane();
        // worst deviation of p (relative, beyond 4e-6 Pa), rhoL, rhoV (relative): [0] below 200 K, [1] 200 - 420 K, [2]
        // 420 K to 1 mK below Tc
        var worst = new double[3, 3];
        var worstAt = new string[3, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 300).Select(i => Ttriple + i * (464.0 - Ttriple) / 299)
            .Concat(Enumerable.Range(1, 40).Select(i => 464.0 + i * (Tc - 1e-3 - 464.0) / 40))
            .Concat(new[] { Tc - 0.1, Tc - 0.01, Tc - 3e-3, Tc - 1e-3 });
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = pentane.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName);
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName);
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);

            int region = T < 220 ? 0 : T < 464 ? 1 : 2;
            double[] err = [Math.Max(0, Math.Abs(sat.Psat.Pascal - p) - 4e-6) / p, Math.Abs(sat.RhomolarL.MolesPerCubicMeter / rhoL - 1), Math.Abs(sat.RhomolarV.MolesPerCubicMeter / rhoV - 1)];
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
        string[] bands = ["triple point .. 220 K", "220 .. 464 K", "464 K .. Tc - 1 mK"];
        for (int region = 0; region < 3; region++)
        {
            Console.WriteLine($"SolveAtT vs CoolProp QT, {bands[region]}: "
                + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})")));
        }

        Assert.AreEqual(0, failed, $"{failed} temperatures did not converge");
        double[,] tolerance = { { 2e-9, 2e-9, 2e-9 }, { 2e-9, 2e-9, 3e-9 }, { 2e-9, 3e-6, 3e-6 } };
        for (int region = 0; region < 3; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{names[k]} {worst[region, k]:E2} at {worstAt[region, k]}");
        }
    }

    [TestMethod]
    public void SolveAtT_ConvergesCloseToTc()
    {
        var pentane = new NPentane();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        // Down to 3 microK: 1 microK below Tc SolveAtT is at its noise floor - between temperatures 1e-10 K apart its densities
        // scatter by 5e-5 rms (1.8e-4 at worst; every fluid alike) - while the tables follow the dome's square-root law there
        // and agree with CoolProp 8's superancillary to 5e-6 at 1 microK and 5e-7 at 0.3 microK. (Which side of the table
        // SolveAtT lands on 1 microK below Tc moved with the 8e-12 K CoolProp 8 added to the tabulated Tc.)
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = pentane.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below Tc: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome, closing monotonically toward rhoc, and on the ancillary tables (fitted to the dome as traced by
            // continuation; 5%-perturbed restarts re-converge to 2e-8 at 2^-22 = 0.1 mK below Tc and to 1.3e-6 at 2^-26 =
            // 6 microK, where the dome itself is no better defined in double precision)
            Assert.IsTrue(rhoL > RhoCrit && rhoV < RhoCrit, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            double tableL = NPentaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = NPentaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tol = gap >= 1e-4 ? 1e-7 : gap >= 1e-5 ? 5e-6 : 3e-5;
            Assert.AreEqual(tableL, rhoL, tol * tableL, $"rhoL vs the table at Tc - {gap} K");
            Assert.AreEqual(tableV, rhoV, tol * tableV, $"rhoV vs the table at Tc - {gap} K");
            prevL = rhoL;
            prevV = rhoV;
            closest = gap;
        }
        Console.WriteLine($"closest to Tc: {closest:G2} K");
        Assert.IsTrue(closest <= 1e-5, $"SolveAtT only converges down to {closest} K below Tc");
    }

    // The saturation pressure near the triple point from the vapour side, where the liquid's compressibility (6e-9) makes
    // its ln(phi) and pressure rounding-limited: SolveAtT and SolveAtP agree with the dome traced by continuation (the
    // pressure table) to 1e-10, and with the EOS pressure of CoolProp's saturated vapour density to 1e-10 (CoolProp 8's
    // superancillary vapour density is 6e-11 off the dome at the triple point; NPentane's equal-Gibbs solve is good to
    // ~1e-10 there too)
    [TestMethod]
    public void SaturationNearTheTriplePoint_IsTheVapoursPressure()
    {
        var pentane = new NPentane();
        foreach (double T in new[] { Ttriple, 143.5, 144, 145, 146.21684, 147.08753, 149, 150.28006, 155, 160 })
        {
            SaturationSolver.SatResult sat = pentane.SolveAtT(Temperature.FromKelvin(T));
            double table = NPentaneModel.SaturationPressure(Temperature.FromKelvin(T)).Pascal;
            Assert.AreEqual(table, sat.Psat.Pascal, 2e-10 * table, $"psat at {T} K");

            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);
            double pVapour = StateAt(T, rhoV * MolarMass).Pressure.Pascal;
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-10 * pVapour, $"psat vs CoolProp's vapour at {T} K");

            // and back: SolveAtP of that pressure is T, to its pressure tolerance (2e-9 relative: 1e-10 relative in T)
            if (sat.Psat.Pascal >= Ptriple)
                Assert.AreEqual(T, pentane.SolveAtP(sat.Psat).T.Kelvin, 1e-10 * T, $"SolveAtP at {T} K");
        }

        // The EOS's own saturation pressure at Ttriple (0.07802795 Pa) lies 1.6e-6 BELOW CoolProp's tabulated triple-point
        // pressure (0.07802807 Pa), the lowest pressure the model accepts: SolveAtP of that is 8.5 microK above Ttriple,
        // and below it there is no saturation state
        double tAtPtriple = pentane.SolveAtP(Pressure.FromPascal(Ptriple)).T.Kelvin;
        Assert.IsTrue(tAtPtriple > Ttriple + 5e-6 && tAtPtriple < Ttriple + 1.2e-5, $"SolveAtP(p_triple) = {tAtPtriple:R} K");
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => pentane.SolveAtP(Pressure.FromPascal(0.07802794)));
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator npentane), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackTheDome()
    {
        var pentane = new NPentane();
        double worstT = 0, worstP = 0, worstPCoolProp = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = NPentaneModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(NPentaneModel.SaturationTemperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / pentane.SolveAtT(t).Psat.Pascal - 1));
            if (T >= 220)
                worstPCoolProp = Math.Max(worstPCoolProp, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName) - 1));
            worstL = Math.Max(worstL, Math.Abs(NPentaneModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName) - 1));
            worstV = Math.Max(worstV, Math.Abs(NPentaneModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName) - 1));
        }
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, p vs SolveAtT {worstP:E2}, p vs CoolProp (from 220 K) {worstPCoolProp:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 1e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-10, $"p {worstP:E2}");
        Assert.IsTrue(worstPCoolProp < 2e-9, $"p vs CoolProp {worstPCoolProp:E2}");
        // (the tables follow the dome to 2e-10 there; CoolProp's QT densities 10 mK below Tc are 1e-9 off it)
        Assert.IsTrue(worstL < 3e-9, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 3e-9, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, Tc], NaN through; at Tc the tables close at the EOS critical point, CoolProp 8's (p_EOS(Tc,
        // rhoc) = 3367518.984 Pa, 3.3e-9 below the 3367518.995 Pa of the fluid file's STATES.critical). Below Ttriple the
        // clamped theta is ThetaMax = 1 - Ttriple/Tc, at Ttriple FMA(-T, 1/Tc, 1), which for n-pentane differ in the last bit
        // (1e-14 of p, through dln(p)/dtheta = 89)
        double pTriple = NPentaneModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal;
        Assert.AreEqual(pTriple, NPentaneModel.SaturationPressure(Temperature.FromKelvin(120)).Pascal, 2e-14 * pTriple);
        Assert.AreEqual(NPentaneModel.Critical.Pressure.Pascal, NPentaneModel.SaturationPressure(Temperature.FromKelvin(500)).Pascal, 1e-6);
        Assert.AreEqual(Tc, NPentaneModel.SaturationTemperature(Pressure.FromPascal(5e6)).Kelvin);
        Assert.AreEqual(Ttriple, NPentaneModel.SaturationTemperature(Pressure.FromPascal(0.01)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(NPentaneModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        Assert.AreEqual(RhoCrit, NPentaneModel.DewDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
        Assert.AreEqual(RhoCrit, NPentaneModel.BubbleDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -30 .. +120 C range of a heat pump or ORC included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(new[] { 243.15, 273.15, 313.15, 393.15, Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new NPentane();
                var exact = new NPentane();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                // (no PX pair in the first 8.5 microK above Ttriple, whose saturation pressure lies below p_triple)
                var pairs = new List<(NPentane, NPentane)> { (fast, exact) };
                if (exact.Pressure.Pascal >= Ptriple)
                {
                    var fastP = new NPentane();
                    var exactP = new NPentane();
                    fastP.UpdatePX(exact.Pressure, q);
                    exactP.UpdatePXExact(exact.Pressure, q);
                    pairs.Add((fastP, exactP));
                }
                foreach (var (f, e) in pairs)
                {
                    // h and s relative to their scale across the dome (the liquid's h passes through 0 near 180 K)
                    foreach (var (name, x, y, floor) in new[] { ("p", e.Pressure.Pascal, f.Pressure.Pascal, 0.0), ("T", e.Temperature.Kelvin, f.Temperature.Kelvin, 0.0),
                        ("rho", e.Density.KilogramPerCubicMeter, f.Density.KilogramPerCubicMeter, 0.0), ("h", e.Enthalpy.JoulePerKilogram, f.Enthalpy.JoulePerKilogram, 1e5),
                        ("s", e.Entropy.JoulePerKilogramKelvin, f.Entropy.JoulePerKilogramKelvin, 1e3) })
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
        Assert.IsTrue(worst[0] < 2e-9, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-7, $"{worst[1]:E2} at {worstAt[1]}");
    }
}
