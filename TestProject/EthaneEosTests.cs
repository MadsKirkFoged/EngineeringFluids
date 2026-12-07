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

// The generated ethane model (Fluids/Ethane.cs: Buecker-Wagner 2006 as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms, numerical derivatives, the isotherm path against the full
// evaluation, the saturation solver against CoolProp's QT flash, the generated ancillary tables, and the fast two-phase
// flashes against the exact ones. (The term classes and MeltingLine on the same coefficients: GenericEosTests.)
//
// Ethane's dome runs from 1.14 Pa at 90.368 K to 4.87 MPa at 305.322 K. CoolProp is never asked inside the dome at
// (T, rho), and never exactly at the critical point.
[TestClass]
public class EthaneEosTests
{
    // CoolProp 8's critical point, located on the EOS (305.3220000000155 K, 4872199.978 Pa; the fluid file tabulates
    // 305.322 K and 4872200 Pa), as the model carries it
    private static readonly double Tc = EthaneModel.Critical.Temperature.Kelvin;
    private const double Ttriple = 90.368;
    private static readonly double RhoCrit = EthaneModel.Critical.MolarDensity.MolesPerCubicMeter; // mol/m3
    private const double MolarMass = 0.03006904;      // kg/mol
    private const string CoolPropName = "Ethane";

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static Ethane StateAt(double T, double rho)
        => new Ethane { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over the EOS's range - triple point to 675 K, dilute gas to 720 kg/m3 (p up to the EOS's 900 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            90.4, 95, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 295, 300, 304, 305, 305.4, 305.7, 306, 308, 310,
            320, 350, 400, 500, 600, 675,
        ];
        double[] densities =
        [
            1e-4, 1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 180, 195, 206, 215, 230, 260, 300, 340, 380, 420, 460, 500,
            540, 580, 620, 650, 680, 720,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = EthaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = EthaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 9e8))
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
        var checks = new (string Name, Func<Ethane, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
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
            Ethane c = StateAt(T, rho);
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

    // alpha0, alphaR and every derivative the properties use, term sum against term sum: the ideal part checks the
    // enthalpy/entropy offset (CoolProp's NBP reference state) and the Planck-Einstein terms, the residual part the
    // power and Gaussian terms. Relative to the value, with an absolute floor of 1e-6 (alphaR and its derivatives vanish
    // in the dilute gas).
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
            EthaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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

        // The reference state itself: h = 0 and s = 0 for the saturated liquid at 1 atm (the normal boiling point)
        var c = new Ethane();
        c.UpdatePXExact(Pressure.FromPascal(101325), 0);
        Assert.AreEqual(0, c.Enthalpy.JoulePerKilogram, 1e-2);
        Assert.AreEqual(0, c.Entropy.JoulePerKilogramKelvin, 1e-5);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 220.0, 1e-2 };   // dilute gas (at delta = 1e-3 the 1e-9 steps resolve alphaR_deltadelta to 1e-6 only)
        yield return new object[] { 180.0, 0.01 };   // vapor
        yield return new object[] { 95.0, 3.15 };    // cold liquid near the triple point (tau 3.21)
        yield return new object[] { 220.0, 2.5 };    // liquid
        yield return new object[] { 300.0, 1.4 };    // near-critical liquid (Gaussian terms)
        yield return new object[] { 306.0, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 305.6, 0.9 };    // closer still
        yield return new object[] { 400.0, 1.5 };    // supercritical
        yield return new object[] { 675.0, 0.5 };    // hot
        yield return new object[] { 675.0, 2.8 };    // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        EthaneModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        EthaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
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
        var rng = new Random(170);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.452 (675 K) .. 3.379 (90.4 K), log-uniform delta 1e-6 .. 3.3; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.452 + (3.379 - 0.452) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.3) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            EthaneModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            EthaneModel isotherm = EthaneModel.AtTau(tau, lnTau);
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
    // Three bands: below 130 K CoolProp 8's saturation pressure - its superancillary's - is up to 8e-8 Pa off the pressure
    // the EOS gives its own saturated densities (7.3e-8 relative at the triple point; the pressure is compared beyond
    // 4e-6 Pa), while its densities are on the dome; within 5 K of Tc the dome flattens; and the comparison ends 1 mK
    // below Tc.
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var ethane = new Ethane();
        // worst deviation of p (relative, beyond 4e-6 Pa), rhoL, rhoV (relative): [0] below 130 K, [1] 130 - 300 K,
        // [2] 300 K to 1 mK below Tc
        var worst = new double[3, 3];
        var worstAt = new string[3, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 300).Select(i => Ttriple + i * (300.0 - Ttriple) / 299)
            .Concat(Enumerable.Range(1, 40).Select(i => 300.0 + i * (Tc - 1e-3 - 300.0) / 40))
            .Concat(new[] { Tc - 0.1, Tc - 0.01, Tc - 3e-3, Tc - 1e-3 });
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = ethane.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName);
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName);
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);

            int region = T < 130 ? 0 : T < 300 ? 1 : 2;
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
        string[] bands = ["triple point .. 130 K", "130 .. 300 K", "300 K .. Tc - 1 mK"];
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
        var ethane = new Ethane();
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
                sat = ethane.SolveAtT(Temperature.FromKelvin(T));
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
            double tableL = EthaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = EthaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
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

    // The saturation pressure near the triple point from the vapour side, where the liquid's compressibility (7e-8) makes
    // its ln(phi) and pressure rounding-limited: SolveAtT and SolveAtP agree with the dome traced by continuation (the
    // pressure table) to 1e-10, and with the EOS pressure of CoolProp's saturated vapour density
    [TestMethod]
    public void SaturationNearTheTriplePoint_IsTheVapoursPressure()
    {
        var ethane = new Ethane();
        foreach (double T in new[] { Ttriple, 90.4, 91, 92, 93.21684, 94.08753, 96, 97.28006, 100, 105 })
        {
            SaturationSolver.SatResult sat = ethane.SolveAtT(Temperature.FromKelvin(T));
            double table = EthaneModel.SaturationPressure(Temperature.FromKelvin(T)).Pascal;
            Assert.AreEqual(table, sat.Psat.Pascal, 2e-10 * table, $"psat at {T} K");

            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);
            double pVapour = StateAt(T, rhoV * MolarMass).Pressure.Pascal;
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-11 * pVapour, $"psat vs CoolProp's vapour at {T} K");

            // and back: SolveAtP of that pressure is T, to its pressure tolerance (2e-9 relative: 1e-10 relative in T, with
            // dln(psat)/dT = 0.23/K at 96 K)
            if (T > Ttriple)
                Assert.AreEqual(T, ethane.SolveAtP(sat.Psat).T.Kelvin, 1e-10 * T, $"SolveAtP at {T} K");
        }

        // Between CoolProp's tabulated triple-point pressure and the EOS's own (4.2e-7 above it) SolveAtP gives the triple
        // point - to 2.4e-12 K: the saturation-temperature table starts there, and SolveAtP's comparison with Ttriple
        // (EngineeringUnits' equality, which has a tolerance) takes that start as the triple point
        Assert.AreEqual(Ttriple, ethane.SolveAtP(Pressure.FromPascal(1.142107639085233)).T.Kelvin, 1e-11);
        Assert.AreEqual(Ttriple, ethane.SolveAtP(Pressure.FromPascal(1.1421079)).T.Kelvin, 1e-11);
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator ethane), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackTheDome()
    {
        var ethane = new Ethane();
        double worstT = 0, worstP = 0, worstPCoolProp = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = EthaneModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(EthaneModel.SaturationTemperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / ethane.SolveAtT(t).Psat.Pascal - 1));
            if (T >= 130)
                worstPCoolProp = Math.Max(worstPCoolProp, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName) - 1));
            worstL = Math.Max(worstL, Math.Abs(EthaneModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName) - 1));
            worstV = Math.Max(worstV, Math.Abs(EthaneModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName) - 1));
        }
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, p vs SolveAtT {worstP:E2}, p vs CoolProp (from 130 K) {worstPCoolProp:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 1e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-10, $"p {worstP:E2}");
        Assert.IsTrue(worstPCoolProp < 2e-9, $"p vs CoolProp {worstPCoolProp:E2}");
        // (the tables follow the dome to 2e-10 there; CoolProp's QT densities 10 mK below Tc are 1e-9 off it)
        Assert.IsTrue(worstL < 3e-9, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 3e-9, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, Tc], NaN through; at Tc the tables close at the EOS critical point, CoolProp 8's (p_EOS(Tc,
        // rhoc) = 4872199.978 Pa, 4.6e-9 below the 4872200 Pa the fluid file tabulates)
        Assert.AreEqual(EthaneModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal, EthaneModel.SaturationPressure(Temperature.FromKelvin(80)).Pascal);
        Assert.AreEqual(EthaneModel.Critical.Pressure.Pascal, EthaneModel.SaturationPressure(Temperature.FromKelvin(330)).Pascal, 1e-6);
        Assert.AreEqual(Tc, EthaneModel.SaturationTemperature(Pressure.FromPascal(6e6)).Kelvin);
        Assert.AreEqual(Ttriple, EthaneModel.SaturationTemperature(Pressure.FromPascal(0.1)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(EthaneModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        Assert.AreEqual(RhoCrit, EthaneModel.DewDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
        Assert.AreEqual(RhoCrit, EthaneModel.BubbleDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -100 .. +20 C range of a low-temperature stage included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(new[] { 173.15, 213.15, 253.15, 293.15, Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new Ethane();
                var exact = new Ethane();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                var fastP = new Ethane();
                var exactP = new Ethane();
                fastP.UpdatePX(exact.Pressure, q);
                exactP.UpdatePXExact(exact.Pressure, q);
                foreach (var (f, e) in new[] { (fast, exact), (fastP, exactP) })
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
