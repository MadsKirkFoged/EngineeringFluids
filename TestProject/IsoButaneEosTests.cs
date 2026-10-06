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

// The generated isobutane model (Fluids/IsoButane.cs: Buecker-Wagner as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms, numerical derivatives, the isotherm path against the full
// evaluation, the saturation solver against CoolProp's QT flash and the traced dome, the generated ancillary tables, the
// fast two-phase flashes against the exact ones, and where the dome ends.
//
// The EOS's own critical point is its reducing state, 407.81 K: the dome, the ancillary tables and SolveAtT end there.
// CoolProp 8 states it as Tc (407.8100000000046 K); CoolProp 6.4 stated 407.817 K, 7 mK above it (see
// IsoButaneParityTests). CoolProp is never asked inside the dome at (T, rho), and never at a critical point.
[TestClass]
public class IsoButaneEosTests
{
    private static readonly double Tc = IsoButaneModel.Critical.Temperature.Kelvin; // CoolProp 8's, the EOS's own
    private const double TcEos = 407.81;   // the EOS's reducing temperature: the dome ends here (4.6e-12 K below Tc)
    private const double Ttriple = 113.73;
    private const double RhoCrit = 3879.756788283995; // mol/m3
    private const double MolarMass = 0.0581222;        // kg/mol
    private const double PcEos = 3629000.016649347;    // Pa, p_EOS(TcEos, RhoCrit): where the tables close

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static IsoButane StateAt(double T, double rho)
        => new IsoButane { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over the EOS's range - triple point to 575 K, dilute gas to the compressed liquid (p up to 35 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            114, 120, 130, 150, 175, 200, 233.15, 261.4, 273.15, 300, 333.15, 360, 380, 395, 400, 405, 407, 407.5, 407.7,
            407.8, 408, 408.5, 410, 415, 420, 430, 450, 500, 550, 574,
        ];
        double[] densities =
        [
            1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 180, 200, 215, 225.5, 235, 250, 270, 300, 350, 400, 450, 500, 550,
            600, 650, 700, 720, 740, 760,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < TcEos)
                {
                    double rhoL = IsoButaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = IsoButaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                // Only states inside the EOS's range (p <= 35 MPa) with a positive pressure
                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 3.5e7))
                    continue;

                yield return (T, rho);
            }
        }
    }

    // Near the critical point cp, cv and w carry the cancellation of 1 + 2 delta alphaR_delta + ... (cp diverges): there
    // two evaluations of the same EOS differ by more than elsewhere
    private static bool NearCritical(double T, double rho) => Math.Abs(T - TcEos) < 1 && Math.Abs(rho / (RhoCrit * MolarMass) - 1) < 0.15;

    [TestMethod]
    public void SinglePhaseProperties_MatchCoolProp()
    {
        var checks = new (string Name, Func<IsoButane, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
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
        using var cp = new CoolPropAbstractState("IsoButane");
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            IsoButane c = StateAt(T, rho);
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
            // Every property to ~1e-13 (measured: 1e-13 at worst, cp), and within 1 K of Tc to ~1e-12 (cp, k): no
            // non-analytic terms, and the Gaussian ones do not cancel each other as CO2's do
            Assert.IsTrue(worst[0][c.Name].Err < 1e-12, $"{c.Name}: {worst[0][c.Name].Err:E2} at {worst[0][c.Name].At}");
            Assert.IsTrue(worst[1][c.Name].Err < 1e-10, $"{c.Name} near Tc: {worst[1][c.Name].Err:E2} at {worst[1][c.Name].At}");
        }
    }

    // alpha0, alphaR and every derivative the properties use, term sum against term sum: the ideal part checks the
    // enthalpy/entropy offset (CoolProp's IIR reference state) and the Planck-Einstein terms, the residual part the power
    // and Gaussian terms. Relative to the value, with an absolute floor of 1e-6 (alphaR and its derivatives vanish in the
    // dilute gas).
    [TestMethod]
    public void HelmholtzTerms_MatchCoolProp()
    {
        using var cp = new CoolPropAbstractState("IsoButane");
        // [0] the values and first derivatives, [1] the second derivatives
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            double tau = cp.Tau, delta = cp.Delta;
            IsoButaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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
        // (the second derivatives' worst, 1e-10, is alphaR_deltadelta in the dilute gas, a remainder of O(1) terms)
        Console.WriteLine($"max rel dev of the Helmholtz terms: {worst[0]:E2} at {worstAt[0]}; second derivatives {worst[1]:E2} at {worstAt[1]}");
        Assert.IsTrue(worst[0] < 1e-12, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-9, $"{worst[1]:E2} at {worstAt[1]}");

        // The reference state itself: h = 200 kJ/kg and s = 1 kJ/kg/K for the saturated liquid at 0 C
        var c = new IsoButane();
        c.UpdateXTExact(0, Temperature.FromKelvin(273.15));
        Assert.AreEqual(200e3, c.Enthalpy.JoulePerKilogram, 1e-2);
        Assert.AreEqual(1e3, c.Entropy.JoulePerKilogramKelvin, 1e-5);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 300.0, 1e-3 };   // dilute gas
        yield return new object[] { 250.0, 0.05 };   // vapor
        yield return new object[] { 120.0, 3.25 };   // cold liquid near the triple point
        yield return new object[] { 280.0, 2.5 };    // liquid
        yield return new object[] { 405.0, 1.4 };    // near-critical liquid (the Gaussian terms)
        yield return new object[] { 408.0, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 407.9, 0.9 };    // closer still
        yield return new object[] { 340.0, 0.3 };    // superheated vapor (compressor discharge)
        yield return new object[] { 500.0, 1.0 };    // hot
        yield return new object[] { 574.0, 2.0 };    // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        IsoButaneModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        IsoButaneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
        return i;
    }

    [DataTestMethod]
    [DynamicData(nameof(DerivativePoints), DynamicDataSourceType.Method)]
    public void Derivatives_MatchFiniteDifferences(double T, double delta)
    {
        double tau = TcEos / T;
        // (in the dilute gas alphaR_delta is O(1) - the d = 1 terms - so its differences over 1e-6 delta would be rounding)
        double hT = 1e-6 * tau, hD = 1e-6 * Math.Max(delta, 0.1);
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
        var rng = new Random(600);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.709 (575 K) .. 3.586 (113.73 K), log-uniform delta 1e-6 .. 3.4; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1 (the Gaussian terms' peak)
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.709 + (3.586 - 0.709) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.4) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            IsoButaneModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            IsoButaneModel isotherm = IsoButaneModel.AtTau(tau, lnTau);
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
        Assert.IsTrue(worst < 1e-11, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp's QT flash, and against the traced dome where CoolProp is no reference
    // ------------------------------------------------------------------
    // CoolProp's QT flash is a reference up to 407.75 K (CoolProp 6.4 read critical-region splines from 407.7518 K up;
    // CoolProp 8's superancillary does not, see IsoButaneParityTests), with a looser band from 405 K on, where the dome
    // flattens. Its densities are on the dome down to the triple point (to 1e-14), but the saturation pressure it reports
    // is off the EOS's pressure at them near the triple point: 1.3e-6 at 113.8 K, 9e-10 at 150 K (CoolProp 6.4: the liquid's
    // pressure, 4e-8 at 150 - 160 K). So from 150 to 190 K its pressure is compared more loosely.
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_From150KToItsSplines()
    {
        var iso = new IsoButane();
        // worst relative deviation of p, rhoL, rhoV: [0] 150 .. 190 K, [1] 190 .. 405 K, [2] 405 .. 407.75 K
        var worst = new double[3, 3];
        var worstAt = new string[3, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 300).Select(i => 150.0 + i * (405.0 - 150.0) / 299)
            .Concat(Enumerable.Range(1, 40).Select(i => 405.0 + i * (407.75 - 405.0) / 40));
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = iso.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "IsoButane");
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "IsoButane");
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "IsoButane");

            int region = T < 190 ? 0 : T < 405 ? 1 : 2;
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
        string[] regions = ["150 .. 190 K", "190 .. 405 K", "405 .. 407.75 K"];
        for (int region = 0; region < 3; region++)
        {
            Console.WriteLine($"SolveAtT vs CoolProp QT, {regions[region]}: "
                + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})")));
        }

        Assert.AreEqual(0, failed, $"{failed} temperatures did not converge");
        double[,] tolerance = { { 1e-7, 2e-9, 3e-9 }, { 2e-9, 2e-9, 3e-9 }, { 2e-9, 1e-7, 1e-7 } };
        for (int region = 0; region < 3; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{names[k]} {worst[region, k]:E2} at {worstAt[region, k]}");
        }
    }

    // From the triple point to 150 K - saturation pressures of 0.023 to 24 Pa, the saturated liquid's Z down to 2e-9 -
    // SolveAtT (equal Gibbs energies there) against the dome the ancillary generator traced, to which the tables are fitted
    // to 1e-10; SolveAtP likewise against the T(p) table
    [TestMethod]
    public void SolveAtT_FollowsTheDomeFromTheTriplePoint()
    {
        var iso = new IsoButane();
        double worstP = 0, worstL = 0, worstV = 0, worstT = 0;
        foreach (double T in Enumerable.Range(0, 400).Select(i => Ttriple + i * (150.0 - Ttriple) / 399))
        {
            var t = Temperature.FromKelvin(T);
            var sat = iso.SolveAtT(t);
            worstP = Math.Max(worstP, Math.Abs(sat.Psat.Pascal / IsoButaneModel.SaturationPressure(t).Pascal - 1));
            worstL = Math.Max(worstL, Math.Abs(sat.RhomolarL.MolesPerCubicMeter / IsoButaneModel.BubbleDensity(t).MolesPerCubicMeter - 1));
            worstV = Math.Max(worstV, Math.Abs(sat.RhomolarV.MolesPerCubicMeter / IsoButaneModel.DewDensity(t).MolesPerCubicMeter - 1));

            Pressure p = Pressure.Max(sat.Psat, iso.LimitPressureMin);
            worstT = Math.Max(worstT, Math.Abs(iso.SolveAtP(p).T.Kelvin - IsoButaneModel.SaturationTemperature(p).Kelvin));
        }
        Console.WriteLine($"SolveAtT vs the tables, triple point .. 150 K: p {worstP:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}; SolveAtP T {worstT:E2} K");
        Assert.IsTrue(worstP < 1e-9, $"p {worstP:E2}");
        Assert.IsTrue(worstL < 1e-10, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 1e-9, $"rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 1e-8, $"T {worstT:E2} K");
    }

    [TestMethod]
    public void SolveAtT_ConvergesCloseToTheEndOfTheDome()
    {
        var iso = new IsoButane();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6 })
        {
            double T = TcEos - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = iso.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below the dome's end: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"TcEos - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome, closing monotonically toward rhoc, and on the ancillary tables - to the dome's own noise closer
            // than 0.4 mK (the generator: 5e-6, the tables 1.1e-5 off it there), and in the last 10 microK to SolveAtT's
            // (its polishing steps at the rounding floor of the flat dome leave 5e-5 at 1 microK)
            Assert.IsTrue(rhoL > RhoCrit && rhoV < RhoCrit, $"at TcEos - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at TcEos - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at TcEos - {gap} K");
            double tableL = IsoButaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = IsoButaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tol = gap >= 1e-4 ? 1e-7 : gap >= 1e-5 ? 3e-5 : 1e-4;
            Assert.AreEqual(tableL, rhoL, tol * tableL, $"rhoL vs the table at TcEos - {gap} K");
            Assert.AreEqual(tableV, rhoV, tol * tableV, $"rhoV vs the table at TcEos - {gap} K");
            prevL = rhoL;
            prevV = rhoV;
            closest = gap;
        }
        Console.WriteLine($"closest to the dome's end: {closest:G2} K");
        Assert.IsTrue(closest <= 1e-5, $"SolveAtT only converges down to {closest} K below the dome's end");
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator isobutane), where the dome ends, and the fast flashes
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackCoolProp()
    {
        double worstT = 0, worstP = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => 150.0 + i * (407.75 - 150.0) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = IsoButaneModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(IsoButaneModel.SaturationTemperature(p).Kelvin - T));
            // (CoolProp's reported saturation pressure is a reference from 190 K, see SolveAtT_MatchesCoolProp_From150KToItsSplines)
            if (T >= 190)
                worstP = Math.Max(worstP, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "IsoButane") - 1));
            worstL = Math.Max(worstL, Math.Abs(IsoButaneModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "IsoButane") - 1));
            worstV = Math.Max(worstV, Math.Abs(IsoButaneModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "IsoButane") - 1));
        }
        // The inversion over the whole range, the triple point included
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (TcEos - 0.01 - Ttriple) / 299))
            worstT = Math.Max(worstT, Math.Abs(IsoButaneModel.SaturationTemperature(IsoButaneModel.SaturationPressure(Temperature.FromKelvin(T))).Kelvin - T));
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K; against CoolProp p {worstP:E2} (from 190 K), rhoL {worstL:E2}, rhoV {worstV:E2} (from 150 K)");
        Assert.IsTrue(worstT < 2e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-9, $"p {worstP:E2}");
        Assert.IsTrue(worstL < 1e-8, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 1e-8, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, TcEos], NaN through; from the EOS's critical temperature on the critical values
        // (to rounding: the clamped end of the table is evaluated at its own stored triple point)
        double pTriple = IsoButaneModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal;
        Assert.AreEqual(pTriple, IsoButaneModel.SaturationPressure(Temperature.FromKelvin(100)).Pascal, 1e-13 * pTriple);
        Assert.AreEqual(PcEos, IsoButaneModel.SaturationPressure(Temperature.FromKelvin(TcEos)).Pascal, 1e-3);
        Assert.AreEqual(PcEos, IsoButaneModel.SaturationPressure(Temperature.FromKelvin(Tc)).Pascal, 1e-3);
        Assert.AreEqual(Tc, IsoButaneModel.SaturationTemperature(Pressure.FromPascal(1e7)).Kelvin);
        Assert.AreEqual(Ttriple, IsoButaneModel.SaturationTemperature(Pressure.FromPascal(1e-3)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(IsoButaneModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        // (to 2e-6: the tables regenerated for CoolProp 8's Tc end 9.5e-7 below the critical density - which a flat
        // inflection fixes in double precision only to ~1e-7; the 6.4 tables ended on it, at the reducing state, to 1e-9)
        foreach (double T in new[] { TcEos, 407.815 })
        {
            Assert.AreEqual(RhoCrit, IsoButaneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter, 2e-6 * RhoCrit);
            Assert.AreEqual(RhoCrit, IsoButaneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter, 2e-6 * RhoCrit);
        }
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below the end of the dome - the -40 .. +60 C evaporator and condenser range included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 150).Select(i => Ttriple + i * (TcEos - 0.01 - Ttriple) / 149)
            .Concat(new[] { TcEos - 5e-3, TcEos - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = TcEos - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new IsoButane();
                var exact = new IsoButane();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                // (the EOS's saturation pressure at the triple point, 0.02289066 Pa, is 7.8e-6 below CoolProp's tabulated
                // one, under which the PX flashes find no dome)
                Pressure p = Pressure.Max(exact.Pressure, exact.LimitPressureMin);
                var fastP = new IsoButane();
                var exactP = new IsoButane();
                fastP.UpdatePX(p, q);
                exactP.UpdatePXExact(p, q);
                foreach (var (f, e) in new[] { (fast, exact), (fastP, exactP) })
                {
                    foreach (var (name, x, y) in new[] { ("p", e.Pressure.Pascal, f.Pressure.Pascal), ("T", e.Temperature.Kelvin, f.Temperature.Kelvin),
                        ("rho", e.Density.KilogramPerCubicMeter, f.Density.KilogramPerCubicMeter), ("h", e.Enthalpy.JoulePerKilogram, f.Enthalpy.JoulePerKilogram),
                        ("s", e.Entropy.JoulePerKilogramKelvin, f.Entropy.JoulePerKilogramKelvin) })
                    {
                        // h and s cross zero (the IIR reference state): relative to 1 kJ/kg and 1 J/kg/K at least
                        double floor = name == "h" ? 1e3 : name == "s" ? 1 : 0;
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
        Console.WriteLine($"fast vs exact: {worst[0]:E2} at {worstAt[0]}; within 10 mK of the dome's end {worst[1]:E2} at {worstAt[1]}");
        Assert.IsTrue(worst[0] < 2e-9, $"{worst[0]:E2} at {worstAt[0]}");
        Assert.IsTrue(worst[1] < 1e-7, $"{worst[1]:E2} at {worstAt[1]}");
    }

    // Between the end of the EOS's dome (407.81 K, CoolProp 8's Tc) and the Tc CoolProp 6.4 stated (407.817 K) the fast
    // two-phase flashes reject like they do within 1 mK of the dome's end, the PT flash finds the gas (there is no liquid
    // branch), and the DP flash searches above the dome from its end, where the isotherms rise past Pc below the critical
    // density
    [TestMethod]
    public void BetweenTheEndOfTheDomeAndCoolPropsTc()
    {
        var iso = new IsoButane();
        Assert.ThrowsException<InvalidOperationException>(() => iso.UpdateTX(Temperature.FromKelvin(TcEos - 5e-4), 0.5));
        Assert.ThrowsException<InvalidOperationException>(() => iso.UpdateTX(Temperature.FromKelvin(407.815), 0.5));
        Assert.ThrowsException<InvalidOperationException>(() => iso.UpdatePX(Pressure.FromPascal(PcEos - 20), 0.5));
        iso.UpdatePX(Pressure.FromPascal(PcEos - 200), 0.5);
        Assert.IsTrue(TcEos - iso.Temperature.Kelvin > 1e-3);

        // PT just below Pc at 407.815 K: a supercritical-gas state of the EOS, reproduced by DP
        var gas = new IsoButane();
        gas.UpdatePT(Pressure.FromPascal(3.6e6), Temperature.FromKelvin(407.815));
        Assert.AreEqual(3.6e6, gas.Pressure.Pascal, 1e-8 * 3.6e6);
        Assert.IsTrue(gas.Density.KilogramPerCubicMeter < RhoCrit * MolarMass);

        // Above Pc, below the critical density, between the two critical temperatures
        double rho = 0.99 * RhoCrit * MolarMass;
        double pAbove = StateAt(407.815, rho).Pressure.Pascal;
        Assert.IsTrue(pAbove > 3629000, $"p = {pAbove} Pa");
        var dp = new IsoButane();
        dp.UpdateDP(Density.FromKilogramPerCubicMeter(rho), Pressure.FromPascal(pAbove));
        Assert.AreEqual(407.815, dp.Temperature.Kelvin, 1e-6);
    }

    // The HS flash of a dilute hot gas, whose entropy at the triple-point temperature would need a density below the TS
    // flash's range (1e-11 mol/m3): the search starts where the TS flash has a state
    [TestMethod]
    public void UpdateHS_OfADiluteHotGas_FindsTheState()
    {
        foreach (var (p, t) in new[] { (0.05, 450.0), (0.05, 575.0), (1.0, 575.0) })
        {
            var reference = new IsoButane();
            reference.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
            var hs = new IsoButane();
            hs.UpdateHS(reference.Enthalpy, reference.Entropy);
            Assert.AreEqual(t, hs.Temperature.Kelvin, 1e-6, $"{p} Pa, {t} K");
            Assert.AreEqual(p, hs.Pressure.Pascal, 1e-7 * p, $"{p} Pa, {t} K");
        }
    }

    // A liquid at a few Pa (Z ~ 1e-9): its pressure carries ~1e-6 of rounding, which the PT flash's density solve no
    // longer tries to get under; CoolProp's density for it agrees
    [TestMethod]
    public void UpdatePT_OfALiquidAtAFewPascal()
    {
        foreach (var (p, t) in new[] { (0.05, 113.735), (0.05, 115.5), (1.0, 120.0), (1.0, 130.0), (30.0, 113.735) })
        {
            var iso = new IsoButane();
            iso.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
            Assert.AreEqual(EngineeringFluids.Helmholtz.Phase.Phases.Liquid, iso.Phase);
            double expected = CoolPropFunctions.PropsSI("D", "P", p, "T", t, "IsoButane");
            Assert.AreEqual(expected, iso.Density.KilogramPerCubicMeter, 1e-12 * expected, $"{p} Pa, {t} K");
            Assert.AreEqual(p, iso.Pressure.Pascal, 1e-4 * p, $"{p} Pa, {t} K");
        }
    }
}
