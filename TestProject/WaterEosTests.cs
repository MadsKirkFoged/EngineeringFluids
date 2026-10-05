using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Ancillary;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Runtime.InteropServices;

namespace TestProject;

// IAPWS-95 (WaterEos, the generic Helmholtz term classes) against the IAPWS release's own check values, against
// CoolProp (the CoolProp64 library the SharpFluids package ships, called through PropsSI at the same (T, rho)), and
// against itself: numerical derivatives, and the isotherm path against the full evaluation. Then the saturation
// solver and a few flashes, which start from the seed ancillaries (WaterAncillary).
//
// CoolProp is never called at the critical point itself, and never for a phase from (D, H) or (D, S) inputs (both can
// crash the native library).
[TestClass]
public class WaterEosTests
{
    private static class CoolProp
    {
        [DllImport("CoolProp64", EntryPoint = "CSharp_PropsSI")]
        public static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);
    }

    private const double Tc = 647.096;
    private const double RhoCritMass = 322.0;           // kg/m3 (17873.72799560906 mol/m3 * 0.018015268 kg/mol)
    private const double MolarMass = 0.018015268;       // kg/mol

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static Water StateAt(double T, double rho)
        => new Water { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) IAPWS-95 release, Table 6: T = 500 K, rho = 838.025 kg/m3 (delta = rho/322, tau = 647.096/500), the values
    // as printed (9 significant digits)
    // ------------------------------------------------------------------
    [TestMethod]
    public void Iapws95Table6_IdealAndResidualParts()
    {
        double delta = 838.025 / RhoCritMass, tau = Tc / 500.0;
        WaterModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);

        void Printed(double published, int decimals, double actual, string name)
            => Assert.AreEqual(published, Math.Round(actual, decimals), 0.0, $"{name}: {actual:R}");

        Printed(0.204797733e1, 8, ideal.Value, "phi0");
        Printed(0.904611106e1, 8, ideal.dTau, "phi0_tau");
        Printed(-0.193249185e1, 8, ideal.dTau2, "phi0_tautau");
        // phi0_delta = 1/delta and phi0_deltadelta = -1/delta^2 are not part of IdealDerivatives; the table has
        // 0.384236747 and -0.147637878, which these reproduce
        Printed(0.384236747, 9, 1 / delta, "phi0_delta");
        Printed(-0.147637878, 9, -1 / (delta * delta), "phi0_deltadelta");

        Printed(-0.342693206e1, 8, residual.Value, "phir");
        Printed(-0.364366650, 9, residual.dDelta, "phir_delta");
        Printed(0.856063701, 9, residual.dDelta2, "phir_deltadelta");
        Printed(-0.581403435e1, 8, residual.dTau, "phir_tau");
        Printed(-0.223440737e1, 8, residual.dTau2, "phir_tautau");
        Printed(-0.112176915e1, 8, residual.dDeltadTau, "phir_deltatau");
    }

    // ------------------------------------------------------------------
    // (b) Single-phase properties against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over IAPWS-95's whole range: liquid, vapor, supercritical, near-critical, up to 2000 K and 1 GPa -
    // points inside the saturation dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            274, 280, 300, 330, 373.15, 400, 450, 500, 550, 600, 630, 640, 645, 646.5,
            647.2, 647.5, 648, 650, 655, 660, 680, 700, 750, 800, 900, 1000, 1200, 1500, 1800, 1999,
        ];
        double[] densities =
        [
            1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 200, 250, 280, 300, 310, 322, 335, 350, 380, 420, 500, 600, 700,
            800, 850, 900, 950, 1000, 1050, 1100, 1150, 1200, 1250,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = WaterBubbleDensity.Density(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = WaterDewDensity.Density(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                // Only states inside IAPWS-95's range (p <= 1 GPa) with a positive pressure
                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 1e9))
                    continue;

                yield return (T, rho);
            }
        }
    }

    [TestMethod]
    public void SinglePhaseProperties_MatchCoolProp()
    {
        // name, ours, CoolProp output, floor for the relative error (h, s and u pass through zero near the triple point)
        var checks = new (string Name, Func<Water, double> Get, string CoolProp, double Floor)[]
        {
            ("p", w => w.Pressure.Pascal, "P", 1),
            ("h", w => w.Enthalpy.JoulePerKilogram, "Hmass", 1e3),
            ("s", w => w.Entropy.JoulePerKilogramKelvin, "Smass", 1),
            ("u", w => w.InternalEnergy.JoulePerKilogram, "Umass", 1e3),
            ("cv", w => w.Cv.JoulePerKilogramKelvin, "Cvmass", 1),
            ("cp", w => w.Cp.JoulePerKilogramKelvin, "Cpmass", 1),
            ("w", w => w.SoundSpeed.MeterPerSecond, "A", 1),
        };

        var worst = checks.ToDictionary(c => c.Name, _ => (Err: 0.0, At: ""));
        int points = 0;
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            Water w = StateAt(T, rho);
            points++;
            foreach (var c in checks)
            {
                double expected = CoolProp.PropsSI(c.CoolProp, "T", T, "Dmass", rho, "Water");
                Assert.IsTrue(double.IsFinite(expected) && Math.Abs(expected) < 1e300, $"CoolProp failed for {c.Name} at {At(T, rho)}");
                double err = Math.Abs(c.Get(w) - expected) / Math.Max(Math.Abs(expected), c.Floor);
                if (err > worst[c.Name].Err)
                    worst[c.Name] = (err, At(T, rho));
            }
        }

        foreach (var c in checks)
            Console.WriteLine($"{c.Name,-3} max rel dev {worst[c.Name].Err:E2} at {worst[c.Name].At}");
        Console.WriteLine($"{points} points");

        Assert.IsTrue(points > 500, $"only {points} grid points");
        foreach (var c in checks)
        {
            // State functions to ~1e-12; cp and w carry the cancellation of 1 + 2 delta alphaR_delta + ... near the
            // critical point
            double tol = c.Name is "cp" or "w" or "cv" ? 1e-9 : 1e-10;
            Assert.IsTrue(worst[c.Name].Err < tol, $"{c.Name}: {worst[c.Name].Err:E2} at {worst[c.Name].At}");
        }
    }

    // ------------------------------------------------------------------
    // (c) Analytic derivatives against central differences of the next lower derivative
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 300.0, 1e-4 };   // dilute vapor
        yield return new object[] { 450.0, 0.02 };   // vapor
        yield return new object[] { 300.0, 3.1 };    // cold liquid (the l = 6 terms)
        yield return new object[] { 500.0, 2.6 };    // the IAPWS check point region
        yield return new object[] { 640.0, 1.6 };    // near-critical liquid (non-analytic terms active)
        yield return new object[] { 650.0, 1.0 };    // near-critical supercritical
        yield return new object[] { 647.5, 0.95 };   // closer still
        yield return new object[] { 700.0, 1.3 };    // supercritical
        yield return new object[] { 1500.0, 0.8 };   // hot
        yield return new object[] { 1999.0, 3.0 };   // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        WaterModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        WaterModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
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

    // ------------------------------------------------------------------
    // (d) The isotherm path (AtTau + ResidualDelta) against the full evaluation
    // ------------------------------------------------------------------
    [TestMethod]
    public void IsothermPath_MatchesFullEvaluation()
    {
        double worst = 0;
        string worstAt = "";
        var rng = new Random(95);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.3236 (2000 K) .. 2.37 (273 K), log-uniform delta 1e-6 .. 3.9; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1 (non-analytic terms near their singular point)
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.3236 + (2.37 - 0.3236) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.9) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            WaterModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            WaterModel isotherm = WaterModel.AtTau(tau, lnTau);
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
    // (e) SolveAtT against CoolProp's QT flash, and how close to Tc it converges
    // ------------------------------------------------------------------
    // Below ~322 K SolveAtT fails at some temperatures ("did not converge"): its pressure tolerance, 1e-9 of psat, is
    // 6e-7 Pa at the triple point, while the liquid branch's pressure rho*R*T*(1 + delta*alphaR_delta) carries ~3e-5 Pa
    // of rounding there (Z = 5e-6 is the difference of terms of order 100; CoolProp's own evaluation: ~5e-4 Pa). That is
    // a limit of the solver's tolerance for a fluid this stiff, not of the EOS - those temperatures are counted and
    // skipped here; the others must match.
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var water = new Water();
        // worst relative deviation of p, rhoL, rhoV: [0] below 640 K, [1] from 640 K to 647.09 K
        var worst = new double[2, 3];
        var worstAt = new string[2, 3];
        int failed = 0;
        double highestFailure = 0;

        // 273.16 K to 647.09 K (CoolProp's own critical-region splines take over above 647.0954 K)
        IEnumerable<double> temperatures = Enumerable.Range(0, 400).Select(i => 273.16 + i * (640.0 - 273.16) / 399)
            .Concat(Enumerable.Range(1, 90).Select(i => 640.0 + i * (647.09 - 640.0) / 90));
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = water.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                highestFailure = T;
                continue;
            }
            double p = CoolProp.PropsSI("P", "T", T, "Q", 0, "Water");
            double rhoL = CoolProp.PropsSI("Dmolar", "T", T, "Q", 0, "Water");
            double rhoV = CoolProp.PropsSI("Dmolar", "T", T, "Q", 1, "Water");

            int region = T < 640 ? 0 : 1;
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
            Console.WriteLine($"SolveAtT vs CoolProp QT, {(region == 0 ? "273.16 .. 640 K" : "640 .. 647.09 K")}: "
                + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})")));
        }
        Console.WriteLine($"{failed} of 490 temperatures did not converge, the highest {highestFailure:R} K");

        Assert.AreEqual(0, failed, $"{failed} failures, up to {highestFailure} K");

        // Below 640 K: psat is limited by the rounding of the liquid's ln(phi) (4.5e-8 at the triple point; CoolProp's own QT and
        // TS flashes disagree by 4.9e-8 there, and SolveAtT's tolerance never goes below 4x that noise), and of its pressure (3e-5 Pa of 600 Pa at the triple
        // point, on both sides); close to Tc the dome is ill-conditioned for both solvers
        double[,] tolerance = { { 2.5e-7, 1e-9, 5e-9 }, { 1e-8, 3e-6, 3e-6 } };
        for (int region = 0; region < 2; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{names[k]} {worst[region, k]:E2} at {worstAt[region, k]}");
        }
    }

    [TestMethod]
    public void SolveAtT_ConvergesCloseToTc()
    {
        var water = new Water();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = water.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below Tc: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter, rhoc = 17873.72799560906;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome: rhoL > rhoc > rhoV, closing monotonically toward rhoc
            Assert.IsTrue(rhoL > rhoc && rhoV < rhoc, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            prevL = rhoL;
            prevV = rhoV;
            closest = gap;
        }
        Console.WriteLine($"closest to Tc: {closest:G2} K");
        Assert.IsTrue(closest <= 1e-3, $"SolveAtT only converges down to {closest} K below Tc");
    }

    // ------------------------------------------------------------------
    // (f) Flashes at ordinary engineering states, against CoolProp (they start from the seed ancillaries)
    // ------------------------------------------------------------------
    private static void Rel(double expected, double actual, double tol, string what)
        => Assert.IsTrue(Math.Abs(actual / expected - 1) <= tol, $"{what}: expected {expected:R}, got {actual:R} ({Math.Abs(actual / expected - 1):E2})");

    [DataTestMethod]
    [DataRow(1e5, 293.15)]     // 1 bar, 20 C liquid
    [DataRow(1e6, 473.15)]     // 10 bar, 200 C superheated steam
    [DataRow(1e5, 373.0)]      // 1 bar just below saturation (liquid)
    [DataRow(1e5, 374.0)]      // 1 bar just above saturation (vapor)
    [DataRow(1e7, 573.15)]     // 100 bar, 300 C liquid
    [DataRow(3e7, 700.0)]      // supercritical
    [DataRow(2e8, 400.0)]      // compressed liquid
    public void UpdatePT_And_UpdatePH_MatchCoolProp(double p, double T)
    {
        double rho = CoolProp.PropsSI("Dmass", "P", p, "T", T, "Water");
        double h = CoolProp.PropsSI("Hmass", "P", p, "T", T, "Water");
        double s = CoolProp.PropsSI("Smass", "P", p, "T", T, "Water");

        // UpdatePT converges to 1e-8 in relative pressure, so ~1e-8 in the density of a gas
        var w = new Water();
        w.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
        Rel(rho, w.Density.KilogramPerCubicMeter, 2e-8, "PT rho");
        Rel(h, w.Enthalpy.JoulePerKilogram, 2e-8, "PT h");
        Rel(s, w.Entropy.JoulePerKilogramKelvin, 2e-8, "PT s");

        var wh = new Water();
        wh.UpdatePH(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(h));
        Rel(T, wh.Temperature.Kelvin, 2e-8, "PH T");
        Rel(rho, wh.Density.KilogramPerCubicMeter, 2e-8, "PH rho");
    }

    [DataTestMethod]
    [DataRow(1e5)]
    [DataRow(1e6)]
    [DataRow(1e7)]
    public void UpdatePX_MatchesCoolProp(double p)
    {
        foreach (double q in new[] { 0.0, 0.5, 1.0 })
        {
            double T = CoolProp.PropsSI("T", "P", p, "Q", q, "Water");
            double rho = CoolProp.PropsSI("Dmass", "P", p, "Q", q, "Water");
            double h = CoolProp.PropsSI("Hmass", "P", p, "Q", q, "Water");

            // The fast flash reads T and both densities off the seed ancillaries (CoolProp's own, 0.014 % in p,
            // 0.14 % in rhoL, 0.25 % in rhoV)
            var fast = new Water();
            fast.UpdatePX(Pressure.FromPascal(p), q);
            Rel(T, fast.Temperature.Kelvin, 2e-5, $"PX T at q={q}");
            Rel(rho, fast.Density.KilogramPerCubicMeter, 5e-3, $"PX rho at q={q}");
            Rel(h, fast.Enthalpy.JoulePerKilogram, 5e-3, $"PX h at q={q}");

            // The exact flash solves the equilibrium against the EOS
            var exact = new Water();
            exact.UpdatePXExact(Pressure.FromPascal(p), q);
            Rel(T, exact.Temperature.Kelvin, 1e-9, $"PXExact T at q={q}");
            Rel(rho, exact.Density.KilogramPerCubicMeter, 1e-8, $"PXExact rho at q={q}");
            Rel(h, exact.Enthalpy.JoulePerKilogram, 1e-8, $"PXExact h at q={q}");
        }

        // A two-phase PH flash at 1 bar ... 100 bar, half way between the saturated states
        double hL = CoolProp.PropsSI("Hmass", "P", p, "Q", 0, "Water"), hV = CoolProp.PropsSI("Hmass", "P", p, "Q", 1, "Water");
        var ph = new Water();
        ph.UpdatePHExact(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(0.5 * (hL + hV)));
        Assert.AreEqual(0.5, ph.Quality, 1e-7, "PHExact quality");
        Rel(CoolProp.PropsSI("T", "P", p, "Q", 0.5, "Water"), ph.Temperature.Kelvin, 1e-9, "PHExact T");
    }

    // ------------------------------------------------------------------
    // The ancillary tables (generated from the EOS dome by Tools/AncillaryGenerator): consistent with each other and on CoolProp's dome
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackCoolProp()
    {
        // rhoL: [0] below 620 K, [1] above (closer to Tc the two EOS domes drift apart at the 1e-7 level)
        double worstT = 0, worstP = 0, worstV = 0;
        double[] worstL = new double[2];
        foreach (double T in Enumerable.Range(0, 300).Select(i => 273.16 + i * (647.0 - 273.16) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = WaterSaturationPressure.Pressure(t);
            worstT = Math.Max(worstT, Math.Abs(WaterSaturationTemperature.Temperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / CoolProp.PropsSI("P", "T", T, "Q", 0, "Water") - 1));
            int band = T < 620 ? 0 : 1;
            worstL[band] = Math.Max(worstL[band], Math.Abs(WaterBubbleDensity.Density(t).MolesPerCubicMeter / CoolProp.PropsSI("Dmolar", "T", T, "Q", 0, "Water") - 1));
            worstV = Math.Max(worstV, Math.Abs(WaterDewDensity.Density(t).MolesPerCubicMeter / CoolProp.PropsSI("Dmolar", "T", T, "Q", 1, "Water") - 1));
        }
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, p {worstP:E2}, rhoL {worstL[0]:E2} (below 620 K) {worstL[1]:E2} (above), rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 1e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 1e-7, $"p {worstP:E2}");
        Assert.IsTrue(worstL[0] < 1e-9, $"rhoL {worstL[0]:E2}");
        Assert.IsTrue(worstL[1] < 1e-6, $"rhoL {worstL[1]:E2}");
        Assert.IsTrue(worstV < 1e-6, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, Tc], NaN through
        Assert.AreEqual(WaterSaturationPressure.Pressure(Temperature.FromKelvin(273.16)).Pascal, WaterSaturationPressure.Pressure(Temperature.FromKelvin(200)).Pascal);
        Assert.AreEqual(22064000.0, WaterSaturationPressure.Pressure(Temperature.FromKelvin(700)).Pascal, 1e-5); // p_EOS(Tc, rhoc)
        Assert.AreEqual(Tc, WaterSaturationTemperature.Temperature(Pressure.FromPascal(3e7)).Kelvin);
        Assert.AreEqual(273.16, WaterSaturationTemperature.Temperature(Pressure.FromPascal(100)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(WaterSaturationTemperature.Temperature(Pressure.FromPascal(double.NaN)).Kelvin));
        Assert.IsTrue(double.IsNaN(WaterBubbleDensity.Density(Temperature.FromKelvin(double.NaN)).MolesPerCubicMeter));
        Assert.AreEqual(17873.72799560906, WaterDewDensity.Density(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-9);
    }
}
