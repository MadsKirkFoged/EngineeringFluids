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

// The generated CO2 model (Fluids/CarbonDioxide.cs: Span-Wagner as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms one by one, numerical derivatives, the isotherm path against the
// full evaluation, the saturation solver against CoolProp's QT flash, the generated ancillary tables, and the fast
// two-phase flashes against the exact ones. (The term classes and MeltingLine on other fluids' coefficients:
// GenericEosTests.)
//
// CoolProp is never asked inside the dome at (T, rho), and never exactly at the critical point.
[TestClass]
public class CarbonDioxideEosTests
{
    // CoolProp 8's critical point, located on the EOS (6.4 tabulated 304.1282 K, 10624.9063 mol/m3), as the model carries it
    private static readonly double Tc = CarbonDioxideModel.Critical.Temperature.Kelvin;
    private const double Ttriple = 216.592;
    private static readonly double RhoCrit = CarbonDioxideModel.Critical.MolarDensity.MolesPerCubicMeter; // mol/m3
    private const double MolarMass = 0.0440098; // kg/mol

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static CarbonDioxide StateAt(double T, double rho)
        => new CarbonDioxide { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over Span-Wagner's whole range - triple point to 2000 K, dilute gas to 1500 kg/m3 (p up to 800 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            217, 220, 230, 240, 250, 260, 270, 280, 290, 295, 300, 302, 303.5, 304, 304.1, 304.2, 304.5, 305, 306, 308, 310,
            315, 320, 330, 350, 380, 420, 500, 600, 800, 1000, 1300, 1600, 1999,
        ];
        double[] densities =
        [
            1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 200, 250, 300, 350, 400, 430, 450, 467.6, 480, 500, 550, 600, 650,
            700, 750, 800, 850, 900, 950, 1000, 1050, 1100, 1150, 1200, 1250, 1300, 1400, 1500,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = CarbonDioxideModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = CarbonDioxideModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                // Only states inside the EOS's range (p <= 800 MPa) with a positive pressure
                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 8e8))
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
        var checks = new (string Name, Func<CarbonDioxide, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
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
        using var cp = new CoolPropAbstractState("CO2");
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            CarbonDioxide c = StateAt(T, rho);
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

        Assert.IsTrue(points > 900, $"only {points} grid points");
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
    // enthalpy/entropy offset (CoolProp's IIR reference state) and the Planck-Einstein sign convention, the residual part
    // the power, Gaussian and non-analytic terms. Relative to the value, with an absolute floor of 1e-6 (alphaR and its
    // derivatives vanish in the dilute gas).
    [TestMethod]
    public void HelmholtzTerms_MatchCoolProp()
    {
        using var cp = new CoolPropAbstractState("CO2");
        // [0] the values and first derivatives, [1] the second derivatives: up to 1e-10 of these are rounding where they are a
        // remainder of much larger terms (CO2's Gaussian terms cancel each other by four orders of magnitude)
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            double tau = cp.Tau, delta = cp.Delta;
            CarbonDioxideModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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

        // The reference state itself: h = 200 kJ/kg and s = 1 kJ/kg/K for the saturated liquid at 0 C
        var c = new CarbonDioxide();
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
        yield return new object[] { 220.0, 2.5 };    // cold liquid (the l = 4..6 terms)
        yield return new object[] { 280.0, 2.0 };    // liquid
        yield return new object[] { 303.0, 1.4 };    // near-critical liquid (Gaussian and non-analytic terms)
        yield return new object[] { 305.0, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 304.5, 0.9 };    // closer still
        yield return new object[] { 320.0, 1.5 };    // gas cooler
        yield return new object[] { 1000.0, 0.5 };   // hot
        yield return new object[] { 1999.0, 2.5 };   // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        CarbonDioxideModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        CarbonDioxideModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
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
        var rng = new Random(744);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.152 (2000 K) .. 1.404 (216.6 K), log-uniform delta 1e-6 .. 3.2; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1 (non-analytic terms near their singular point)
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.152 + (1.404 - 0.152) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.2) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            CarbonDioxideModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            CarbonDioxideModel isotherm = CarbonDioxideModel.AtTau(tau, lnTau);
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
        // The two sum the same terms in different orders: CO2's Gaussian terms (n = 26641.6 and -24027.2 at the same eta,
        // epsilon) leave up to ~1e-10 of rounding where the sum is small
        Console.WriteLine($"max rel dev isotherm vs full: {worst:E2} at {worstAt}");
        Assert.IsTrue(worst < 1e-10, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp's QT flash, from the triple point to near Tc
    // ------------------------------------------------------------------
    // Within ~1 mK of Tc SolveAtT's own noise grows (p and g are flat across the narrow dome; CoolProp 6.4's saturation also
    // drifted off it there, CoolProp 8's superancillary does not), so the comparison ends 0.5 mK below Tc, with a looser band
    // from 300 K on
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var co2 = new CarbonDioxide();
        // worst relative deviation of p, rhoL, rhoV: [0] below 300 K, [1] from 300 K to 0.5 mK below Tc
        var worst = new double[2, 3];
        var worstAt = new string[2, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 300).Select(i => Ttriple + i * (300.0 - Ttriple) / 299)
            .Concat(Enumerable.Range(1, 40).Select(i => 300.0 + i * (Tc - 5e-4 - 300.0) / 40))
            .Concat(new[] { Tc - 0.1, Tc - 0.01, Tc - 3e-3, Tc - 1e-3 });
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = co2.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "CO2");
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "CO2");
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "CO2");

            int region = T < 300 ? 0 : 1;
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
            Console.WriteLine($"SolveAtT vs CoolProp QT, {(region == 0 ? "triple point .. 300 K" : "300 K .. Tc - 0.5 mK")}: "
                + string.Join(", ", Enumerable.Range(0, 3).Select(k => $"{names[k]} {worst[region, k]:E2} ({worstAt[region, k]})")));
        }

        Assert.AreEqual(0, failed, $"{failed} temperatures did not converge");
        // Both solve to ~1e-9 in p, which leaves the vapor density ~1e-9 apart too
        double[,] tolerance = { { 2e-9, 2e-9, 3e-9 }, { 2e-9, 1e-6, 1e-6 } };
        for (int region = 0; region < 2; region++)
        {
            for (int k = 0; k < 3; k++)
                Assert.IsTrue(worst[region, k] < tolerance[region, k], $"{names[k]} {worst[region, k]:E2} at {worstAt[region, k]}");
        }
    }

    [TestMethod]
    public void SolveAtT_ConvergesCloseToTc()
    {
        var co2 = new CarbonDioxide();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = co2.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below Tc: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome, closing monotonically toward rhoc, and on the ancillary tables (fitted to the dome as traced by
            // continuation; 5%-perturbed restarts re-converge to 1e-8 at 2^-22 = 73 microK below Tc, but only to 1.2e-5 at
            // 2^-28 = 1.1 microK, where the dome itself is no better defined in double precision)
            Assert.IsTrue(rhoL > RhoCrit && rhoV < RhoCrit, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            double tableL = CarbonDioxideModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = CarbonDioxideModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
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

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator carbondioxide), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackCoolProp()
    {
        double worstT = 0, worstP = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = CarbonDioxideModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(CarbonDioxideModel.SaturationTemperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, "CO2") - 1));
            worstL = Math.Max(worstL, Math.Abs(CarbonDioxideModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, "CO2") - 1));
            worstV = Math.Max(worstV, Math.Abs(CarbonDioxideModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, "CO2") - 1));
        }
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, p {worstP:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 2e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-9, $"p {worstP:E2}");
        Assert.IsTrue(worstL < 1e-7, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 1e-7, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, Tc], NaN through; at Tc the tables close at the EOS critical point, CoolProp 8's Tc and pc
        // (7377298.37 Pa, 2.2e-7 below the 7377300 Pa CoolProp 6.4 tabulated)
        Assert.AreEqual(CarbonDioxideModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal, CarbonDioxideModel.SaturationPressure(Temperature.FromKelvin(200)).Pascal);
        Assert.AreEqual(CarbonDioxideModel.Critical.Pressure.Pascal, CarbonDioxideModel.SaturationPressure(Temperature.FromKelvin(400)).Pascal, 1e-6);
        Assert.AreEqual(Tc, CarbonDioxideModel.SaturationTemperature(Pressure.FromPascal(1e7)).Kelvin);
        Assert.AreEqual(Ttriple, CarbonDioxideModel.SaturationTemperature(Pressure.FromPascal(1e5)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(CarbonDioxideModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        // (the tables close 2.9e-7 from the critical density CoolProp 8 locates on the EOS - a flat inflection, whose density
        // double precision fixes only to a few 1e-7)
        Assert.AreEqual(RhoCrit, CarbonDioxideModel.DewDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-6 * RhoCrit);
        Assert.AreEqual(RhoCrit, CarbonDioxideModel.BubbleDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-6 * RhoCrit);
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -50 .. +30 C evaporator and condenser range included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(new[] { Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new CarbonDioxide();
                var exact = new CarbonDioxide();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                // (the EOS's saturation pressure at the triple point, 517964.34333 Pa, is 2e-10 below the tabulated one, under
                // which the PX flashes find no dome)
                Pressure p = Pressure.Max(exact.Pressure, exact.LimitPressureMin);
                var fastP = new CarbonDioxide();
                var exactP = new CarbonDioxide();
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
