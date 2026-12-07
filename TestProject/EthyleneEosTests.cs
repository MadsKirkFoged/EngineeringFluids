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

// The generated ethylene model (Fluids/Ethylene.cs: Smukala et al. 2000 as CoolProp 8.0.0 has it, on the generic term
// classes) against CoolProp - the CoolProp64 library SharpFluids 3.0.518 ships, through its AbstractState at the same
// (T, rho) - and against itself: the Helmholtz terms, numerical derivatives, the isotherm path against the full
// evaluation, the saturation solver against CoolProp's QT flash, the generated ancillary tables, and the fast two-phase
// flashes against the exact ones. (The term classes and MeltingLine on the same coefficients: GenericEosTests.) CoolProp
// has no viscosity or thermal conductivity for ethylene, so only the thermodynamic properties are compared.
//
// Ethylene's dome runs from 122 Pa at 103.989 K to 5.04 MPa at 282.35 K. CoolProp is never asked inside the dome at
// (T, rho), and never exactly at the critical point.
[TestClass]
public class EthyleneEosTests
{
    // CoolProp 8's critical point, located on the EOS (282.35000000000247 K, 5041692.175 Pa; the fluid file tabulates
    // 282.35 K and 5041800 Pa), as the model carries it
    private static readonly double Tc = EthyleneModel.Critical.Temperature.Kelvin;
    private const double Ttriple = 103.989;
    private static readonly double Ptriple = EthyleneModel.TripleLiquid.Pressure.Pascal;
    private static readonly double RhoCrit = EthyleneModel.Critical.MolarDensity.MolesPerCubicMeter; // mol/m3
    private const double MolarMass = 0.02805376;      // kg/mol
    private const string CoolPropName = "Ethylene";

    private static string At(double T, double rho) => string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, rho={rho:G9} kg/m3");

    private static Ethylene StateAt(double T, double rho)
        => new Ethylene { Temperature = Temperature.FromKelvin(T), Density = Density.FromKilogramPerCubicMeter(rho) };

    // ------------------------------------------------------------------
    // (a) Single-phase properties and the Helmholtz terms against CoolProp at the same (T, rho)
    // ------------------------------------------------------------------

    // (T, rho) over the EOS's range - triple point to 450 K, dilute gas to 700 kg/m3 (p up to the EOS's 300 MPa) - with
    // the near-critical region resolved, and points inside the dome (with a margin) left out
    public static IEnumerable<(double T, double Rho)> SinglePhaseGrid()
    {
        double[] temperatures =
        [
            104, 110, 120, 140, 160, 180, 200, 220, 240, 260, 270, 278, 281, 282, 282.5, 282.7, 283, 285, 287, 290, 300,
            350, 400, 450,
        ];
        double[] densities =
        [
            1e-4, 1e-3, 0.01, 0.1, 1, 3, 10, 30, 60, 100, 150, 180, 200, 214, 225, 240, 270, 300, 340, 380, 420, 460, 500,
            540, 580, 620, 650, 680, 700,
        ];

        foreach (double T in temperatures)
        {
            foreach (double rho in densities)
            {
                if (T < Tc)
                {
                    double rhoL = EthyleneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    double rhoV = EthyleneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter * MolarMass;
                    if (rho > 0.9 * rhoV && rho < 1.02 * rhoL)
                        continue;
                }

                double p = StateAt(T, rho).Pressure.Pascal;
                if (!(p > 0 && p <= 3e8))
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
        var checks = new (string Name, Func<Ethylene, double> Get, Func<CoolPropAbstractState, double> CoolProp, double Floor)[]
        {
            ("p", c => c.Pressure.Pascal, s => s.P, 1),
            ("h", c => c.Enthalpy.JoulePerKilogram, s => s.Hmass, 1e3),
            ("s", c => c.Entropy.JoulePerKilogramKelvin, s => s.Smass, 1),
            ("u", c => c.InternalEnergy.JoulePerKilogram, s => s.Umass, 1e3),
            ("cv", c => c.Cv.JoulePerKilogramKelvin, s => s.Cvmass, 1),
            ("cp", c => c.Cp.JoulePerKilogramKelvin, s => s.Cpmass, 1),
            ("w", c => c.SoundSpeed.MeterPerSecond, s => s.SpeedSound, 1),
        };

        // [0] away from the critical point, [1] within 1 K and 15 % of rhoc
        var worst = new[] { checks.ToDictionary(c => c.Name, _ => (Err: 0.0, At: "")), checks.ToDictionary(c => c.Name, _ => (Err: 0.0, At: "")) };
        int points = 0;
        using var cp = new CoolPropAbstractState(CoolPropName);
        foreach (var (T, rho) in SinglePhaseGrid())
        {
            cp.UpdateDmolarT(rho / MolarMass, T);
            Ethylene c = StateAt(T, rho);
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
            // State functions to ~1e-12; the derived properties to 1e-10, and within 1 K of Tc to 1e-8
            double tol = c.Name is "cp" or "w" or "cv" ? 1e-10 : 1e-11;
            Assert.IsTrue(worst[0][c.Name].Err < tol, $"{c.Name}: {worst[0][c.Name].Err:E2} at {worst[0][c.Name].At}");
            Assert.IsTrue(worst[1][c.Name].Err < 1e-8, $"{c.Name} near Tc: {worst[1][c.Name].Err:E2} at {worst[1][c.Name].At}");
        }
    }

    // CoolProp has no transport for ethylene: the model's viscosity and conductivity are NaN (SharpFluids reports 0), its
    // surface tension is CoolProp's (Mulero)
    [TestMethod]
    public void Transport_IsNaN_AndSurfaceTensionMatchesCoolProp()
    {
        Ethylene gas = StateAt(300, 10);
        Assert.IsTrue(double.IsNaN(gas.DynamicViscosity.PascalSecond));
        Assert.IsTrue(double.IsNaN(gas.Conductivity.WattPerMeterKelvin));
        foreach (double T in new[] { 110.0, 170.0, 250.0, 280.0 })
        {
            double expected = CoolPropFunctions.PropsSI("I", "T", T, "Q", 0, CoolPropName);
            Assert.AreEqual(expected, EthyleneModel.SurfaceTension(Temperature.FromKelvin(T)).NewtonPerMeter, 1e-12 * expected, $"sigma at {T} K");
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
            EthyleneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives ideal, out ResidualDerivatives residual);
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
        var c = new Ethylene();
        c.UpdatePXExact(Pressure.FromPascal(101325), 0);
        Assert.AreEqual(0, c.Enthalpy.JoulePerKilogram, 1e-2);
        Assert.AreEqual(0, c.Entropy.JoulePerKilogramKelvin, 1e-5);
    }

    // ------------------------------------------------------------------
    // (b) Analytic derivatives against central differences, and the isotherm path against the full evaluation
    // ------------------------------------------------------------------
    public static IEnumerable<object[]> DerivativePoints()
    {
        yield return new object[] { 220.0, 1e-2 };   // dilute gas
        yield return new object[] { 180.0, 0.01 };   // vapor
        yield return new object[] { 106.0, 3.0 };    // cold liquid near the triple point (tau 2.66)
        yield return new object[] { 220.0, 2.4 };    // liquid
        yield return new object[] { 278.0, 1.4 };    // near-critical liquid (Gaussian terms)
        yield return new object[] { 283.0, 1.02 };   // just above Tc, near the critical density
        yield return new object[] { 282.6, 0.9 };    // closer still
        yield return new object[] { 350.0, 1.5 };    // supercritical
        yield return new object[] { 450.0, 0.5 };    // hot
        yield return new object[] { 450.0, 2.8 };    // hot and dense
    }

    private static ResidualDerivatives ResidualAt(double tau, double delta)
    {
        EthyleneModel.Evaluate(delta, tau, Math.Log(tau), out _, out ResidualDerivatives r);
        return r;
    }

    private static IdealDerivatives IdealAt(double tau, double delta)
    {
        EthyleneModel.Evaluate(delta, tau, Math.Log(tau), out IdealDerivatives i, out _);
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
        var rng = new Random(1150);
        for (int i = 0; i < 20000; i++)
        {
            // tau 0.627 (450 K) .. 2.715 (104 K), log-uniform delta 1e-6 .. 3.2; every 10th tau within 2e-3 of 1 and
            // delta within 0.05 of 1
            bool critical = i % 10 == 0;
            double tau = critical ? 1 + 2e-3 * (2 * rng.NextDouble() - 1) : 0.627 + (2.715 - 0.627) * rng.NextDouble();
            double delta = critical ? 1 + 0.05 * (2 * rng.NextDouble() - 1) : Math.Exp(Math.Log(1e-6) + (Math.Log(3.2) - Math.Log(1e-6)) * rng.NextDouble());
            double lnTau = Math.Log(tau);

            EthyleneModel.Evaluate(delta, tau, lnTau, out _, out ResidualDerivatives full);
            EthyleneModel isotherm = EthyleneModel.AtTau(tau, lnTau);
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
        // The two sum the same terms in different orders
        Console.WriteLine($"max rel dev isotherm vs full: {worst:E2} at {worstAt}");
        Assert.IsTrue(worst < 1e-10, $"{worst:E2} at {worstAt}");
    }

    // ------------------------------------------------------------------
    // (c) SolveAtT against CoolProp's QT flash, from the triple point to near Tc
    // ------------------------------------------------------------------
    // Three bands: the triple point to 130 K, 130 - 270 K, and from 270 K (where the dome flattens) to 1 mK below Tc,
    // where the comparison ends. The pressure is compared beyond 4e-6 Pa.
    [TestMethod]
    public void SolveAtT_MatchesCoolProp_FromTheTriplePointToNearTc()
    {
        var ethylene = new Ethylene();
        // worst deviation of p (relative, beyond 4e-6 Pa), rhoL, rhoV (relative): [0] below 130 K, [1] 130 - 270 K,
        // [2] 270 K to 1 mK below Tc
        var worst = new double[3, 3];
        var worstAt = new string[3, 3];
        int failed = 0;

        IEnumerable<double> temperatures = Enumerable.Range(0, 300).Select(i => Ttriple + i * (270.0 - Ttriple) / 299)
            .Concat(Enumerable.Range(1, 40).Select(i => 270.0 + i * (Tc - 1e-3 - 270.0) / 40))
            .Concat(new[] { Tc - 0.1, Tc - 0.01, Tc - 3e-3, Tc - 1e-3 });
        foreach (double T in temperatures)
        {
            SaturationSolver.SatResult sat;
            try
            {
                sat = ethylene.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException)
            {
                failed++;
                continue;
            }
            double p = CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName);
            double rhoL = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName);
            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);

            int region = T < 130 ? 0 : T < 270 ? 1 : 2;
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
        string[] bands = ["triple point .. 130 K", "130 .. 270 K", "270 K .. Tc - 1 mK"];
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
        var ethylene = new Ethylene();
        double closest = double.NaN;
        double prevL = 0, prevV = double.MaxValue;
        // Down to 3 microK: 1 microK below Tc SolveAtT is at its noise floor (every fluid alike), while the tables follow
        // the dome's square-root law there
        foreach (double gap in new[] { 1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6 })
        {
            double T = Tc - gap;
            SaturationSolver.SatResult sat;
            try
            {
                sat = ethylene.SolveAtT(Temperature.FromKelvin(T));
            }
            catch (InvalidOperationException e)
            {
                Console.WriteLine($"SolveAtT fails {gap:G2} K below Tc: {e.Message}");
                break;
            }

            double rhoL = sat.RhomolarL.MolesPerCubicMeter, rhoV = sat.RhomolarV.MolesPerCubicMeter;
            Console.WriteLine($"Tc - {gap:G2} K: p={sat.Psat.Pascal:R} Pa, rhoL={rhoL:R}, rhoV={rhoV:R} mol/m3");

            // a real dome, closing monotonically toward rhoc, and on the ancillary tables (fitted to the dome as traced by
            // continuation)
            Assert.IsTrue(rhoL > RhoCrit && rhoV < RhoCrit, $"at Tc - {gap} K");
            Assert.IsTrue(rhoL < prevL || prevL == 0, $"rhoL not closing at Tc - {gap} K");
            Assert.IsTrue(rhoV > prevV || prevV == double.MaxValue, $"rhoV not closing at Tc - {gap} K");
            double tableL = EthyleneModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
            double tableV = EthyleneModel.DewDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter;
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

    // The saturation pressure near the triple point: SolveAtT and SolveAtP agree with the dome traced by continuation
    // (the pressure table) and with the EOS pressure of CoolProp's saturated vapour density
    [TestMethod]
    public void SaturationNearTheTriplePoint_IsTheVapoursPressure()
    {
        var ethylene = new Ethylene();
        foreach (double T in new[] { Ttriple, 104, 105, 106, 107.21684, 108.08753, 110, 111.28006, 115, 120 })
        {
            SaturationSolver.SatResult sat = ethylene.SolveAtT(Temperature.FromKelvin(T));
            double table = EthyleneModel.SaturationPressure(Temperature.FromKelvin(T)).Pascal;
            Assert.AreEqual(table, sat.Psat.Pascal, 2e-10 * table, $"psat at {T} K");

            double rhoV = CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName);
            double pVapour = StateAt(T, rhoV * MolarMass).Pressure.Pascal;
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-10 * pVapour, $"psat vs CoolProp's vapour at {T} K");

            // and back: SolveAtP of that pressure is T, to its pressure tolerance (2e-9 relative)
            if (T > Ttriple)
                Assert.AreEqual(T, ethylene.SolveAtP(sat.Psat).T.Kelvin, 1e-10 * T, $"SolveAtP at {T} K");
        }

        // CoolProp's tabulated triple-point pressure is on the EOS's dome (2.3e-12 below it): SolveAtP gives the triple point
        Assert.AreEqual(Ttriple, ethylene.SolveAtP(Pressure.FromPascal(Ptriple)).T.Kelvin, 1e-9);
    }

    // ------------------------------------------------------------------
    // (d) The ancillary tables (Tools/AncillaryGenerator ethylene), and the fast flashes that read them
    // ------------------------------------------------------------------
    [TestMethod]
    public void AncillaryTables_InvertAndTrackTheDome()
    {
        var ethylene = new Ethylene();
        double worstT = 0, worstP = 0, worstPCoolProp = 0, worstL = 0, worstV = 0;
        foreach (double T in Enumerable.Range(0, 300).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 299))
        {
            var t = Temperature.FromKelvin(T);
            Pressure p = EthyleneModel.SaturationPressure(t);
            worstT = Math.Max(worstT, Math.Abs(EthyleneModel.SaturationTemperature(p).Kelvin - T));
            worstP = Math.Max(worstP, Math.Abs(p.Pascal / ethylene.SolveAtT(t).Psat.Pascal - 1));
            worstPCoolProp = Math.Max(worstPCoolProp, Math.Abs(p.Pascal / CoolPropFunctions.PropsSI("P", "T", T, "Q", 0, CoolPropName) - 1));
            worstL = Math.Max(worstL, Math.Abs(EthyleneModel.BubbleDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 0, CoolPropName) - 1));
            worstV = Math.Max(worstV, Math.Abs(EthyleneModel.DewDensity(t).MolesPerCubicMeter / CoolPropFunctions.PropsSI("Dmolar", "T", T, "Q", 1, CoolPropName) - 1));
        }
        Console.WriteLine($"ancillary tables: T(p(T)) {worstT:E2} K, p vs SolveAtT {worstP:E2}, p vs CoolProp {worstPCoolProp:E2}, rhoL {worstL:E2}, rhoV {worstV:E2}");
        Assert.IsTrue(worstT < 1e-8, $"T(p(T)) {worstT:E2} K");
        Assert.IsTrue(worstP < 2e-10, $"p {worstP:E2}");
        Assert.IsTrue(worstPCoolProp < 2e-9, $"p vs CoolProp {worstPCoolProp:E2}");
        Assert.IsTrue(worstL < 3e-9, $"rhoL {worstL:E2}");
        Assert.IsTrue(worstV < 3e-9, $"rhoV {worstV:E2}");

        // Clamped outside [Ttriple, Tc], NaN through; at Tc the tables close at the EOS critical point, CoolProp 8's (p_EOS(Tc,
        // rhoc) = 5041692.175 Pa, 2.1e-5 below the 5041800 Pa the fluid file tabulates)
        Assert.AreEqual(EthyleneModel.SaturationPressure(Temperature.FromKelvin(Ttriple)).Pascal, EthyleneModel.SaturationPressure(Temperature.FromKelvin(80)).Pascal);
        Assert.AreEqual(EthyleneModel.Critical.Pressure.Pascal, EthyleneModel.SaturationPressure(Temperature.FromKelvin(330)).Pascal, 1e-6);
        Assert.AreEqual(Tc, EthyleneModel.SaturationTemperature(Pressure.FromPascal(6e6)).Kelvin);
        Assert.AreEqual(Ttriple, EthyleneModel.SaturationTemperature(Pressure.FromPascal(10)).Kelvin, 1e-9);
        Assert.IsTrue(double.IsNaN(EthyleneModel.SaturationTemperature(Pressure.FromPascal(double.NaN)).Kelvin));
        Assert.AreEqual(RhoCrit, EthyleneModel.DewDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
        Assert.AreEqual(RhoCrit, EthyleneModel.BubbleDensity(Temperature.FromKelvin(Tc)).MolesPerCubicMeter, 1e-5 * RhoCrit);
    }

    // The fast two-phase flashes (ancillary tables) against the exact ones (SolveAtT/SolveAtP), from the triple point to
    // 2 mK below Tc - the -100 .. -10 C range of a low-temperature stage included
    [TestMethod]
    public void FastTwoPhaseFlashes_MatchExact()
    {
        double[] worst = new double[2];
        string[] worstAt = ["", ""];
        IEnumerable<double> temperatures = Enumerable.Range(0, 120).Select(i => Ttriple + i * (Tc - 0.01 - Ttriple) / 119)
            .Concat(new[] { 173.15, 203.15, 233.15, 263.15, Tc - 5e-3, Tc - 2e-3 });
        foreach (double T in temperatures)
        {
            int band = Tc - T < 0.01 ? 1 : 0;
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var fast = new Ethylene();
                var exact = new Ethylene();
                fast.UpdateTX(Temperature.FromKelvin(T), q);
                exact.UpdateTXExact(Temperature.FromKelvin(T), q);
                var fastP = new Ethylene();
                var exactP = new Ethylene();
                fastP.UpdatePX(exact.Pressure, q);
                exactP.UpdatePXExact(exact.Pressure, q);
                foreach (var (f, e) in new[] { (fast, exact), (fastP, exactP) })
                {
                    // h and s relative to their scale across the dome (the liquid's h passes through 0 at the NBP)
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
