using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using static TestProject.WaterParityTests;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// The fast flashes (two-phase part read from the ancillary tables) against the Exact ones (solved against the EOS)
[TestClass]
public class WaterFastVsExactTests
{
    // The ancillary tables track the EOS dome to ~1e-9 (Ammonia's: <= 7e-10 from the triple point to 10 mK below Tc,
    // measured). Until Water's tables are fitted and measured, 1e-8 leaves a margin of 10; tighten it to the measured
    // worst case once they are. In the last 10 mK below Tc (the fast flashes refuse the last 1 mK) even the exact dome is
    // ill-conditioned - Ammonia's tables are 2e-8 off there.
    private const double FastVsExactTol = 1e-8;
    private const double NearCriticalFastVsExactTol = 1e-7;
    private const double NearCriticalBand = 0.01; // K below Tc

    // Below ~300 K the exact saturation pressure is itself only resolved to ~5e-8 (floating-point noise in the liquid's
    // pressure, see WaterParityTests.StateTol), so no table can agree with it better than that
    private static double TwoPhaseTolerance(double t)
        => t < 300 ? NearTripleSaturationPressureTol : Tc - t < NearCriticalBand ? NearCriticalFastVsExactTol : FastVsExactTol;

    // In single phase both run the same search and differ only in where it starts, so they agree to the inner solvers'
    // tolerances: UpdatePT converges p to 1e-8 (two of them: 1.15e-8 seen at 100 MPa), and at 300 MPa that leaves 1e-8 of
    // noise in a liquid's h, which the outer search turns into ~5e-7 K (1.4e-7 in u seen at 278 K)
    private const double SinglePhaseFastVsExactTol = StateTol;

    // h, u and s are compared against at least 1e4 J/kg and 100 J/kg/K (cp times 2.4 K, and divided by 300 K):
    // IAPWS-95 puts them at 0 for the saturated liquid at the triple point, where the 5e-8 K that psat's noise moves Tsat
    // is 2e-4 J/kg, and cold compressed liquid has s < 0
    private const double EnergyFloor = 1e4;
    private const double EntropyFloor = 100;

    // A two-phase quality may differ by this much (the fast and exact hL differ by ~1e-9 relative, and the quality
    // follows from (h - hL) / (hV - hL)): see TwoPhaseQualityTol in WaterParityTests for what it does to the density.
    // Within NearCriticalBand of Tc the dome is a few hundred J/kg wide, and 1e-7 of h is 3e-7 of it (seen).
    private const double QualityTol = 1e-9;
    private const double NearCriticalQualityTol = 1e-5;

    private static void AssertSameState(Water exact, Water fast, string at)
    {
        double tol = exact.Quality is >= 0 and <= 1 ? TwoPhaseTolerance(exact.Temperature.Kelvin) : SinglePhaseFastVsExactTol;
        void Rel(string name, double e, double f, double floor)
            => Assert.IsTrue(Math.Abs(f - e) <= tol * Math.Max(Math.Abs(e), floor),
                string.Create(CultureInfo.InvariantCulture, $"{name} at {at}: exact {e:R}, fast {f:R} (rel {Math.Abs(f - e) / Math.Max(Math.Abs(e), floor):E2}, tol {tol:E0})"));

        Rel("T", exact.Temperature.Kelvin, fast.Temperature.Kelvin, 1);
        Rel("p", exact.Pressure.Pascal, fast.Pressure.Pascal, 1);
        Rel("h", exact.Enthalpy.JoulePerKilogram, fast.Enthalpy.JoulePerKilogram, EnergyFloor);
        Rel("s", exact.Entropy.JoulePerKilogramKelvin, fast.Entropy.JoulePerKilogramKelvin, EntropyFloor);
        Rel("u", exact.InternalEnergy.JoulePerKilogram, fast.InternalEnergy.JoulePerKilogram, EnergyFloor);
        Assert.AreEqual(exact.Phase, fast.Phase, "phase at " + at);

        if (exact.Quality is >= 0 and <= 1)
        {
            double qualityTol = Tc - exact.Temperature.Kelvin < NearCriticalBand ? NearCriticalQualityTol : QualityTol;
            Assert.AreEqual(exact.Quality, fast.Quality, qualityTol, "quality at " + at);
            Rel("rhoL", exact.LiquidDensity.KilogramPerCubicMeter, fast.LiquidDensity.KilogramPerCubicMeter, 1e-3);
            Rel("rhoV", exact.GasDensity.KilogramPerCubicMeter, fast.GasDensity.KilogramPerCubicMeter, 1e-3);
            // the mixture density through its specific volume, allowing the quality difference
            double vL = 1 / exact.LiquidDensity.KilogramPerCubicMeter, vV = 1 / exact.GasDensity.KilogramPerCubicMeter;
            double ve = 1 / exact.Density.KilogramPerCubicMeter, vf = 1 / fast.Density.KilogramPerCubicMeter;
            Assert.IsTrue(Math.Abs(vf - ve) <= tol * ve + qualityTol * (vV - vL), $"density at {at}: exact {exact.Density.KilogramPerCubicMeter:R}, fast {fast.Density.KilogramPerCubicMeter:R}");
        }
        else
        {
            Assert.AreEqual(-1.0, fast.Quality, "quality at " + at);
            Rel("rho", exact.Density.KilogramPerCubicMeter, fast.Density.KilogramPerCubicMeter, 1e-3);
        }
    }

    // From the triple point to 3.7 mK below Tc
    private static readonly double[] Pressures = new[] { Ptriple }.Concat(SaturationPressures).ToArray();
    private static readonly double[] Temperatures = Enumerable.Range(0, 40).Select(i => 273.16 + i * (647.0923 - 273.16) / 39).ToArray();
    private static readonly double[] Qualities = { 0.0, 0.5, 1.0 };

    [TestMethod]
    public void UpdatePX_MatchesUpdatePXExact()
    {
        foreach (double p in Pressures)
            foreach (double q in Qualities)
            {
                var exact = new Water();
                exact.UpdatePXExact(Pressure.FromPascal(p), q);
                var fast = new Water();
                fast.UpdatePX(Pressure.FromPascal(p), q);
                AssertSameState(exact, fast, $"p={p:G9} Pa, q={q}");
            }
    }

    [TestMethod]
    public void UpdateTX_MatchesUpdateTXExact()
    {
        foreach (double t in Temperatures)
            foreach (double q in Qualities)
            {
                var exact = new Water();
                exact.UpdateTXExact(Temperature.FromKelvin(t), q);
                var fast = new Water();
                fast.UpdateTX(Temperature.FromKelvin(t), q);
                AssertSameState(exact, fast, $"T={t:G9} K, q={q}");

                var xt = new Water();
                xt.UpdateXT(q, Temperature.FromKelvin(t));
                Assert.AreEqual(fast.Density.KilogramPerCubicMeter, xt.Density.KilogramPerCubicMeter, $"UpdateXT at T={t}, q={q}");
            }
    }

    // The inputs: Water's own states - single phase on the parity grid (away from the dome, where the fast flashes snap
    // a target within 50 J/kg of it onto the saturation line by design, and inside the EOS's limits, which the
    // RangeEdge parity cases cover), two-phase on the saturation pressures
    private static IEnumerable<(Water state, string at)> PhStates()
    {
        foreach (double p in GridPressures.Where(p => p < 1e9))
        {
            double tsat = p < Pc ? new Water().GetSatTemperature(Pressure.FromPascal(p)).Kelvin : double.NaN;
            foreach (double t in GridTemperatures.Where(t => t > 273.16 && t < 2000))
            {
                if (Math.Abs(t - tsat) < 0.5)
                    continue;
                var w = new Water();
                w.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
                yield return (w, $"PT p={p:G9} Pa, T={t} K");
            }
        }
        foreach (double p in SaturationPressures)
            foreach (double q in Qualities)
            {
                var w = new Water();
                w.UpdatePXExact(Pressure.FromPascal(p), q);
                yield return (w, $"PX p={p:G9} Pa, q={q}");
            }
    }

    [TestMethod]
    public void UpdatePH_MatchesUpdatePHExact()
    {
        int n = 0;
        foreach (var (state, at) in PhStates())
        {
            var exact = new Water();
            exact.UpdatePHExact(state.Pressure, state.Enthalpy);
            var fast = new Water();
            fast.UpdatePH(state.Pressure, state.Enthalpy);
            AssertSameState(exact, fast, at);
            n++;
        }
        Assert.IsTrue(n > 450, $"only {n} states");
    }

    [TestMethod]
    public void UpdatePS_MatchesUpdatePSExact()
    {
        int n = 0;
        foreach (var (state, at) in PhStates())
        {
            var exact = new Water();
            exact.UpdatePSExact(state.Pressure, state.Entropy);
            var fast = new Water();
            fast.UpdatePS(state.Pressure, state.Entropy);
            AssertSameState(exact, fast, at);
            n++;
        }
        Assert.IsTrue(n > 450, $"only {n} states");
    }
}

// Liquid water is densest at 3.98 C (at 1 atm). Below that it expands on cooling, which no other fluid in this library
// does, and which gives some flashes two answers:
//  - DP: an isochore through the band has its lowest pressure at the temperature of maximum density, so (rho, p) has a
//    cold root below it and a warm root above. CoolProp's DP flash starts at Tsat(p) and walks down: it returns the warm
//    root, and fails where the two merge (and where p is below the minimum).
//  - TS: below the maximum the liquid's entropy RISES with pressure, so a compressed liquid's entropy is also that of a
//    two-phase state at the same T with a tiny quality. CoolProp's TS flash checks the dome first and returns the
//    two-phase state.
//  - HS: CoolProp 6.4's HS flash failed or missed the input for most liquid states below ~450 K; CoolProp 8's finds all
//    of them in this band, Water's 87 of 143 (see WaterParityTests.UpdateHS_ColdLiquid_CoolProp8FindsTheStateWaterMisses).
// Water must give CoolProp's answers where CoolProp has one.
[TestClass]
public class WaterDensityMaximumTests
{
    private const double RootTol = 1e-6; // K

    public static IEnumerable<object[]> DensityMaximumPressures()
        => new[] { 2e3, 5e3, 1e5, 2e5, 5e5, 1e6, 1e7 }.Select(p => new object[] { p });

    // (rho, p) of liquid states between 0 and 10 C: CoolProp's DP gives the warm root (e.g. 273.16 K at 1 bar has
    // rho = 999.8431 kg/m3, which CoolProp maps to 281.269 K) - or fails right at the maximum, where the roots merge
    [DataTestMethod]
    [DynamicData(nameof(DensityMaximumPressures), DynamicDataSourceType.Method)]
    public void UpdateDP_NearTheDensityMaximum_GivesTheSameRootAsCoolProp(double p)
    {
        double[] temperatures = { 273.16, 274.15, 275.15, 276.15, 277.15, 278.15, 279.15, 281.15, 283.15 };
        var cases = temperatures.Select(t =>
        {
            Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot dp = RunSharpFluids(f => f.UpdateDP(EngineeringUnits.Density.FromKilogramPerCubicMeter(pt.D), EngineeringUnits.Pressure.FromPascal(p)));
            return (t, pt, dp);
        }).ToList();

        var problems = new List<string>();
        foreach (var (t, pt, dp) in cases)
        {
            Snapshot ef = RunWater(w => w.UpdateDP(Density.FromKilogramPerCubicMeter(pt.D), Pressure.FromPascal(p)));
            string at = string.Create(CultureInfo.InvariantCulture, $"rho={pt.D:R} kg/m3 (liquid at {t} K), p={p} Pa");
            if (dp.Failed)
            {
                // At the merged root CoolProp has no answer; Water may fail too, or find a state that has these inputs
                if (!ef.Failed && !(Math.Abs(ef.D / pt.D - 1) <= 1e-9 && Math.Abs(ef.P / p - 1) <= 1e-6))
                    problems.Add($"{at}: CoolProp failed, Water gave a state off the inputs: {ef}");
                continue;
            }
            if (ef.Failed)
                problems.Add($"{at}: CoolProp gives T={dp.T:R} K (q={dp.Q}), Water failed: {ef.Error}");
            else if (!(Math.Abs(ef.T - dp.T) <= RootTol) || !(Math.Abs(ef.D / dp.D - 1) <= StateTol))
                problems.Add($"{at}: CoolProp gives T={dp.T:R} K (q={dp.Q}), Water T={ef.T:R} K (q={ef.Q})");
        }
        Assert.AreEqual(0, problems.Count, string.Join("\n", problems));
    }

    // (rho kg/m3, p Pa) -> CoolProp's T, or NaN where CoolProp has no state (no liquid at that p is that dense)
    [DataTestMethod]
    [DataRow(999.9, 101325.0, 280.241225804906)]
    [DataRow(999.97, 101325.0, 277.913026852555)]
    [DataRow(1000.0, 2e5, 278.848073284468)]
    [DataRow(1000.0, 3e5, 280.166236738353)]
    [DataRow(1000.05, 3e5, 278.808843986229)]
    [DataRow(1000.1, 5e5, 280.104237936293)]
    [DataRow(1000.0, 101325.0, double.NaN)]
    [DataRow(1000.1, 3e5, double.NaN)]
    public void UpdateDP_DenserThanTheTriplePointLiquid_GivesCoolPropsWarmRoot(double rho, double p, double expectedT)
    {
        if (double.IsNaN(expectedT))
        {
            Assert.ThrowsException<InvalidOperationException>(() => new Water().UpdateDP(Density.FromKilogramPerCubicMeter(rho), Pressure.FromPascal(p)));
            return;
        }
        var w = new Water();
        w.UpdateDP(Density.FromKilogramPerCubicMeter(rho), Pressure.FromPascal(p));
        Assert.AreEqual(expectedT, w.Temperature.Kelvin, RootTol);
        Assert.AreEqual(Phases.Liquid, w.Phase);
        Assert.AreEqual(p, w.Pressure.Pascal, 1e-8 * p);
    }

    // Below the maximum, CoolProp's TS answer for a compressed liquid's (T, s) is the two-phase state at T with a tiny
    // quality (e.g. q = 5.3e-6 for 274.15 K, 10 bar); Water's TS checks the dome first too
    [TestMethod]
    public void UpdateTS_BelowTheDensityMaximum_IsTwoPhaseLikeCoolProp()
    {
        (double t, double p)[] liquids = { (273.16, 1e5), (274.15, 1e6), (275.15, 1e7) };
        var cases = liquids.Select(l =>
        {
            Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(l.p), EngineeringUnits.Temperature.FromKelvins(l.t)));
            Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(l.t), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
            Assert.AreEqual((int)Phases.Twophase, ts.Phase, $"CoolProp at {l}");
            Assert.IsTrue(ts.Q is > 0 and < 1e-4, $"CoolProp q at {l}: {ts.Q}");
            return (l, pt, ts);
        }).ToList();

        foreach (var (l, pt, ts) in cases)
        {
            var w = new Water();
            w.UpdateTS(Temperature.FromKelvin(l.t), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S));
            Assert.AreEqual(Phases.Twophase, w.Phase, $"at {l}");
            Assert.AreEqual(ts.Q, w.Quality, 1e-6 * ts.Q, $"quality at {l}");
            Assert.AreEqual(ts.P, w.Pressure.Pascal, StateTol * ts.P, $"pressure at {l}");
            Assert.AreEqual(ts.D, w.Density.KilogramPerCubicMeter, StateTol * ts.D, $"density at {l}");
        }
    }

    // The 1 atm isobar peaks where CoolProp's does (3.98 C), at the same density
    [TestMethod]
    public void UpdatePT_TheDensityMaximumAt1Atm_IsWhereCoolPropHasIt()
    {
        double[] temperatures = Enumerable.Range(0, 301).Select(i => 275.65 + 0.01 * i).ToArray();
        double[] expected = temperatures.Select(t => RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(101325), EngineeringUnits.Temperature.FromKelvins(t))).D).ToArray();
        int iMax = Array.IndexOf(expected, expected.Max());
        Assert.AreEqual(277.13, temperatures[iMax], 0.011, "CoolProp's maximum");

        double[] actual = temperatures.Select(t =>
        {
            var w = new Water();
            w.UpdatePT(Pressure.FromPascal(101325), Temperature.FromKelvin(t));
            return w.Density.KilogramPerCubicMeter;
        }).ToArray();
        Assert.AreEqual(iMax, Array.IndexOf(actual, actual.Max()), "where the maximum is");
        for (int i = 0; i < temperatures.Length; i++)
            Assert.AreEqual(expected[i], actual[i], 1e-10 * expected[i], $"density at {temperatures[i]} K");
    }

    // Where the HS flash is not compared with CoolProp (liquid below 450 K, see WaterParityTests), Water's HS must
    // reproduce the state the inputs came from. For a liquid, (h, s) fixes the pressure only through dh = v dp along the
    // isentrope, so the pressure can only be as good as the enthalpy: UpdateHS converges h to 1e-9 relative.
    private const double HsEnthalpyTol = 1e-9;

    [TestMethod]
    public void UpdateHS_LiquidBelow450K_ReproducesTheReferenceState()
    {
        List<State> states = States.Value.Where(s => s.Region is Regions.Liquid or Regions.CompressedLiquid && s.T < 450).ToList();
        Assert.IsTrue(states.Count > 40, $"only {states.Count} states");

        var problems = new List<string>();
        foreach (State s in states)
        {
            Snapshot w = RunWater(w => w.UpdateHS(Enthalpy.FromJoulePerKilogram(s.H), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)));
            if (w.Failed)
                problems.Add($"{s}: {w.Error}");
            else if (!ReproducesReferenceState(w with { P = s.P }, s) || w.Q != -1
                || !(Math.Abs(w.P - s.P) <= StateTol * s.P + HsEnthalpyTol * Math.Max(Math.Abs(s.H), 1) * s.D))
                problems.Add($"{s}: Water gave {w}");
        }
        Assert.AreEqual(0, problems.Count, $"{problems.Count} of {states.Count} states missed:\n" + string.Join("\n", problems));
    }

    // Between 0 and 10 C neither CoolProp nor (by construction) a TS-based HS flash reliably finds the liquid: there the
    // TS flash at the right T answers with the two-phase state (see above). Water may fail, but must never return a state
    // that misses the input.
    [TestMethod]
    public void UpdateHS_ColdLiquid_FindsTheStateOrFails()
    {
        var problems = new List<string>();
        int found = 0, failed = 0;
        foreach (State s in States.Value.Where(s => s.Region == Regions.ColdLiquid))
        {
            Snapshot w = RunWater(w => w.UpdateHS(Enthalpy.FromJoulePerKilogram(s.H), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)));
            if (w.Failed)
                failed++;
            else if (Math.Abs(w.H - s.H) <= StateTol * Math.Max(Math.Abs(s.H), 1e3) && Math.Abs(w.S - s.S) <= StateTol * Math.Max(Math.Abs(s.S), 10) && w.P > 0)
                found++;
            else
                problems.Add($"{s}: Water gave {w}");
        }
        Console.WriteLine($"UpdateHS in the density-maximum band: {found} found, {failed} failed");
        Assert.AreEqual(0, problems.Count, string.Join("\n", problems));
    }
}

// The water PlantSolver actually uses: the brine side of every heat exchanger, liquid between 0 and 100 C at a few bar,
// set by UpdatePT and UpdatePH and read for Density, Enthalpy, Cp, Conductivity, DynamicViscosity, Prandtl, Phase and Tsat;
// plus GetSatPressure for the static pressure that keeps a coolant from boiling at a wall temperature. Through
// SharpFluids' EngineeringFluids hook UpdatePH would go to UpdatePHExact; the fast UpdatePH is checked as well.
[TestClass]
public class WaterPlantSolverRangeTests
{
    public static IEnumerable<object[]> BrinePressures() => new[] { 1e5, 2e5, 3e5, 5e5, 1e6 }.Select(p => new object[] { p });

    [DataTestMethod]
    [DynamicData(nameof(BrinePressures), DynamicDataSourceType.Method)]
    public void UpdatePTAndUpdatePH_InTheBrineRange_MatchSharpFluids(double p)
    {
        double[] temperatures = new[] { 273.16 }.Concat(Enumerable.Range(1, 20).Select(i => 273.15 + 5.0 * i)).ToArray();
        var oracle = new List<(double t, Snapshot sf)>();
        foreach (double t in temperatures)
        {
            Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t)));
            Assert.IsFalse(sf.Failed, $"SharpFluids PT at {p} Pa, {t} K");
            if (sf.T < sf.Tsat - 1) // liquid only, as PlantSolver's brine
                oracle.Add((t, sf));
        }
        Assert.IsTrue(oracle.Count >= 15, $"only {oracle.Count} liquid states at {p} Pa");

        foreach (var (t, sf) in oracle)
        {
            string at = $"p={p} Pa, T={t} K";
            Snapshot pt = RunWater(w => w.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t)));
            Snapshot phExact = RunWater(w => w.UpdatePHExact(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(sf.H)));
            Snapshot phFast = RunWater(w => w.UpdatePH(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(sf.H)));
            foreach (var (name, ef) in new[] { ("UpdatePT", pt), ("UpdatePHExact", phExact), ("UpdatePH", phFast) })
            {
                string where = $"{name} at {at}";
                Assert.IsFalse(ef.Failed, $"{where}: {ef.Error}");
                Assert.AreEqual((Phases)sf.Phase, (Phases)ef.Phase, "phase, " + where);
                Assert.AreEqual(-1.0, ef.Q, "quality, " + where);
                AssertRel(sf.T, ef.T, StateTol, "T", where);
                AssertRel(sf.D, ef.D, StateTol, "density", where);
                AssertRel(sf.H, ef.H, StateTol, "enthalpy", where, 1e3);
                AssertRel(sf.S, ef.S, StateTol, "entropy", where, 10);
                AssertRel(sf.Cp, ef.Cp, PropertyTol, "Cp", where);
                AssertRel(sf.Cv, ef.Cv, PropertyTol, "Cv", where);
                AssertRel(sf.W, ef.W, PropertyTol, "sound speed", where);
                AssertRel(sf.Mu, ef.Mu, PropertyTol, "viscosity", where);
                AssertRel(sf.K, ef.K, PropertyTol, "conductivity", where);
                AssertRel(sf.Pr, ef.Pr, PropertyTol, "Prandtl", where);
                AssertRel(sf.Tsat, ef.Tsat, StateTol, "Tsat", where);
            }
        }
    }

    private static void AssertRel(double expected, double actual, double tol, string name, string where, double floor = 0)
        => Assert.IsTrue(Math.Abs(actual - expected) <= tol * Math.Max(Math.Abs(expected), floor),
            string.Create(CultureInfo.InvariantCulture, $"{name}, {where}: SharpFluids {expected:R}, Water {actual:R}"));

    // The static pressure that keeps water from boiling at a wall temperature (PlantSolver's NeedStaticPressure)
    [TestMethod]
    public void GetSatPressure_AtWallTemperatures_MatchesSharpFluids()
    {
        double[] walls = Enumerable.Range(0, 31).Select(i => 273.16 + 5.0 * i).ToArray();
        var f = new Fluid(FluidList.Water);
        double[] expected = walls.Select(t => f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal).ToArray();

        var w = new Water();
        for (int i = 0; i < walls.Length; i++)
            Assert.AreEqual(expected[i], w.GetSatPressure(Temperature.FromKelvin(walls[i])).Pascal, SaturationPressureTol(walls[i]) * expected[i], $"psat at {walls[i]} K");
    }
}

// Picking water by name, the way code that chooses its fluid at runtime does
[TestClass]
public class WaterFactoryTests
{
    [DataTestMethod]
    [DataRow("Water")]
    [DataRow("water")]
    [DataRow("WATER")]
    [DataRow(" H2O ")]
    [DataRow("h2o")]
    [DataRow("R718")]
    [DataRow("r718")]
    public void Create_ByAnyOfWatersNames_GivesWater(string name)
    {
        IEngineeringFluid fluid = EngineeringFluid.Create(name);
        Assert.IsInstanceOfType(fluid, typeof(Water));
        Assert.IsTrue(EngineeringFluid.IsSupported(name));
        Assert.IsTrue(EngineeringFluid.TryCreate(name, out IEngineeringFluid? tried));
        Assert.IsInstanceOfType(tried, typeof(Water));
        Assert.AreNotSame(fluid, EngineeringFluid.Create(name), "every call gives a new state");
    }

    [DataTestMethod]
    [DataRow("Ammonia")]
    [DataRow("R717")]
    [DataRow("NH3")]
    public void Create_Ammonia_StillGivesAmmonia(string name)
    {
        IEngineeringFluid fluid = EngineeringFluid.Create(name);
        Assert.IsInstanceOfType(fluid, typeof(Ammonia));
        Assert.AreEqual(405.55999997326353, fluid.CriticalTemperature.Kelvin); // CoolProp 8's, on the EOS (6.4 tabulated 405.56 K)
    }

    [TestMethod]
    public void Create_UnknownName_Throws()
    {
        Assert.IsFalse(EngineeringFluid.TryCreate("Steam", out _));
        Assert.IsFalse(EngineeringFluid.TryCreate(null, out _));
        Assert.IsFalse(EngineeringFluid.IsSupported("R1234yf"));
        Assert.ThrowsException<ArgumentException>(() => EngineeringFluid.Create("HeavyWater"));
    }

    [TestMethod]
    public void Names_ListWater()
    {
        CollectionAssert.IsSubsetOf(new[] { "Water", "R718", "H2O" }, EngineeringFluid.Names.ToArray());
        foreach (string name in EngineeringFluid.Names)
            Assert.IsTrue(EngineeringFluid.IsSupported(name), name);
    }

    // The constants need no EOS evaluation, and are CoolProp 8's (Water.json, IAPWS-95; the critical point located on the
    // EOS, 1.3e-11 K and 2.2e-6 Pa below the tabulated 647.096 K and 22064000 Pa)
    [TestMethod]
    public void Constants_ThroughTheInterface_AreWaters()
    {
        IEngineeringFluid w = EngineeringFluid.Create("Water");
        Assert.AreEqual(647.0959999999873, w.CriticalTemperature.Kelvin);
        Assert.AreEqual(22063999.999997754, w.CriticalPressure.Pascal);
        Assert.AreEqual(0.018015268, w.MolarMass.KilogramPerMole);
        Assert.AreEqual(273.16, w.LimitTemperatureMin.Kelvin);
        Assert.AreEqual(273.16, w.T_freeze.Kelvin);
        Assert.AreEqual(2000.0, w.LimitTemperatureMax.Kelvin);
        Assert.AreEqual(611.6548008968684, w.LimitPressureMin.Pascal);
        Assert.AreEqual(1e9, w.LimitPressureMax.Pascal);
    }

    // Through the interface every update and property is the concrete class's
    [TestMethod]
    public void Updates_ThroughTheInterface_GiveTheConcreteClassesState()
    {
        IEngineeringFluid viaInterface = EngineeringFluid.Create("H2O");
        viaInterface.UpdatePT(Pressure.FromPascal(101325), Temperature.FromKelvin(293.15));
        var concrete = new Water();
        concrete.UpdatePT(Pressure.FromPascal(101325), Temperature.FromKelvin(293.15));

        Assert.AreEqual(concrete.Density.KilogramPerCubicMeter, viaInterface.Density.KilogramPerCubicMeter);
        Assert.AreEqual(concrete.Enthalpy.JoulePerKilogram, viaInterface.Enthalpy.JoulePerKilogram);
        Assert.AreEqual(concrete.Cp.JoulePerKilogramKelvin, viaInterface.Cp.JoulePerKilogramKelvin);
        Assert.AreEqual(concrete.DynamicViscosity.PascalSecond, viaInterface.DynamicViscosity.PascalSecond);
        Assert.AreEqual(concrete.Conductivity.WattPerMeterKelvin, viaInterface.Conductivity.WattPerMeterKelvin);
        Assert.AreEqual(concrete.Tsat.Kelvin, viaInterface.Tsat.Kelvin);
        Assert.AreEqual(Phases.Liquid, viaInterface.Phase);
        // CoolProp 6.4.2dev: 998.2071504679284 kg/m3 (see WaterReferenceValueTests)
        Assert.AreEqual(998.2071504679284, viaInterface.Density.KilogramPerCubicMeter, 2e-8 * 998.2);

        viaInterface.UpdatePXExact(Pressure.FromBar(1), 0.25);
        Assert.AreEqual(Phases.Twophase, viaInterface.Phase);
        Assert.AreEqual(0.25, viaInterface.Quality);
    }
}
