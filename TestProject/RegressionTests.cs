using EngineeringFluids.Helmholtz.Ancillary;
using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Linq;
using System.Threading.Tasks;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// Bugs found while matching SharpFluids, and the behaviour that replaced them.
[TestClass]
public class RegressionTests
{
    // UpdatePH just above Pc silently returned a wrong state: a warm-started liquid density solve converged on a
    // spurious root of the EOS's unstable loop, and the bisection then accepted a collapsed bracket without
    // checking the residual (h = 1.12 MJ/kg came back as 0.865 MJ/kg at 375.5 K).
    [TestMethod]
    public void UpdatePH_JustAboveTheCriticalPressure_FindsTheRequestedEnthalpy()
    {
        foreach (double h in new[] { 1.119620e6, 1.2e6, 1.203165e6 })
        {
            var a = new Ammonia();
            a.UpdatePH(Pressure.FromBar(121.55), Enthalpy.FromJoulePerKilogram(h));
            Assert.AreEqual(h, a.Enthalpy.JoulePerKilogram, 1e-6 * h, $"h={h}");
            Assert.IsTrue(a.Temperature.Kelvin > 405, $"T={a.Temperature.Kelvin} K is the old wrong liquid state");
        }
    }

    // A dilute gas above Tc started its PT density solve no lower than 0.15 rhoRed (the supercritical start candidates):
    // Newton ran out of its step limit and fell back to bisection, which stopped at a 1e-8 pressure residual - 5 to 20
    // times slower than any other PT state, and the pressure met only to ~1e-8 (ammonia at 416 K and 410 Pa: 8.8e-9; water at
    // 700 K and 410 Pa: 5.5e-9). Found comparing every fluid with CoolProp 8 on a fine grid.
    [TestMethod]
    public void UpdatePT_DiluteGasAboveTc_MeetsThePressure()
    {
        var fluids = new IEngineeringFluid[] { new Ammonia(), new Water(), new CarbonDioxide(), new NButane(), new IsoButane(), new NPropane(), new R134a() };
        foreach (IEngineeringFluid f in fluids)
            foreach (double p in new[] { 1.0, 10.9, 409.7, 1e3, 1e4 })
                foreach (double tOverTc in new[] { 1.0001, 1.02, 1.3, 1.7 })
                {
                    double T = tOverTc * f.CriticalTemperature.Kelvin;
                    if (T > f.LimitTemperatureMax.Kelvin)
                        continue;
                    f.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
                    Assert.AreEqual(p, f.Pressure.Pascal, 1e-13 * p, $"{f.GetType().Name} at {p} Pa, {T} K");
                }
    }

    // In two-phase, MolarInternalEnergy, Gibbsmolar and the fugacity were evaluated at the bulk state (Tsat and the mixture
    // density), a point inside the dome that describes no real state: the molar internal energy disagreed with the mass one
    // (ammonia: by up to 300 times), and CO2's fugacity was 5e225 times CoolProp's. CoolProp weights the saturated phases'
    // values by quality. Found comparing every fluid with CoolProp 8 on a fine grid. HMolarEnthalpy and MolarEntropy
    // (public, outside IEngineeringFluid) had the same bulk-state evaluation.
    [TestMethod]
    public void TwoPhase_MolarInternalEnergyGibbsAndFugacity_AreTheSaturatedPhases()
    {
        double scale = 0.01 * 8.314 * 405.56, sScale = 0.01 * 8.314; // 1 % of R Tc and of R, for values that cross zero
        foreach (double t in new[] { 220.0, 300.0, 400.0 })
            foreach (double q in new[] { 0.0, 0.3, 1.0 })
            {
                var a = new Ammonia();
                a.UpdateXTExact(q, Temperature.FromKelvin(t));
                double M = a.MolarMass.KilogramPerMole, u = a.MolarInternalEnergy.JoulePerMole, g = a.Gibbsmolar.JoulePerMole;
                double h = a.HMolarEnthalpy.JoulePerMole, s = a.MolarEntropy.JoulePerMoleKelvin;
                string at = $"T={t} K, q={q}";
                Assert.AreEqual(a.InternalEnergy.JoulePerKilogram * M, u, 1e-12 * Math.Max(Math.Abs(u), scale), at);
                Assert.AreEqual(a.Enthalpy.JoulePerKilogram * M, h, 1e-12 * Math.Max(Math.Abs(h), scale), at);
                Assert.AreEqual(a.Entropy.JoulePerKilogramKelvin * M, s, 1e-12 * Math.Max(Math.Abs(s), sScale), at);
                Assert.AreEqual(CoolPropFunctions.PropsSI("Umolar", "T", t, "Q", q, "Ammonia"), u, 1e-9 * Math.Max(Math.Abs(u), scale), at);
                Assert.AreEqual(CoolPropFunctions.PropsSI("Hmolar", "T", t, "Q", q, "Ammonia"), h, 1e-9 * Math.Max(Math.Abs(h), scale), at);
                Assert.AreEqual(CoolPropFunctions.PropsSI("Smolar", "T", t, "Q", q, "Ammonia"), s, 1e-9 * Math.Max(Math.Abs(s), sScale), at);
                Assert.AreEqual(CoolPropFunctions.PropsSI("Gmolar", "T", t, "Q", q, "Ammonia"), g, 1e-8 * Math.Max(Math.Abs(g), scale), at);

                double phi = a.FugacityCoefficient;
                Assert.IsTrue(phi > 0 && phi <= 1, $"{at}: phi={phi}");
                Assert.AreEqual(phi * a.Pressure.Pascal, a.Fugacity.Pascal, 1e-9 * a.Fugacity.Pascal, at);
            }
    }

    // A liquid a few Pa above its saturation pressure has a density (and entropy) within DomeEdgeBand of the saturated
    // liquid's, which the DT (TS) flash inside the DH and DS (HS) searches puts ON the saturation line: h jumped by ~1e-8
    // at the root itself and they threw "did not converge" - in a band of temperature for each distance from psat (water
    // 1e-4 above psat: around 332 K). Found comparing every fluid with CoolProp 8 on a fine grid.
    [TestMethod]
    public void UpdateDHAndHS_ALiquidJustAboveItsSaturationPressure_IsFound()
    {
        var cases = new (IEngineeringFluid Fluid, double Tlo, double Thi, double Above)[]
        {
            (new Water(), 331.8, 332.3, 1e-4), (new Water(), 387.6, 388.0, 1e-5), (new Water(), 290.5, 291.0, 1e-3),
            (new Ammonia(), 204.0, 204.5, 1e-4), (new Ammonia(), 239.5, 240.0, 1e-5), (new Ammonia(), 200.0, 200.5, 1e-5),
        };
        var failures = new System.Collections.Generic.List<string>();
        foreach (var (f, tlo, thi, above) in cases)
            for (double T = tlo; T <= thi; T += 0.01)
            {
                double p = f.GetSatPressure(Temperature.FromKelvin(T)).Pascal * (1 + above);
                f.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
                Density d = f.Density;
                Enthalpy h = f.Enthalpy;
                SpecificEntropy s = f.Entropy;
                foreach (string flash in new[] { "DH", "HS" })
                {
                    try
                    {
                        if (flash == "DH") f.UpdateDH(d, h); else f.UpdateHS(h, s);
                        if (Math.Abs(f.Temperature.Kelvin - T) > 1e-6 * T)
                            failures.Add($"{f.GetType().Name} {flash} at {T} K, psat x (1 + {above}): T={f.Temperature.Kelvin}");
                    }
                    catch (InvalidOperationException e)
                    {
                        failures.Add($"{f.GetType().Name} {flash} at {T} K, psat x (1 + {above}): {e.Message}");
                    }
                }
            }
        Assert.AreEqual(0, failures.Count, string.Join("\n", failures.Take(20)));
    }

    // The fast UpdatePS treats a target within 1e-3 J/kg/K of its (ancillary) dome as on it, and otherwise searches a
    // single-phase bracket that stops 0.1 mK short of the ancillary Tsat: near Tc (ds/dT 15 J/kg/K per K) a gas a few
    // 1e-5 K above saturation was in neither and it threw. It now falls back to the exact flash. Found comparing with CoolProp 8.
    [TestMethod]
    public void UpdatePS_AGasJustBelowItsSaturationPressureNearTc_IsFound()
    {
        var failures = new System.Collections.Generic.List<string>();
        var a = new Ammonia();
        for (double T = 380; T <= 400; T += 0.05)
            foreach (double below in new[] { 1e-5, 1e-6, 1e-7 })
            {
                double p = a.GetSatPressure(Temperature.FromKelvin(T)).Pascal * (1 - below);
                a.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T), Phases.Gas); // (plain PT refuses within 1e-6 of psat, as CoolProp does here)
                SpecificEntropy s = a.Entropy;
                try
                {
                    a.UpdatePS(Pressure.FromPascal(p), s);
                    // (near its dome the fast flash puts the state on its ancillary dome: s within a few 1e-3 J/kg/K)
                    if (!(Math.Abs(a.Entropy.JoulePerKilogramKelvin - s.JoulePerKilogramKelvin) <= 1e-2))
                        failures.Add($"{T} K, psat x (1 - {below}): s={a.Entropy.JoulePerKilogramKelvin} for {s.JoulePerKilogramKelvin}");
                }
                catch (InvalidOperationException e)
                {
                    failures.Add($"{T} K, psat x (1 - {below}): {e.Message}");
                }
            }
        Assert.AreEqual(0, failures.Count, string.Join("\n", failures.Take(20)));
    }

    // Every state PH/PS return must match the input: they either find it or throw, never return something else.
    [TestMethod]
    public void UpdatePHAndPS_NeverReturnAStateThatMissesTheInput()
    {
        foreach (double p in Enumerable.Range(0, 30).Select(i => 1e5 * Math.Pow(1000.0, i / 29.0)))
        {
            foreach (double h in Enumerable.Range(0, 40).Select(i => -5e4 + i * 2.2e6 / 39))
            {
                var a = new Ammonia();
                try { a.UpdatePH(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(h)); }
                catch (InvalidOperationException) { continue; }

                // Within 50 J/kg of the dome UpdatePH snaps to the saturation line by design (UpdatePHExact does not)
                Assert.AreEqual(h, a.Enthalpy.JoulePerKilogram, a.Quality is 0 or 1 ? 50.0 : 1e-6 * Math.Max(Math.Abs(h), 1), $"PH p={p} Pa h={h}");
            }
            foreach (double s in Enumerable.Range(0, 40).Select(i => -200 + i * 7800.0 / 39))
            {
                var a = new Ammonia();
                try { a.UpdatePS(Pressure.FromPascal(p), SpecificEntropy.FromJoulePerKilogramKelvin(s)); }
                catch (InvalidOperationException) { continue; }

                Assert.AreEqual(s, a.Entropy.JoulePerKilogramKelvin, a.Quality is 0 or 1 ? 1e-3 : 1e-6 * Math.Max(Math.Abs(s), 1), $"PS p={p} Pa s={s}");
            }
        }
    }

    // SharpFluids falls back to exactly LimitTemperatureMin (= the triple point) in AddPower/RemovePower; UpdatePT
    // used to fail there at every pressure because the liquid density guess skipped the triple point itself.
    [TestMethod]
    public void UpdatePT_AtTheTripleTemperature_Works()
    {
        foreach (double p in new[] { 1e4, 1e5, 1e6, 1e7, 1e8 })
        {
            var a = new Ammonia();
            a.UpdatePT(Pressure.FromPascal(p), a.LimitTemperatureMin);
            Assert.AreEqual(p, a.Pressure.Pascal, 1e-6 * p);
            Assert.IsTrue(a.Density.KilogramPerCubicMeter > 700, "liquid");
        }
    }

    // In the last ~0.3 K below Tc the saturation Newton, started from the old float ancillaries, slid onto rhoL == rhoV
    // (which also satisfies equal pressure and fugacity) or onto a nearby spurious root: from 405.24 K to 405.38 K it
    // returned rhoL/rhoV = 1.0002 where the dome is 1.378 wide, p 1.2e-4 off, and it threw from 405.4 K. The Gao dome
    // continues to Tc, and SolveAtT must now follow it all the way.
    [TestMethod]
    public void SolveAtT_FollowsTheRealDomeUpToTc()
    {
        var a = new Ammonia();
        foreach (var d in AncillaryTests.DomeReference)
        {
            var sat = a.SolveAtT(Temperature.FromKelvin(d.T));
            Assert.AreEqual(d.P, sat.Psat.Pascal, 1e-9 * d.P, $"p at {d.T} K");
            Assert.AreEqual(d.RhoL, sat.RhomolarL.MolesPerCubicMeter, 1e-7 * d.RhoL, $"rhoL at {d.T} K");
            Assert.AreEqual(d.RhoV, sat.RhomolarV.MolesPerCubicMeter, 1e-7 * d.RhoV, $"rhoV at {d.T} K");

            var byP = a.SolveAtP(Pressure.FromPascal(d.P));
            Assert.AreEqual(d.T, byP.T.Kelvin, 1e-8, $"SolveAtP at {d.T} K");
        }

        // and it never returns a trivial or spurious root, down to 10 microK below Tc
        foreach (double t in Enumerable.Range(0, 60).Select(i => 400.0 + i * (405.55999 - 400.0) / 59))
        {
            var sat = a.SolveAtT(Temperature.FromKelvin(t));
            double w = Math.Log((double)(sat.RhomolarL / sat.RhomolarV));
            double wAncillary = Math.Log((double)(AmmoniaBubbleDensity.Density(Temperature.FromKelvin(t)) / AmmoniaDewDensity.Density(Temperature.FromKelvin(t))));
            Assert.AreEqual(wAncillary, w, 1e-3 * wAncillary, $"dome width at {t} K");
        }
    }

    // The exact two-phase flashes solve the EOS, so they agree with each other to the solver tolerance
    [TestMethod]
    public void ExactTwoPhaseFlashes_AreConsistentWithEachOther()
    {
        foreach (double t in Enumerable.Range(0, 20).Select(i => 200.0 + i * (404.0 - 200.0) / 19))
        {
            var byT = new Ammonia();
            byT.UpdateTXExact(Temperature.FromKelvin(t), 0.4);

            var byP = new Ammonia();
            byP.UpdatePXExact(byT.Pressure, 0.4);
            Assert.AreEqual(t, byP.Temperature.Kelvin, 1e-8 * t, $"T at {t} K");

            var byH = new Ammonia();
            byH.UpdatePHExact(byT.Pressure, byT.Enthalpy);
            Assert.AreEqual(0.4, byH.Quality, 1e-7, $"q from PH at {t} K");

            var byD = new Ammonia();
            byD.UpdateDT(byT.Density, byT.Temperature);
            Assert.AreEqual(0.4, byD.Quality, 1e-7, $"q from DT at {t} K");
        }
    }

    [TestMethod]
    public void UpdatePXExact_AtTheCriticalPressure_GivesTheCriticalPoint()
    {
        var a = new Ammonia();
        a.UpdatePXExact(a.CriticalPressure, 1.0);
        Assert.AreEqual(Phases.CriticalPoint, a.Phase);
        Assert.AreEqual(a.CriticalTemperature.Kelvin, a.Temperature.Kelvin);
        Assert.AreEqual(233.25, a.Density.KilogramPerCubicMeter, 1e-2);
        Assert.AreEqual(1.0, a.Quality);
    }

    // Phase labels follow CoolProp: above Pc by T vs Tc, above Tc and below Pc SupercriticalGas
    [TestMethod]
    public void Phase_FollowsCoolPropsLabels()
    {
        (double p, double t, Phases expected)[] cases =
        {
            (50e5, 450, Phases.SupercriticalGas),
            (150e5, 350, Phases.SupercriticalLiquid),
            (150e5, 450, Phases.Supercritical),
            (5e5, 300, Phases.Gas),
            (50e5, 250, Phases.Liquid),
        };
        foreach (var (p, t, expected) in cases)
        {
            var a = new Ammonia();
            a.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
            Assert.AreEqual(expected, a.Phase, $"PT {p} Pa, {t} K");

            var b = new Ammonia();
            b.UpdatePHExact(Pressure.FromPascal(p), a.Enthalpy);
            Assert.AreEqual(expected, b.Phase, $"PH {p} Pa, {t} K");
        }
    }

    [TestMethod]
    public void SaturationHelpers_BehaveLikeSharpFluids()
    {
        var two = new Ammonia();
        two.UpdatePXExact(Pressure.FromBar(10), 0.3);
        Assert.AreEqual(two.Temperature.Kelvin, two.Tsat.Kelvin);
        Assert.IsTrue(two.LiquidDensity > two.Density && two.Density > two.GasDensity);

        var gas = new Ammonia();
        gas.UpdatePT(Pressure.FromBar(10), Temperature.FromKelvin(350));
        Assert.AreEqual(two.Temperature.Kelvin, gas.Tsat.Kelvin, 1e-6, "Tsat at the same pressure");
        Assert.AreEqual(gas.Density, gas.GasDensity);
        Assert.AreEqual(gas.Density, gas.LiquidDensity);

        var above = new Ammonia();
        above.UpdatePT(Pressure.FromBar(200), Temperature.FromKelvin(450));
        Assert.AreEqual(above.CriticalTemperature.Kelvin, above.Tsat.Kelvin);

        var below = new Ammonia();
        below.UpdatePT(Pressure.FromPascal(3000), Temperature.FromKelvin(250));
        Assert.IsTrue(double.IsNaN(below.Tsat.Kelvin), "no saturation state below the triple-point pressure");
    }

    // Once a state is set, many threads may read the same instance: the cache is published safely
    [TestMethod]
    public void ConcurrentReads_OfOneInstance_AllSeeTheSameValues()
    {
        for (int round = 0; round < 50; round++)
        {
            var shared = new Ammonia();
            shared.UpdatePXExact(Pressure.FromBar(5 + round), 0.4); // fresh, unread cache every round

            var reference = new Ammonia();
            reference.UpdatePXExact(Pressure.FromBar(5 + round), 0.4);
            double[] expected = Read(reference);

            var results = new double[16][];
            Parallel.For(0, results.Length, i => results[i] = Read(shared));

            foreach (double[] r in results)
                CollectionAssert.AreEqual(expected, r, $"round {round}");
        }

        static double[] Read(Ammonia a) => new[]
        {
            a.Enthalpy.SI, a.Entropy.SI, a.Cp.SI, a.Cv.SI, a.DynamicViscosity.SI, a.Conductivity.SI, a.Prandtl,
            a.SurfaceTension.SI, a.Tsat.SI, a.GasDensity.SI, a.LiquidDensity.SI, a.AlphaR_dDelta, a.Compressibility,
        };
    }
}
