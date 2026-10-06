using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// Isobutane (R600a; Buecker-Wagner, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has the refrigeration states PlantSolver models (R600a is one of its refrigerants):
//  - Refrigeration: two-phase at -40 .. +60 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - evaporator and condenser states
//    (UpdatePX, UpdateXT, UpdatePH);
//  - Superheated: vapor 5 - 40 K above evaporating temperatures of -40 .. +10 C, and compressor discharge 10 - 50 K above
//    condensing temperatures of 20 .. 60 C;
//  - Subcooled: liquid 2 - 10 K below condensing temperatures of 20 .. 60 C.
//
// Isobutane's own SharpFluids/CoolProp behaviour, each pinned by a Known* test below:
//  - Near the triple point (113.73 K, 0.0229 Pa) the saturation pressure CoolProp 8 reports - its superancillary's -
//    is off the pressure the EOS gives its own (right) saturated densities: 1.3e-6 at the triple point, 2.7e-7 at
//    120 K, 9e-10 at 150 K. So the two-phase reference states, and the GetSat*/Tsat comparisons, start at 150 K (25 Pa).
//  - In dilute gas (1 Pa) CoolProp's TS flash leaves the pressure 3.3e-6 off: not compared there.
//  - Not a defect, but no comparison either (as for n-butane): (h, s) on or near the saturated liquid below 1 kPa fix
//    the temperature only to dh / (v dpsat/dT) - at 203 Pa (167.24 K) 1.7e-5 J/kg / (1.45e-3 m3/kg x 21 Pa/K) = 6e-4 K.
//    Both systems meet h and s to 1e-9, at states up to 6e-10 apart in quality - which with vV/vL = 8e4 is 1e-5 to 6e-5
//    in density. HS is not compared on liquid-like states below 1 kPa (Excluded).
//  - CoolProp's PT flash rejects liquid below the melting line (polynomial_in_Tr, 113.73 K at the triple point, 115.25 K
//    at Pc, 125.4 K at 35 MPa - CoolProp 8 checks it above Pc too); IsoButane does the same (the generic MeltingLine with
//    the UpdatePT check).
// What CoolProp 6.4 did and 8 no longer does: it stated Tc as 407.817 K, 7 mK above the EOS's own critical point (its
// reducing state, 407.81 K), and read two-phase states off critical-region splines from 407.7518 K up (QT), or found the
// trivial root within ~10 Pa of pc (PQ); its TS and HS flashes both left a dilute gas's pressure 3e-6 off; its
// saturation pressure near the triple point was the liquid's, 3e-5 off. CoolProp 8 locates the critical point on the
// EOS and solves the dome with superancillaries up to it - see the *_MatchesCoolProp tests below.
[TestClass]
public sealed class IsoButaneParityTests : FluidParityTests<IsoButaneParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: the critical point located on the EOS (407.8100000000046 K,
    // 3629000.017 Pa: the EOS's reducing state; 6.4 stated 407.817 K and 3629000 Pa), the triple point
    private static readonly double Tc = IsoButaneModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = IsoButaneModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = IsoButaneModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = IsoButaneModel.TripleLiquid.Pressure.Pascal;
    private static readonly double RhoCritMolar = IsoButaneModel.Critical.MolarDensity.MolesPerCubicMeter;
    private const double MolarMass = 0.0581222;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "IsoButane",
        SharpFluids = FluidList.R600a,
        Create = () => new IsoButane(),
        Names = ["IsoButane", "R600a", "ISOBUTAN"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = RhoCritMolar * MolarMass, // 225.5 kg/m3
        Tmax = 575,
        Pmax = 3.5e7,
        MolarMass = MolarMass,

        // 113.735 K is 5 mK above the triple point (RangeEdge); liquid there exists only up to ~12 kPa (the melting line)
        GridTemperatures =
        [
            113.735, 115.5, 120, 130, 150, 175, 200, 225, 233.15, 250, 261.4, 273.15, 290, 300, 313.15, 333.15, 350, 370,
            390, 400, 405, 407, 408.5, 410, 420, 450, 500, 550, 575,
        ],
        GridPressures = [0.05, 1, 30, 1e3, 1e4, 5e4, 1e5, 2e5, 5e5, 1e6, 2e6, 3e6, 3.5e6, 3.6e6, 3.7e6, 4e6, 5e6, 1e7, 2e7, 3.5e7],

        // From 25 Pa (150 K) to 3.6289 MPa, 0.25 mK below Tc
        SaturationPressures = Enumerable.Range(0, 18).Select(i => Math.Exp(Math.Log(25.0) + i * (Math.Log(3.6e6) - Math.Log(25.0)) / 17))
            .Concat([3.62e6, 3.625e6, 3.628e6, 3.6285e6, 3.6289e6]).ToArray(),
        SaturationTemperatures = [150, 175, 200, 233.15, 261.4, 273.15, 300, 333.15, 350, 375, 400, 405, 407, 407.5, 407.7, 407.75, 407.8],

        ExtraStates = RefrigerationStates().ToArray(),

        // CoolProp's saturation pressure is a reference from 150 K (25 Pa) on (see the Known* tests below)
        SaturationCheckTmin = 150,
        SaturationCheckPmin = 25,

        Excluded = (flash, s) =>
            // Liquid at 1 Pa and below (113.7 - 130 K, 0.01 - 1 Pa above its saturation pressure) is denser than the
            // saturated liquid by less than DomeEdgeBand (1e-9 - for this liquid ~1.5 Pa of pressure), and its entropy is
            // within the band of the saturated liquid's: the (T, rho) and (T, s) flashes put it on the saturation line
            // (PT, PH, PS and DP reproduce it)
            (flash is "DT" or "DH" or "DS" or "TS" or "HS" && s.LiquidLike && !s.TwoPhase && s.P < 10)
            // Gas at 1 Pa and below: CoolProp's TS flash leaves its pressure 3.3e-6 off
            // (KnownSharpFluidsBehaviour_IsoButane_IsentropicFlashesOfDiluteGas)
            || (flash is "TS" && !s.TwoPhase && s.P < 10)
            // (h, s) on or near the low-pressure saturated liquid do not fix the state (see the header)
            || (flash is "HS" && s.LiquidLike && s.P < 1e3),
    };

    // CoolProp's saturation pressure at T (K), for the single-phase refrigeration states
    private static double Psat(double t) => CoolPropFunctions.PropsSI("P", "T", t, "Q", 0, "IsoButane");

    private static IEnumerable<ExtraState> RefrigerationStates()
    {
        for (int celsius = -40; celsius <= 60; celsius += 5)
            foreach (double q in new[] { 0.0, 0.25, 0.5, 0.75, 1.0 })
                yield return ExtraState.QT("Refrigeration", q, celsius + 273.15);

        // Evaporator outlet / suction gas
        for (int celsius = -40; celsius <= 10; celsius += 10)
            foreach (double superheat in new[] { 5.0, 10, 20, 40 })
                yield return ExtraState.PT("Superheated", Psat(celsius + 273.15), celsius + 273.15 + superheat);

        // Condensers: compressor discharge and subcooled liquid
        for (int celsius = 20; celsius <= 60; celsius += 10)
        {
            double p = Psat(celsius + 273.15);
            foreach (double superheat in new[] { 10.0, 30, 50 })
                yield return ExtraState.PT("Superheated", p, celsius + 273.15 + superheat);
            foreach (double subcooling in new[] { 2.0, 5, 10 })
                yield return ExtraState.PT("Subcooled", p, celsius + 273.15 - subcooling);
        }
    }

    // ------------------------------------------------------------------
    // Isobutane's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp's PT flash checks liquid against the melting line from the triple-point pressure up (1 mK tolerance) -
    // CoolProp 8 above the critical pressure too, 6.4 did not; IsoButane does the same
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1.0, 1e3, 1e5, 1e6, 3e6, 3.6e6, 4e6, 1e7, 3.5e7 })
        {
            double tm = IsoButaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple && tm < 125.5, $"Tm({p} Pa) = {tm} K");
            // CoolProp accepts T >= Tm - 1 mK
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN below p_triple, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(IsoButaneModel.MeltingTemperature(Pressure.FromPascal(0.02)).Kelvin));
    }

    // CoolProp 8 states the EOS's own critical point as Tc: 407.8100000000046 K, its reducing temperature to rounding, at
    // 3629000.017 Pa and the reducing density - where the isotherms stop having a loop. (CoolProp 6.4 stated 407.817 K, and
    // between the two read "two-phase" states off its critical-region splines, with a saturation pressure above Pc.)
    // Above Tc neither has a saturation state, and both give Pc as the saturation pressure there.
    [TestMethod]
    public void CriticalPoint_IsTheEosOwn_MatchesCoolProp()
    {
        Assert.AreEqual(407.81, Tc, 1e-11);
        double rhoc = RhoCritMolar * MolarMass;
        Assert.AreEqual(Pc, new IsoButane { Temperature = Temperature.FromKelvin(Tc), Density = Density.FromKilogramPerCubicMeter(rhoc) }.Pressure.Pascal, 1e-6);

        // 2 mK above Tc, the isotherm rises monotonically through the critical density
        double previous = 0;
        for (int i = 0; i <= 200; i++)
        {
            double p = new IsoButane { Temperature = Temperature.FromKelvin(Tc + 2e-3), Density = Density.FromKilogramPerCubicMeter(rhoc * (0.8 + 0.4 * i / 200)) }.Pressure.Pascal;
            Assert.IsTrue(p > previous, $"p not rising at rho = {rhoc * (0.8 + 0.4 * i / 200)} kg/m3");
            previous = p;
        }

        Assert.IsTrue(RunSharpFluids(f => f.UpdateXT(0.5, EngineeringUnits.Temperature.FromKelvins(407.812))).Failed);
        Assert.IsTrue(RunEngineeringFluids(e => e.UpdateXTExact(0.5, Temperature.FromKelvin(407.812))).Failed);
        Assert.IsTrue(RunEngineeringFluids(e => e.UpdateXT(0.5, Temperature.FromKelvin(407.812))).Failed);
        var sharp = new Fluid(FluidList.R600a);
        var iso = new IsoButane();
        Assert.AreEqual(sharp.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(407.812))!.Pascal, iso.GetSatPressure(Temperature.FromKelvin(407.812)).Pascal, 1e-14 * Pc);
        Assert.AreEqual(Pc, iso.GetSatPressure(Temperature.FromKelvin(407.812)).Pascal);
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => iso.SolveAtT(Temperature.FromKelvin(Tc + 1e-4)));

        // Just below Tc the dome is there, and continuous with the critical pressure
        var sat = iso.SolveAtT(Temperature.FromKelvin(Tc - 1e-4));
        Assert.IsTrue(sat.RhomolarL.MolesPerCubicMeter > RhoCritMolar && sat.RhomolarV.MolesPerCubicMeter < RhoCritMolar);
        Assert.AreEqual(Pc, sat.Psat.Pascal, 10);
    }

    // CoolProp 6.4's PQ flash landed on the trivial root 10 Pa below Pc (two "saturated" densities 1e-10 apart, where the
    // dome is 3% wide) and crashed the native library 0.1 Pa below it. CoolProp 8's superancillary PQ flash is on the dome
    // up to Pc: 1000, 100 and 10 Pa below it CoolProp and IsoButane agree to 1e-8 K in T and 1e-7 in density - the noise of
    // two solves of a dome only 1% wide (2.7e-7 1 Pa below Pc).
    [TestMethod]
    public void UpdatePX_NextToPc_MatchesCoolProp()
    {
        foreach (double below in new[] { 1000.0, 100, 10 })
        {
            foreach (double q in new[] { 0.0, 1.0 })
            {
                Snapshot sf = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(Pc - below), q));
                Snapshot ef = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(Pc - below), q));
                Assert.AreEqual(sf.T, ef.T, 1e-8, $"Pc - {below} Pa, q = {q}");
                Assert.AreEqual(sf.D, ef.D, 1e-7 * sf.D, $"Pc - {below} Pa, q = {q}");
            }
        }
    }

    // CoolProp 6.4's QT flash read its critical-region splines from 407.7518 K up instead of solving the dome (1e-3 off it in
    // density at 407.78 K). CoolProp 8's superancillary is on the dome up to Tc: 1 mK below it its saturated liquid and
    // IsoButane's agree to 5e-10.
    [TestMethod]
    public void UpdateXT_UpToTheCriticalPoint_MatchesCoolProp()
    {
        foreach (double t in new[] { 407.75, 407.76, 407.78, 407.8, 407.809 })
        {
            foreach (double q in new[] { 0.0, 1.0 })
            {
                Snapshot qt = RunSharpFluids(f => f.UpdateXT(q, EngineeringUnits.Temperature.FromKelvins(t)));
                Snapshot ours = RunEngineeringFluids(e => e.UpdateXTExact(q, Temperature.FromKelvin(t)));
                Assert.AreEqual(qt.D, ours.D, 2e-9 * qt.D, $"at {t} K, q = {q}");
                Assert.AreEqual(qt.P, ours.P, 1e-12 * qt.P, $"at {t} K, q = {q}");
            }
        }
    }

    // Near the triple point the saturated liquid's compressibility factor is ~1e-9, and CoolProp 8's QT flash reports its
    // superancillary's saturation pressure, which there is off the pressure the EOS gives its own saturated densities -
    // those are on the dome, to 1e-14: 1.3e-6 at 113.8 K, 2.7e-7 at 120 K, 9e-10 at 150 K (CoolProp 6.4 reported the
    // liquid's pressure, 3e-5 off). IsoButane reports the dome's, the vapour's pressure. So the two-phase reference states
    // start at 150 K.
    [TestMethod]
    public void KnownCoolPropDefect_IsoButane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities()
    {
        foreach (var (t, coolProp) in new[] { (113.8, 1e-6), (120.0, 1e-7), (150.0, 1e-8) })
        {
            Snapshot sfL = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot sfV = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot ef = RunEngineeringFluids(e => e.UpdateXTExact(0, Temperature.FromKelvin(t)));
            var at = Temperature.FromKelvin(t);
            double table = IsoButaneModel.SaturationPressure(at).Pascal;
            Assert.AreEqual(table, ef.P, 1e-9 * table, $"IsoButane at {t} K");
            double off = Math.Abs(sfL.P / ef.P - 1);
            Assert.IsTrue(t < 140 ? off > coolProp : off < coolProp, $"CoolProp's p at {t} K: {off:E2}");
            Assert.AreEqual(sfL.P, sfV.P, 1e-12 * sfL.P);

            // ...while its densities are on the dome: the EOS's pressure of its saturated vapour is IsoButane's
            double rhoL = IsoButaneModel.BubbleDensity(at).MolesPerCubicMeter * MolarMass, rhoV = IsoButaneModel.DewDensity(at).MolesPerCubicMeter * MolarMass;
            Assert.AreEqual(rhoL, sfL.D, 1e-10 * rhoL, $"CoolProp's rhoL at {t} K");
            Assert.AreEqual(rhoV, sfV.D, 1e-10 * rhoV, $"CoolProp's rhoV at {t} K");
            double pV = new IsoButane { Temperature = at, Density = Density.FromKilogramPerCubicMeter(sfV.D) }.Pressure.Pascal;
            Assert.AreEqual(ef.P, pV, 1e-12 * ef.P, $"p(T, CoolProp's rhoV) at {t} K");
        }
    }

    // In dilute gas the entropy hardly depends on the density (ds = -R/M dln(rho)), and CoolProp's TS flash, converged in s,
    // leaves the pressure of a gas at 1 Pa and 450 K 3.3e-6 off (at 300 K: 2.5e-9). Its HS flash did too in CoolProp 6.4;
    // CoolProp 8's is on it (1e-14). IsoButane's are on it.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_IsentropicFlashesOfDiluteGas()
    {
        Snapshot reference = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1), EngineeringUnits.Temperature.FromKelvins(450)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(450), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Snapshot hs = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(reference.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Assert.IsTrue(Math.Abs(ts.P - 1) > 1e-6, $"TS p = {ts.P} Pa");
        Assert.AreEqual(1.0, hs.P, 1e-12, "HS p");

        Snapshot ets = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(450), SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Snapshot ehs = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(reference.H), SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Assert.AreEqual(1.0, ets.P, 1e-9);
        // (HS converges h to 1e-9 of itself, ~0.5 microK here, and p follows it along the isentrope)
        Assert.AreEqual(1.0, ehs.P, 1e-7);
        Assert.AreEqual(450.0, ehs.T, 1e-6);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for isobutane too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.R600a);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(3), 0.0);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.AreEqual(0, f.SurfaceTension!.NewtonPerMeter);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(3), 0.5);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.IsTrue(f.SurfaceTension!.NewtonPerMeter > 1e-3);
        Assert.AreEqual(0, f.Tau);
        Assert.AreEqual(0, f.AlphaR);
    }
}
