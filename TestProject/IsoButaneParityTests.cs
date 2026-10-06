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

// Isobutane (R600a; Buecker-Wagner, CoolProp 6.4.2dev) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has the refrigeration states PlantSolver models (R600a is one of its refrigerants):
//  - Refrigeration: two-phase at -40 .. +60 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - evaporator and condenser states
//    (UpdatePX, UpdateXT, UpdatePH);
//  - Superheated: vapor 5 - 40 K above evaporating temperatures of -40 .. +10 C, and compressor discharge 10 - 50 K above
//    condensing temperatures of 20 .. 60 C;
//  - Subcooled: liquid 2 - 10 K below condensing temperatures of 20 .. 60 C.
//
// Isobutane's own SharpFluids/CoolProp behaviour, each pinned by a KnownSharpFluidsBehaviour_IsoButane_* test below:
//  - CoolProp states the critical temperature as 407.817 K, but the EOS's own critical point - where its isotherms stop
//    having a loop - is its reducing state, 407.81 K (at 3629000.017 Pa and the tabulated density). Between the two there
//    is no saturation state: IsoButane's dome (SolveAtT, the ancillary tables) ends at 407.81 K, where GetSatPressure
//    returns the critical pressure and the two-phase flashes have no state; CoolProp's QT flash reads its critical-region
//    splines there instead (and its PQ flash, which does not, finds only the trivial root within ~10 Pa of pc).
//  - From 407.7518 K up, 65 mK below its Tc, CoolProp's QT flash reads those splines instead of solving the dome: 1e-3 off
//    the EOS's dome in density 30 mK below the dome's end. So the two-phase reference states stop at 407.75 K (by
//    temperature) and 3.6289 MPa (by pressure).
//  - Near the triple point (113.73 K, 0.0229 Pa) the saturated liquid's compressibility factor is ~1e-9, and the
//    saturation pressure CoolProp reports is that liquid's: up to 3e-5 off the EOS's dome below ~140 K (its densities
//    are on it). So the two-phase reference states, and the GetSat*/Tsat comparisons, start at 150 K (25 Pa).
//  - In dilute gas (1 Pa) CoolProp's TS and HS flashes leave the pressure 3e-6 off: not compared there.
//  - Not a defect, but no comparison either (as for n-butane): (h, s) on or near the saturated liquid below 1 kPa fix
//    the temperature only to dh / (v dpsat/dT) - at 203 Pa (167.24 K) 1.7e-5 J/kg / (1.45e-3 m3/kg x 21 Pa/K) = 6e-4 K.
//    Both systems meet h and s to 1e-9, CoolProp there with a single-phase liquid 7.7e-7 off in pressure and IsoButane
//    at q = 0 or up to 6e-10 inside the dome, depending on rounding-level differences of its saturation solves - which
//    with vV/vL = 8e4 is 1e-5 to 6e-5 in density. HS is not compared on liquid-like states below 1 kPa (Excluded).
//  - CoolProp's PT flash rejects liquid below the melting line (polynomial_in_Tr, 113.73 K at the triple point to 115.25 K
//    at Pc); IsoButane does the same (the generic MeltingLine with the UpdatePT check).
[TestClass]
public sealed class IsoButaneParityTests : FluidParityTests<IsoButaneParityTests>, IFluidParity
{
    private const double Tc = 407.817;
    private const double Pc = 3629000.0;
    private const double Ttriple = 113.73;
    private const double Ptriple = 0.022890839011893837;
    private const double MolarMass = 0.0581222;

    // The EOS's own critical temperature (its reducing temperature), where its saturation dome ends
    private const double TcEos = 407.81;

    // CoolProp's QT flash reads its critical-region splines from here up (IsoButane.json, critical_region_splines.T_min)
    private const double SplineTmin = 407.7517559300024;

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
        RhoCrit = 3879.756788283995 * MolarMass, // 225.5 kg/m3
        Tmax = 575,
        Pmax = 3.5e7,
        MolarMass = MolarMass,

        // 113.735 K is 5 mK above the triple point (RangeEdge); liquid there exists only up to ~12 kPa (the melting line).
        // None between the EOS's critical temperature and CoolProp's (407.81 .. 407.817 K).
        GridTemperatures =
        [
            113.735, 115.5, 120, 130, 150, 175, 200, 225, 233.15, 250, 261.4, 273.15, 290, 300, 313.15, 333.15, 350, 370,
            390, 400, 405, 407, 408.5, 410, 420, 450, 500, 550, 575,
        ],
        GridPressures = [0.05, 1, 30, 1e3, 1e4, 5e4, 1e5, 2e5, 5e5, 1e6, 2e6, 3e6, 3.5e6, 3.6e6, 3.7e6, 4e6, 5e6, 1e7, 2e7, 3.5e7],

        // From 25 Pa (150 K) to 3.6289 MPa, 0.25 mK below the EOS's critical temperature
        SaturationPressures = Enumerable.Range(0, 18).Select(i => Math.Exp(Math.Log(25.0) + i * (Math.Log(3.6e6) - Math.Log(25.0)) / 17))
            .Concat([3.62e6, 3.625e6, 3.628e6, 3.6285e6, 3.6289e6]).ToArray(),
        SaturationTemperatures = [150, 175, 200, 233.15, 261.4, 273.15, 300, 333.15, 350, 375, 400, 405, 407, 407.5, 407.7, 407.75],

        ExtraStates = RefrigerationStates().ToArray(),

        // CoolProp's saturation is a reference from 150 K (25 Pa) to its splines (see the Known* tests below)
        SaturationCheckTmin = 150,
        SaturationCheckPmin = 25,
        SaturationCheckTmax = 407.75,

        Excluded = (flash, s) =>
            // Liquid at 1 Pa and below (113.7 - 130 K, 0.01 - 1 Pa above its saturation pressure) is denser than the
            // saturated liquid by less than DomeEdgeBand (1e-9 - for this liquid ~1.5 Pa of pressure), and its entropy is
            // within the band of the saturated liquid's: the (T, rho) and (T, s) flashes put it on the saturation line
            // (PT, PH, PS and DP reproduce it)
            (flash is "DT" or "DH" or "DS" or "TS" or "HS" && s.LiquidLike && !s.TwoPhase && s.P < 10)
            // Gas at 1 Pa and below: CoolProp's TS and HS flashes leave its pressure 3e-6 off
            // (KnownSharpFluidsBehaviour_IsoButane_IsentropicFlashesOfDiluteGas)
            || (flash is "TS" or "HS" && !s.TwoPhase && s.P < 10)
            // (h, s) on or near the low-pressure saturated liquid do not fix the state (see the header)
            || (flash is "HS" && s.LiquidLike && s.P < 1e3)
            // Two-phase from 407.7518 K up: CoolProp's flashes at a given temperature read its critical-region splines
            // (KnownSharpFluidsBehaviour_IsoButane_QTReadsCriticalSplinesFrom407_7518K)
            || (flash is "XT" or "XT(fast)" or "DH" or "DS" && s.TwoPhase && s.T >= SplineTmin),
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

    // CoolProp's PT flash checks liquid against the melting line between the triple-point and critical pressures (1 mK
    // tolerance); IsoButane does the same
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1.0, 1e3, 1e5, 1e6, 3e6, 3.6e6 })
        {
            double tm = IsoButaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple && tm < 115.3, $"Tm({p} Pa) = {tm} K");
            // CoolProp accepts T >= Tm - 1 mK
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN outside [p_triple, pc], where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(IsoButaneModel.MeltingTemperature(Pressure.FromPascal(0.02)).Kelvin));
        Assert.IsTrue(double.IsNaN(IsoButaneModel.MeltingTemperature(Pressure.FromPascal(3.7e6)).Kelvin));
    }

    // CoolProp's Tc, 407.817 K, is not the EOS's critical point: at the tabulated density the EOS gives 3629430 Pa there
    // (430 Pa above Pc), and its isotherms stop having a loop at its reducing temperature, 407.81 K (3629000.017 Pa).
    // Between the two CoolProp's QT flash still reports a two-phase state, read off its critical-region splines (with a
    // "saturation pressure" above Pc); IsoButane has no saturation state there - GetSatPressure gives Pc, as above Tc,
    // and the two-phase flashes fail.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_CriticalTemperatureAboveTheEosDome()
    {
        double rhoc = 3879.756788283995 * MolarMass;
        Assert.AreEqual(3629429.94, new IsoButane { Temperature = Temperature.FromKelvin(Tc), Density = Density.FromKilogramPerCubicMeter(rhoc) }.Pressure.Pascal, 0.01);
        Assert.AreEqual(3629000.017, new IsoButane { Temperature = Temperature.FromKelvin(TcEos), Density = Density.FromKilogramPerCubicMeter(rhoc) }.Pressure.Pascal, 1e-3);

        // 2 mK above the EOS's critical temperature, the isotherm rises monotonically through the critical density
        double previous = 0;
        for (int i = 0; i <= 200; i++)
        {
            double p = new IsoButane { Temperature = Temperature.FromKelvin(TcEos + 2e-3), Density = Density.FromKilogramPerCubicMeter(rhoc * (0.8 + 0.4 * i / 200)) }.Pressure.Pascal;
            Assert.IsTrue(p > previous, $"p not rising at rho = {rhoc * (0.8 + 0.4 * i / 200)} kg/m3");
            previous = p;
        }

        Snapshot sf = RunSharpFluids(f => f.UpdateXT(0.5, EngineeringUnits.Temperature.FromKelvins(407.812)));
        Assert.IsFalse(sf.Failed);
        Assert.AreEqual((int)Phases.Twophase, sf.Phase);
        Assert.IsTrue(sf.P > Pc, $"p = {sf.P} Pa");
        var sharp = new Fluid(FluidList.R600a);
        Assert.AreEqual(sf.P, sharp.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(407.812))!.Pascal, 1e-6 * Pc);

        Assert.IsTrue(RunEngineeringFluids(e => e.UpdateXTExact(0.5, Temperature.FromKelvin(407.812))).Failed);
        Assert.IsTrue(RunEngineeringFluids(e => e.UpdateXT(0.5, Temperature.FromKelvin(407.812))).Failed);
        var iso = new IsoButane();
        Assert.AreEqual(Pc, iso.GetSatPressure(Temperature.FromKelvin(407.812)).Pascal);
        Assert.AreEqual(Pc, iso.GetSatPressure(Temperature.FromKelvin(TcEos)).Pascal);
        Assert.ThrowsException<InvalidOperationException>(() => iso.SolveAtT(Temperature.FromKelvin(TcEos + 1e-4)));

        // Just below the EOS's critical temperature the dome is there, and continuous with the critical pressure
        var sat = iso.SolveAtT(Temperature.FromKelvin(TcEos - 1e-4));
        Assert.IsTrue(sat.RhomolarL.MolesPerCubicMeter > 3879.756788283995 && sat.RhomolarV.MolesPerCubicMeter < 3879.756788283995);
        Assert.AreEqual(Pc, sat.Psat.Pascal, 10);
    }

    // CoolProp's PQ flash solves the EOS's dome (and so agrees with IsoButane) up to ~100 Pa below Pc, but 10 Pa below it
    // lands on the trivial root: two "saturated" densities 1e-10 apart, where the dome is 3% wide. (Closer still the
    // native library crashes: 0.1 Pa below Pc.) So the reference states stop at 3.6289 MPa.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_PQFindsTheTrivialRootNextToPc()
    {
        Snapshot l = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(3628990), 0.0));
        Snapshot v = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(3628990), 1.0));
        Assert.IsFalse(l.Failed || v.Failed);
        Assert.AreEqual(l.D, v.D, 1e-6 * l.D);

        Snapshot el = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(3628990), 0.0));
        Snapshot ev = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(3628990), 1.0));
        Assert.IsTrue(el.D / ev.D - 1 > 0.01, $"rhoL {el.D}, rhoV {ev.D}");
        Assert.AreEqual(el.T, ev.T);

        // 100 Pa below Pc both are on the dome
        l = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(3628900), 0.0));
        el = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(3628900), 0.0));
        Assert.AreEqual(l.T, el.T, 1e-7);
        Assert.AreEqual(l.D, el.D, 1e-6 * l.D);
    }

    // From critical_region_splines.T_min = 407.7518 K up CoolProp's QT flash reads its cubic splines instead of solving the
    // dome: its densities leave the EOS's dome - which its own PQ flash, and IsoButane's flashes, are on - 6e-5 off at
    // 407.76 K and 1e-3 off at 407.78 K. Below T_min the two CoolProp flashes agree.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_QTReadsCriticalSplinesFrom407_7518K()
    {
        foreach (var (t, rel) in new[] { (407.75, 1e-9), (407.76, 3e-5), (407.78, 5e-4) })
        {
            Snapshot qt = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot pq = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(qt.P), 0));
            Snapshot ours = RunEngineeringFluids(e => e.UpdateXTExact(0, Temperature.FromKelvin(t)));
            double off = Math.Abs(qt.D / pq.D - 1);
            Assert.IsTrue(t < SplineTmin ? off < rel : off > rel, $"QT vs PQ at {t} K: {off:E2}");
            // IsoButane at t is on the dome: its saturated liquid at its own saturation pressure is CoolProp's PQ state
            Snapshot pqOurs = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(ours.P), 0));
            Assert.AreEqual(pqOurs.D, ours.D, 1e-7 * ours.D, $"at {t} K");
        }
    }

    // Near the triple point the saturated liquid's compressibility factor is ~1e-9 (2e-9 at 113.73 K), the difference of
    // terms of order 10 in 1 + delta alphaR_delta, so its pressure carries ~1e-5 of rounding. CoolProp's QT flash finds
    // the dome's densities (to 1e-11), but reports that liquid pressure as the saturation pressure (for q = 1 too): 3e-5
    // off at 113.8 K, 1e-5 at 120 K, 2e-9 at 150 K (4e-8 at worst between 150 and 160 K). IsoButane reports the vapour's
    // there, and its SolveAtT equates Gibbs energies, in which Z only adds: on the dome the ancillary generator traced, to
    // 1e-10. So the two-phase reference states start at 150 K.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_SaturationPressureNoiseNearTheTriplePoint()
    {
        foreach (var (t, coolProp) in new[] { (113.8, 1e-5), (120.0, 5e-6), (150.0, 1e-8) })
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

            // ...while its densities are on the dome
            double rhoL = IsoButaneModel.BubbleDensity(at).MolesPerCubicMeter * MolarMass, rhoV = IsoButaneModel.DewDensity(at).MolesPerCubicMeter * MolarMass;
            Assert.AreEqual(rhoL, sfL.D, 1e-10 * rhoL, $"CoolProp's rhoL at {t} K");
            Assert.AreEqual(rhoV, sfV.D, 1e-10 * rhoV, $"CoolProp's rhoV at {t} K");
        }
    }

    // In dilute gas the entropy hardly depends on the density (ds = -R/M dln(rho)), and CoolProp's TS and HS flashes,
    // converged in s, leave the pressure of a gas at 1 Pa and 450 K 3.3e-6 off (at 300 K: 2.5e-9). IsoButane's are on it.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_IsoButane_IsentropicFlashesOfDiluteGas()
    {
        Snapshot reference = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1), EngineeringUnits.Temperature.FromKelvins(450)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(450), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Snapshot hs = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(reference.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(reference.S)));
        Assert.IsTrue(Math.Abs(ts.P - 1) > 1e-6, $"TS p = {ts.P} Pa");
        Assert.IsTrue(Math.Abs(hs.P - 1) > 1e-6, $"HS p = {hs.P} Pa");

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
