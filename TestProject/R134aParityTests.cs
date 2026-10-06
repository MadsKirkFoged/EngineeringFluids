using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;

namespace TestProject;

// R134a (Tillner-Roth and Baehr, CoolProp 6.4.2dev) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has three of its own, for the refrigeration cycles PlantSolver models with it:
//  - Refrigeration: two-phase at -40 .. +70 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - evaporator and condenser states
//    (UpdatePX, UpdateXT, UpdatePH, ...);
//  - Superheated: vapor 2 - 40 K above saturation at the -40 .. +70 C saturation pressures (compressor suction and
//    discharge);
//  - Subcooled: liquid 2 - 20 K below saturation at those pressures (condenser outlet, expansion valve inlet).
//
// R134a's own SharpFluids/CoolProp behaviour, each pinned by a KnownSharpFluidsBehaviour_R134a_* test below:
//  - From 371.568 K (3.85 MPa) to Tc CoolProp's saturation does not solve the dome: R134a.json has critical-region
//    splines, and above their T_min the QT flash reads the densities off them (rhoV up to 6% off the EOS's dome, p up to
//    9e-4 off); the PQ flash goes astray there too, near Pc it throws (GetSatTemperature at 0.9999 Pc), and through
//    PropsSI it crashes the process from ~4.05 MPa. So the two-phase reference states stop at 371.5 K and 3.8 MPa, the
//    single-phase grid jumps from 3.8 MPa to above Pc, and GetSatTemperature/GetSatPressure are compared up to there.
//    R134a solves the EOS's own dome right up to Tc (R134aEosTests).
//  - TS and HS of a liquid fix its pressure only through s ((dp/ds)_T = -1/(dv/dT)_p; R134a's cold liquid at a few kPa
//    turns 1e-10 of s into 3e-5 of p), and SharpFluids' TS flash converges s to ~1.5e-10 only: there p and Tsat are
//    compared within 5e-10 x the state's own conditioning.
//  - At 4.2 MPa and 376 K, near the critical point, SharpFluids' PT answer reports the pressure, enthalpy and cp of a
//    density 4e-9 off the one it reports: that one PT state is left out.
//  - CoolProp's tabulated critical point (374.21 K, 5017.053 mol/m3, 4059280 Pa) is not Tillner-Roth's own: that is
//    1.97 mK hotter (374.211967 K), and at 374.21 K the dome is still 0.7% wide. R134a keeps CoolProp's Tc for every
//    decision (as CoolProp does); its ancillary tables close at the EOS's own critical point (R134aEosTests).
//  - R134a has no melting line in CoolProp, whose PT flash then checks liquid against Tmin, the triple point (between
//    the triple-point and critical pressures; below the triple-point pressure only vapor above the triple point exists).
//    R134a does the same.
[TestClass]
public sealed class R134aParityTests : FluidParityTests<R134aParityTests>, IFluidParity
{
    private const double Tc = 374.21;
    private const double Pc = 4059280.0;
    private const double Ttriple = 169.85;
    private const double Ptriple = 389.5637885619895;

    // CoolProp's critical-region splines take over its saturation from here (R134a.json, critical_region_splines.T_min)
    internal const double SplinesTmin = 371.5679279482294;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "R134a",
        SharpFluids = FluidList.R134a,
        Create = () => new R134a(),
        Names = ["R134a"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = 511.9, // 5017.053 mol/m3 * 0.102032 kg/mol
        Tmax = 455,
        Pmax = 7e7,
        MolarMass = 0.102032,

        // 169.855 K is 5 mK above the triple point (RangeEdge). No pressure between 3.8 MPa and Pc: there CoolProp's PQ
        // flash - which its PT, PH and PS flashes and the reference states' dome distance call - is off the dome or fails
        GridTemperatures =
        [
            169.855, 175, 190, 210, 233.15, 250, 263.15, 273.15, 283.15, 293.15, 303.15, 313.15, 323.15, 333.15, 343.15,
            353.15, 363.15, 370, 373, 374, 374.5, 376, 380, 390, 400, 420, 440, 455,
        ],
        GridPressures = [1e3, 1e4, 5e4, 1e5, 2e5, 3e5, 5e5, 8e5, 1e6, 1.5e6, 2e6, 2.5e6, 3e6, 3.5e6, 3.8e6, 4.2e6, 5e6, 6e6, 8e6, 1e7, 2e7, 4e7, 7e7],

        // From just above the triple point to 3.8 MPa and 371.5 K: below CoolProp's critical-region splines
        SaturationPressures = Enumerable.Range(0, 20).Select(i => Math.Exp(Math.Log(400) + i * (Math.Log(3.8e6) - Math.Log(400)) / 19)).ToArray(),
        SaturationTemperatures = [Ttriple, 175, 190, 210, 233.15, 253.15, 273.15, 293.15, 313.15, 333.15, 343.15, 353.15, 363.15, 370, 371, 371.5],
        SaturationHelperTmax = 371.5,
        SaturationHelperPmax = 3.8e6,

        ExtraStates = RefrigerationStates().Concat(SuperheatedStates()).Concat(SubcooledStates()).ToArray(),

        // SharpFluids' PT answer at 4.2 MPa and 376 K, near the critical point, carries the pressure, enthalpy and cp of a
        // density 4e-9 off the one it reports (KnownSharpFluidsBehaviour_R134a_UpdatePT_NearTheCriticalPoint_...)
        Excluded = (flash, s) => flash == "PT" && s.T == 376 && s.P == 4.2e6,

        // TS and HS of a liquid fix its pressure only through s, and SharpFluids converges s to ~1.5e-10 only
        // (KnownSharpFluidsBehaviour_R134a_UpdateTS_Liquid_ConvergesEntropyTo1e10): there p - and Tsat(p) - are
        // compared within that s resolution times the state's own conditioning
        Tolerance = (flash, s, check) => flash is "TS" or "HS" && s.LiquidLike && check is "Pressure" or "Tsat"
            ? StateTol + SharpFluidsEntropyResolution * LiquidPressureConditioning(s)
            : null,
    };

    // How closely SharpFluids' TS flash converges the entropy of a liquid (measured: 1.45e-10 at 201.8 K), with a margin
    private const double SharpFluidsEntropyResolution = 5e-10;

    // kappa = |(s/p) (dp/ds)_T| of the liquid at the reference state - how much a relative error in s moves p (R134a's
    // liquid: 1e4 at -40 C, 3e5 near the triple point) - by central differences in density on R134a's EOS
    private static double LiquidPressureConditioning(FluidParityState s)
    {
        double step = 1e-6 * s.D;
        var a = new R134a { Temperature = Temperature.FromKelvin(s.T), Density = Density.FromKilogramPerCubicMeter(s.D - step) };
        var b = new R134a { Temperature = Temperature.FromKelvin(s.T), Density = Density.FromKilogramPerCubicMeter(s.D + step) };
        double dpds = (b.Pressure.Pascal - a.Pressure.Pascal) / (b.Entropy.JoulePerKilogramKelvin - a.Entropy.JoulePerKilogramKelvin);
        return Math.Abs(s.S / s.P * dpds);
    }

    private static IEnumerable<ExtraState> RefrigerationStates()
    {
        for (int celsius = -40; celsius <= 70; celsius += 5)
            foreach (double q in new[] { 0.0, 0.25, 0.5, 0.75, 1.0 })
                yield return ExtraState.QT("Refrigeration", q, celsius + 273.15);
    }

    // At the saturation pressures of -40 .. +70 C (from the ancillary table: any pressure will do, these are inputs)
    private static double SaturationPressure(int celsius) => R134aModel.SaturationPressure(Temperature.FromKelvin(celsius + 273.15)).Pascal;

    private static IEnumerable<ExtraState> SuperheatedStates()
    {
        for (int celsius = -40; celsius <= 70; celsius += 10)
            foreach (double superheat in new[] { 2.0, 5, 10, 20, 40 })
                yield return ExtraState.PT("Superheated", SaturationPressure(celsius), celsius + 273.15 + superheat);
    }

    private static IEnumerable<ExtraState> SubcooledStates()
    {
        for (int celsius = -40; celsius <= 70; celsius += 10)
            foreach (double subcooling in new[] { 2.0, 5, 10, 20 })
                yield return ExtraState.PT("Subcooled", SaturationPressure(celsius), celsius + 273.15 - subcooling);
    }

    // ------------------------------------------------------------------
    // R134a's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // Above the critical-region splines' T_min (371.568 K) CoolProp's QT flash reads rhoL and rhoV off the splines of
    // R134a.json and reports the mean of the EOS pressures there: at 373 K its "saturated vapor" is 5% too dense and
    // its two densities are 1e-3 apart in EOS pressure - no phase equilibrium. R134a solves the dome; 1.5 K lower, below
    // T_min, the two agree.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_UpdateXT_AboveTheCriticalSplinesTmin_ReadsTheSplines()
    {
        Snapshot l = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(373)));
        Snapshot v = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(373)));
        double pL = new R134a { Temperature = Temperature.FromKelvin(373), Density = Density.FromKilogramPerCubicMeter(l.D) }.Pressure.Pascal;
        double pV = new R134a { Temperature = Temperature.FromKelvin(373), Density = Density.FromKilogramPerCubicMeter(v.D) }.Pressure.Pascal;
        Assert.IsTrue(Math.Abs(pL / pV - 1) > 5e-4, $"p(rhoL) {pL} vs p(rhoV) {pV}");
        Assert.AreEqual(0.5 * (pL + pV), v.P, 1e-6 * v.P);

        Snapshot exact = RunEngineeringFluids(e => e.UpdateXTExact(1, Temperature.FromKelvin(373)));
        Assert.IsTrue(v.D / exact.D - 1 > 0.04, $"rhoV CoolProp {v.D} vs {exact.D}");
        Assert.IsTrue(Math.Abs(v.P / exact.P - 1) > 5e-4, $"p CoolProp {v.P} vs {exact.P}");

        Snapshot below = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(371.5)));
        Snapshot belowExact = RunEngineeringFluids(e => e.UpdateXTExact(1, Temperature.FromKelvin(371.5)));
        Assert.AreEqual(belowExact.D, below.D, 1e-8 * below.D);
        Assert.AreEqual(belowExact.P, below.P, 1e-8 * below.P);
    }

    // CoolProp's PQ flash goes astray in the same band: at 3.9 MPa it returns a temperature whose saturation pressure is
    // 3.9e-4 higher, at 4.05 MPa a "saturated liquid" of 458 kg/m3 (the dome's is 571), and at 0.9999 Pc it throws (through
    // PropsSI it crashes the process). R134a solves the dome at every pressure below the EOS's own saturation pressure at
    // Tc (4059111 Pa).
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_UpdatePX_AboveTheCriticalSplinesTmin_MissesTheDome()
    {
        var f = new Fluid(FluidList.R134a);
        double t = f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(3.9e6))!.Kelvins;
        Assert.IsTrue(f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal / 3.9e6 - 1 > 3e-4, $"T={t}");

        Snapshot l = RunSharpFluids(g => g.UpdatePX(EngineeringUnits.Pressure.FromPascal(4.05e6), 0));
        Snapshot exact = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(4.05e6), 0));
        Assert.IsTrue(exact.D / l.D - 1 > 0.2, $"rhoL CoolProp {l.D} vs {exact.D}");
        Assert.ThrowsException<ApplicationException>(() => f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(0.9999 * Pc)));

        var r = new R134a();
        foreach (double p in new[] { 3.9e6, 4.05e6, 0.9999 * Pc, 4.0591e6 })
        {
            Temperature tsat = r.GetSatTemperature(Pressure.FromPascal(p));
            Assert.AreEqual(p, r.GetSatPressure(tsat).Pascal, 5e-9 * p, $"{p} Pa");
        }
    }

    // TS of a liquid fixes its pressure only through s ((dp/ds)_T = -1/(dv/dT)_p), and SharpFluids' TS flash converges
    // s to ~1e-10 only: at the saturated liquid at 7.2 kPa (201.8 K) its answer misses the input entropy by 1.45e-10 and
    // lands 1e-5 below the saturation pressure, a superheated liquid. R134a hits s to 1e-15 and gives the saturated
    // liquid. (The parity tests compare such pressures within 5e-10 x the state's conditioning.)
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_UpdateTS_Liquid_ConvergesEntropyTo1e10()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(7214.11789), 0));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(sat.T), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.IsTrue(Math.Abs(ts.S / sat.S - 1) > 1e-10, $"s {ts.S} vs {sat.S}");
        Assert.IsTrue(sat.P / ts.P - 1 > 5e-6, $"p {ts.P} vs {sat.P}");

        Snapshot ef = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(sat.T), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.AreEqual(sat.S, ef.S, 1e-14 * sat.S);
        Assert.AreEqual(sat.P, ef.P, 1e-8 * sat.P);
        Assert.AreEqual(0.0, ef.Q, 1e-9);
    }

    // Near the critical point SharpFluids' PT answer reports the density of one iterate and the pressure, enthalpy and cp
    // of another: at 4.2 MPa and 376 K its pressure misses the input by 5e-9 and its cp is 8.5e-6 off CoolProp's own
    // AbstractState at its reported (T, rho) - which R134a matches to 1e-10
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_UpdatePT_NearTheCriticalPoint_ReportsAnotherDensitysProperties()
    {
        Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(4.2e6), EngineeringUnits.Temperature.FromKelvins(376)));
        using var cp = new CoolPropAbstractState("R134a");
        cp.UpdateDmolarT(sf.D / 0.102032, 376);
        Assert.IsTrue(Math.Abs(sf.P / 4.2e6 - 1) > 1e-9, $"p={sf.P}");
        Assert.IsTrue(Math.Abs(sf.Cp / cp.Cpmass - 1) > 5e-6, $"cp {sf.Cp} vs {cp.Cpmass}");
        Assert.AreEqual(4.2e6, cp.P, 1e-9 * 4.2e6);

        Snapshot ef = RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(4.2e6), Temperature.FromKelvin(376)));
        Assert.AreEqual(sf.D, ef.D, 1e-12 * sf.D);
        Assert.AreEqual(cp.Cpmass, ef.Cp, 1e-10 * cp.Cpmass);
    }

    // Without a melting line CoolProp's PT flash checks liquid against Tmin - the triple point, 1 mK tolerance - between
    // the triple-point and critical pressures, and below the triple-point pressure accepts only vapor above the triple
    // point; above Pc it checks nothing. R134a does the same.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_UpdatePT_RejectsStatesBelowTmin()
    {
        foreach (var (p, t, rejected) in new[]
        {
            (1e5, 165.0, true), (1e5, 169.848, true), (1e5, 169.8495, false), (300.0, 169.85, true), (389.5, 169.85, true),
            (300.0, 169.86, false), (1e7, 165.0, false),
        })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot ef = RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t)));
            Assert.AreEqual(rejected, sf.Failed, $"SharpFluids at {p} Pa, {t} K");
            Assert.AreEqual(rejected, ef.Failed, $"R134a at {p} Pa, {t} K");
            if (!rejected)
            {
                Assert.AreEqual(sf.D, ef.D, StateTol * sf.D, $"{p} Pa, {t} K");
                Assert.AreEqual(sf.Phase, ef.Phase, $"{p} Pa, {t} K");
            }
        }
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for R134a too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.R134a);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(5), 0.0);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.AreEqual(0, f.SurfaceTension!.NewtonPerMeter);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(5), 0.5);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.IsTrue(f.SurfaceTension!.NewtonPerMeter > 1e-3);
        Assert.AreEqual(0, f.Tau);
        Assert.AreEqual(0, f.AlphaR);
    }
}
