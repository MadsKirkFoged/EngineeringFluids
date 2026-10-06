using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;

namespace TestProject;

// R134a (Tillner-Roth and Baehr, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has three of its own, for the refrigeration cycles PlantSolver models with it:
//  - Refrigeration: two-phase at -40 .. +70 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - evaporator and condenser states
//    (UpdatePX, UpdateXT, UpdatePH, ...);
//  - Superheated: vapor 2 - 40 K above saturation at the -40 .. +70 C saturation pressures (compressor suction and
//    discharge);
//  - Subcooled: liquid 2 - 20 K below saturation at those pressures (condenser outlet, expansion valve inlet).
//
// R134a's own SharpFluids/CoolProp behaviour, each pinned by a Known* test below:
//  - At 4.2 MPa and 376 K, near the critical point, SharpFluids' PT, PH and PS answers report the pressure, enthalpy
//    and cp of a density ~1e-7 off the one they report: that one state is left out of those flashes.
//  - R134a has no melting line in CoolProp. CoolProp 8's PT flash accepts its liquid below Tmin, the triple point,
//    between the triple-point and critical pressures (its superancillary phase determination skips the check its
//    ancillary one makes, and CoolProp 6.4 made); R134a rejects it there, as 6.4 did. Below the triple-point pressure
//    both accept only vapor above the triple point.
// What CoolProp 6.4 did and 8 no longer does: it stated Tillner-Roth's critical point as 374.21 K (the EOS's own is
// 1.97 mK hotter, where CoolProp 8 locates it); from 371.568 K up its QT flash read critical-region splines instead of
// solving the dome, its PQ flash went astray (and crashed through PropsSI) above ~3.9 MPa; its TS flash converged a
// liquid's entropy to ~1e-10 only, a pressure 1e-5 off. CoolProp 8 solves the dome up to the critical point - see the
// *_MatchesCoolProp tests below - and the reference states now reach 374.1 K and 4.05 MPa.
[TestClass]
public sealed class R134aParityTests : FluidParityTests<R134aParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: Tillner-Roth's critical point located on the EOS (374.2119665849513
    // K, 4059276.37 Pa, 5017.4956 mol/m3; CoolProp 6.4 tabulated 374.21 K, 4059280 Pa, 5017.053 mol/m3) and the triple point
    private static readonly double Tc = R134aModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = R134aModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = R134aModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = R134aModel.TripleLiquid.Pressure.Pascal;

    // CoolProp 6.4's critical-region splines took over its saturation from here (R134a.json, critical_region_splines.T_min)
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
        RhoCrit = R134aModel.Critical.MolarDensity.MolesPerCubicMeter * R134aModel.MolarMass.KilogramPerMole, // 512.0 kg/m3
        Tmax = 455,
        Pmax = 7e7,
        MolarMass = 0.102032,

        // 169.855 K is 5 mK above the triple point (RangeEdge)
        GridTemperatures =
        [
            169.855, 175, 190, 210, 233.15, 250, 263.15, 273.15, 283.15, 293.15, 303.15, 313.15, 323.15, 333.15, 343.15,
            353.15, 363.15, 370, 373, 374, 374.5, 376, 380, 390, 400, 420, 440, 455,
        ],
        GridPressures = [1e3, 1e4, 5e4, 1e5, 2e5, 3e5, 5e5, 8e5, 1e6, 1.5e6, 2e6, 2.5e6, 3e6, 3.5e6, 3.8e6, 4e6, 4.2e6, 5e6, 6e6, 8e6, 1e7, 2e7, 4e7, 7e7],

        // From just above the triple point to 4.05 MPa and 374.1 K (CoolProp 6.4's critical-region splines stopped them at
        // 3.8 MPa and 371.5 K)
        SaturationPressures = Enumerable.Range(0, 20).Select(i => Math.Exp(Math.Log(400) + i * (Math.Log(3.8e6) - Math.Log(400)) / 19))
            .Concat([3.9e6, 4e6, 4.05e6]).ToArray(),
        SaturationTemperatures = [Ttriple, 175, 190, 210, 233.15, 253.15, 273.15, 293.15, 313.15, 333.15, 343.15, 353.15, 363.15, 370, 371, 371.5, 373, 374, 374.1],

        ExtraStates = RefrigerationStates().Concat(SuperheatedStates()).Concat(SubcooledStates()).ToArray(),

        // SharpFluids' PT, PH and PS answers at 4.2 MPa and 376 K, near the critical point, carry the pressure, enthalpy and
        // cp of a density ~1e-7 off the one they report (KnownSharpFluidsBehaviour_R134a_NearTheCriticalPoint_...)
        Excluded = (flash, s) => flash is "PT" or "PH" or "PH(fast)" or "PS" or "PS(fast)" && s.T == 376 && s.P == 4.2e6,
    };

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

    // CoolProp 6.4's QT flash read rhoL and rhoV off the critical-region splines of R134a.json from 371.568 K up (at 373 K
    // its "saturated vapor" was 5% too dense, its two densities 1e-3 apart in EOS pressure). CoolProp 8's superancillary
    // solves the dome up to the critical point, and R134a's exact flash agrees with it to 1e-9 0.01 K below Tc.
    [TestMethod]
    public void UpdateXT_UpToTheCriticalPoint_MatchesCoolProp()
    {
        foreach (double t in new[] { 371.5, 373, 374, 374.2 })
        {
            foreach (double q in new[] { 0.0, 1.0 })
            {
                Snapshot sf = RunSharpFluids(f => f.UpdateXT(q, EngineeringUnits.Temperature.FromKelvins(t)));
                Snapshot ef = RunEngineeringFluids(e => e.UpdateXTExact(q, Temperature.FromKelvin(t)));
                Assert.AreEqual(sf.D, ef.D, 1e-9 * sf.D, $"{t} K, q = {q}");
                Assert.AreEqual(sf.P, ef.P, 1e-12 * sf.P, $"{t} K, q = {q}");
            }
        }
    }

    // CoolProp 6.4's PQ flash went astray above ~3.9 MPa (a temperature whose saturation pressure was 3.9e-4 higher, a
    // "saturated liquid" of 458 kg/m3 at 4.05 MPa) and threw at 0.9999 Pc. CoolProp 8's agrees with R134a's dome up to
    // 4.0592 MPa, 2e-5 below Pc: Tsat to 5e-12 (1.3e-12 at 0.9999 Pc), the saturated liquid's density to 1e-8.
    [TestMethod]
    public void UpdatePX_UpToPc_MatchesCoolProp()
    {
        var f = new Fluid(FluidList.R134a);
        var r = new R134a();
        foreach (double p in new[] { 3.9e6, 4.05e6, 0.9999 * Pc, 4.0591e6, 4.0592e6 })
        {
            Temperature tsat = r.GetSatTemperature(Pressure.FromPascal(p));
            Assert.AreEqual(f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(p))!.Kelvins, tsat.Kelvin, 5e-12 * tsat.Kelvin, $"Tsat at {p} Pa");
            Assert.AreEqual(p, r.GetSatPressure(tsat).Pascal, 5e-9 * p, $"{p} Pa");

            Snapshot l = RunSharpFluids(g => g.UpdatePX(EngineeringUnits.Pressure.FromPascal(p), 0));
            Snapshot exact = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(p), 0));
            Assert.AreEqual(l.D, exact.D, 1e-8 * l.D, $"rhoL at {p} Pa");
        }
    }

    // CoolProp 6.4's TS flash converged a liquid's entropy to ~1e-10 only, which at R134a's saturated liquid at 7.2 kPa
    // (201.8 K) landed 1e-5 below the saturation pressure ((dp/ds)_T = -1/(dv/dT)_p turns 1e-10 of s into 3e-5 of p
    // there). CoolProp 8's meets s and the pressure to rounding, and so does R134a.
    [TestMethod]
    public void UpdateTS_Liquid_MatchesCoolProp()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(7214.11789), 0));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(sat.T), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Snapshot ef = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(sat.T), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        foreach (Snapshot s in new[] { ts, ef })
        {
            Assert.AreEqual(sat.S, s.S, 1e-14 * sat.S);
            Assert.AreEqual(sat.P, s.P, 1e-8 * sat.P);
            Assert.AreEqual(0.0, s.Q, 1e-9);
        }
    }

    // Near the critical point SharpFluids' PT answer reports the density of one iterate and the pressure, enthalpy and cp
    // of another: at 4.2 MPa and 376 K its pressure misses the input by 4.5e-9 and its cp is 7.7e-6 off CoolProp's own
    // AbstractState at its reported (T, rho) - which R134a matches to 1e-10. Its PH and PS flashes at the enthalpy and
    // entropy of that state do the same: a pressure 4.5e-9 off its input, a cp 7.7e-6 off its AbstractState at its (T,
    // rho) - which R134a's PH flash matches at the state that has the input enthalpy.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_R134a_NearTheCriticalPoint_ReportsAnotherDensitysProperties()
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

        Snapshot ph = RunSharpFluids(f => f.UpdatePH(EngineeringUnits.Pressure.FromPascal(4.2e6), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(sf.H)));
        cp.UpdateDmolarT(ph.D / 0.102032, ph.T);
        Assert.IsTrue(Math.Abs(ph.P / 4.2e6 - 1) > 1e-9, $"PH p={ph.P}");
        Assert.IsTrue(Math.Abs(ph.Cp / cp.Cpmass - 1) > 5e-6, $"PH cp {ph.Cp} vs {cp.Cpmass}");
        Snapshot efPh = RunEngineeringFluids(e => e.UpdatePHExact(Pressure.FromPascal(4.2e6), Enthalpy.FromJoulePerKilogram(sf.H)));
        Assert.AreEqual(sf.H, efPh.H, 1e-10 * sf.H); // (R134a's PH meets h to 2e-11 here, where cp is 36 kJ/kg/K)
        cp.UpdateDmolarT(efPh.D / 0.102032, efPh.T);
        Assert.AreEqual(cp.Cpmass, efPh.Cp, 1e-10 * cp.Cpmass);

        Snapshot ps = RunSharpFluids(f => f.UpdatePS(EngineeringUnits.Pressure.FromPascal(4.2e6), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sf.S)));
        cp.UpdateDmolarT(ps.D / 0.102032, ps.T);
        Assert.IsTrue(Math.Abs(ps.Cp / cp.Cpmass - 1) > 5e-6, $"PS cp {ps.Cp} vs {cp.Cpmass}");
    }

    // Without a melting line CoolProp's PT flash checks liquid against Tmin - the triple point, 1 mK tolerance - between
    // the triple-point and critical pressures in its ancillary phase determination (CoolProp 6.4 always did), but CoolProp
    // 8's superancillary one, which it takes there, does not: it returns liquid at 165 K and 1 bar, 5 K below the triple
    // point. R134a keeps rejecting it. Below the triple-point pressure both accept only vapor above the triple point;
    // above Pc neither checks anything.
    [TestMethod]
    public void KnownCoolPropDefect_R134a_UpdatePT_AcceptsLiquidBelowTmin()
    {
        foreach (var (p, t, coolProp, rejected) in new[]
        {
            (1e5, 165.0, false, true), (1e5, 169.848, false, true), (1e5, 169.8495, false, false), (300.0, 169.85, true, true),
            (389.5, 169.85, true, true), (300.0, 169.86, false, false), (1e7, 165.0, false, false),
        })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot ef = RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t)));
            Assert.AreEqual(coolProp, sf.Failed, $"SharpFluids at {p} Pa, {t} K");
            Assert.AreEqual(rejected, ef.Failed, $"R134a at {p} Pa, {t} K");
            if (!sf.Failed && !ef.Failed)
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
