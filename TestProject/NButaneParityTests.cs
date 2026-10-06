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

// n-Butane (R600, Buecker-Wagner 2006, CoolProp 6.4.2dev) against SharpFluids, through FluidParityTests. Besides the
// phase regions it has the states PlantSolver's AlfaLaval condenser and suction-gas-heater units use:
//  - Condenser: two-phase at -30 .. +80 C saturation, q = 0, 0.5, 1 (UpdateXT(1, Tcond) is how the units get their
//    saturation pressure);
//  - SuctionGas and Subcooled: superheated vapour 1 - 40 K above and subcooled liquid 1 - 20 K below those saturation
//    temperatures, at their saturation pressures (UpdatePT, then UpdatePH and the rest at those states).
//
// n-Butane's dome is very wide: 0.67 Pa at the triple point (134.9 K), where vV/vL is 2e7 and the liquid's
// compressibility Z is 5e-8. Its own SharpFluids/CoolProp behaviour, each pinned by a KnownSharpFluidsBehaviour_NButane_*
// test below:
//  - CoolProp's two-phase pressure is its liquid's, which near the triple point it resolves to ~2e-6 Pa only (1e-6 of
//    the pressure at the triple point, 4e-7 at 141 K); its saturated densities are right (the vapour's to 1e-14).
//    NButane's is the vapour's (SolveAtT), so GetSatPressure, GetSatTemperature and two-phase pressures are compared to
//    at least that resolution (SaturationPressureNoise).
//  - CoolProp's triple-point pressure (p_triple 0.6656582 Pa, the range's lower end) is such a liquid pressure too, 1e-6
//    below the EOS's own saturation pressure at Ttriple (0.6656589 Pa): CoolProp's Tsat there is 5 microK below Ttriple,
//    NButane's is Ttriple, and at exactly p_triple SharpFluids reports the liquid's density as the saturated vapour's.
//    The reference states start 5 mK above the triple point.
//  - Within ~1 mK of Tc CoolProp's PQ flash drifts off the dome (3e-3 in density 63 Pa below Pc, against 5e-9 100 Pa
//    below), and SharpFluids reads the saturated densities of every two-phase state through it: the two-phase reference
//    states stop 1.6 mK (100 Pa) and 5 mK below Tc.
//  - CoolProp's TS and HS flashes resolve the pressure of a dilute gas to ~3e-6 at 1 Pa (1.4e-7 at 10 Pa): the grid
//    starts at 10 Pa.
//  - CoolProp's DT flash gives its saturated vapour 1 K below Tc phase Gas with quality 1 (FluidParityTests reads a
//    quality with a single-phase label as single phase).
//  - Not a defect, but no comparison either: (h, s) on or near the saturated liquid below 1 kPa fix the temperature
//    only to dh / (v dpsat/dT) - CoolProp and NButane both meet h and s to 1e-9, at states 1e-9 apart in quality and
//    therefore 30% apart in density at 1 Pa. HS is not compared there (Excluded).
[TestClass]
public sealed class NButaneParityTests : FluidParityTests<NButaneParityTests>, IFluidParity
{
    private const double Tc = 425.125;
    private const double Pc = 3796000.0;
    private const double Ttriple = 134.895;
    private const double Ptriple = 0.6656582208078881;
    private const double MolarMass = 0.0581222;

    // CoolProp's two-phase (liquid-side) pressure near the triple point: ~2e-6 Pa (1.7e-6 Pa seen at 140 K), with headroom
    private const double CoolPropSaturationPressureNoise = 4e-6;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "n-Butane",
        SharpFluids = FluidList.R600,
        Create = () => new NButane(),
        Names = ["n-Butane", "nButane", "Butane", "R600", "NC4H10", "n-C4H10"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = 228.0, // 3922.769612987809 mol/m3 * 0.0581222 kg/mol
        Tmax = 575,
        Pmax = 1.2e7,
        MolarMass = MolarMass,

        // 134.9 K is 5 mK above the triple point (RangeEdge); liquid there exists only up to ~0.1 MPa (the melting line)
        GridTemperatures =
        [
            134.9, 140, 150, 175, 200, 225, 250, 260, 270, 280, 290, 300, 320, 340, 360, 380, 400, 410, 420, 424, 426, 430,
            450, 500, 550, 575,
        ],
        GridPressures = [10, 100, 1e3, 1e4, 3e4, 1e5, 2e5, 5e5, 1e6, 2e6, 3e6, 3.7e6, 3.8e6, 4e6, 5e6, 8e6, 1.2e7],

        // From 1 Pa (137.07 K) to 1.6 mK below Tc (Pc - 100 Pa)
        SaturationPressures = Enumerable.Range(0, 20).Select(i => Math.Exp(i * Math.Log(3.7e6) / 19))
            .Concat([3.75e6, 3.78e6, 3.79e6, Pc - 100]).ToArray(),
        // From 5 mK above the triple point to 5 mK below Tc
        SaturationTemperatures = [134.9, 137, 140, 150, 175, 200, 225, 250, 275, 300, 325, 350, 375, 400, 420, 424, 425, 425.1, 425.12],

        ExtraStates = PlantSolverStates().ToArray(),

        SaturationPressureNoise = CoolPropSaturationPressureNoise,

        // (h, s) on or near the low-pressure saturated liquid do not fix the state (see
        // UpdateHS_NearTheLowPressureSaturatedLiquid_IsIllConditioned)
        Excluded = (flash, state) => flash == "HS" && state.LiquidLike && state.P < 1e3,
    };

    // The AlfaLaval condenser and suction-gas-heater states: saturation at -30 .. +80 C (UpdateXT(1, Tcond) gives the
    // pressure), then vapour and liquid at that pressure
    private static IEnumerable<ExtraState> PlantSolverStates()
    {
        for (int celsius = -30; celsius <= 80; celsius += 10)
        {
            double tsat = celsius + 273.15;
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
                yield return ExtraState.QT("Condenser", q, tsat);

            var f = new Fluid(FluidList.R600);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(tsat));
            double psat = f.Pressure!.Pascal;
            foreach (double dt in new[] { 1.0, 2, 5, 10, 20, 40 })
                yield return ExtraState.PT("SuctionGas", psat, tsat + dt);
            foreach (double dt in new[] { 1.0, 2, 5, 10, 20 })
                yield return ExtraState.PT("Subcooled", psat, tsat - dt);
        }
    }

    // The PlantSolver flow end to end: the saturation pressure of a condensing temperature, then the vapour and liquid at it
    [TestMethod]
    public void PlantSolverFlow_MatchesSharpFluids()
    {
        foreach (double celsius in new[] { -30.0, -10, 0, 20, 40, 60, 80 })
        {
            double t = celsius + 273.15;
            var f = new Fluid(FluidList.R600);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t));
            var e = new NButane();
            e.UpdateXT(1, Temperature.FromKelvin(t));
            Assert.AreEqual(f.Pressure!.Pascal, e.Pressure.Pascal, 1e-9 * f.Pressure.Pascal, $"psat at {celsius} C");

            foreach (double dt in new[] { -10.0, -1, 1, 10, 40 })
            {
                var g = new Fluid(FluidList.R600);
                g.UpdatePT(f.Pressure, EngineeringUnits.Temperature.FromKelvins(t + dt));
                var h = new NButane();
                h.UpdatePT(e.Pressure, Temperature.FromKelvin(t + dt));
                string at = $"{celsius} C {dt:+0;-0} K";
                Assert.AreEqual(g.Density!.KilogramPerCubicMeter, h.Density.KilogramPerCubicMeter, 1e-8 * g.Density.KilogramPerCubicMeter, $"rho {at}");
                Assert.AreEqual(g.Enthalpy!.JoulePerKilogram, h.Enthalpy.JoulePerKilogram, 1e-8 * Math.Abs(g.Enthalpy.JoulePerKilogram) + 1e-3, $"h {at}");
                Assert.AreEqual(g.Cp!.JoulePerKilogramKelvin, h.Cp.JoulePerKilogramKelvin, 1e-8 * g.Cp.JoulePerKilogramKelvin, $"cp {at}");
                Assert.AreEqual(g.DynamicViscosity!.NewtonSecondPerMeterSquared, h.DynamicViscosity.PascalSecond, 1e-8 * g.DynamicViscosity.NewtonSecondPerMeterSquared, $"mu {at}");
                Assert.AreEqual(g.Conductivity!.WattPerMeterKelvin, h.Conductivity.WattPerMeterKelvin, 1e-8 * g.Conductivity.WattPerMeterKelvin, $"k {at}");
                Assert.AreEqual(dt < 0 ? Phases.Liquid : Phases.Gas, h.Phase, at);
            }
        }
    }

    // The melting line (polynomial_in_Tr, 134.895 K at 0.653 Pa to 136.2 K at 12 MPa) against CoolProp's PT rejection
    // right below and above it: CoolProp accepts liquid from 1 mK below the line, and so does NButane
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1e5, 3e5, 1e6, 3e6, 3.7e6 })
        {
            double tm = NButaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple + 0.01 && tm < 136.2, $"Tm({p} Pa) = {tm} K");
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN above Pc, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(NButaneModel.MeltingTemperature(Pressure.FromPascal(4e6)).Kelvin));
    }

    // ------------------------------------------------------------------
    // n-Butane's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp's two-phase pressure is its saturated liquid's - one pressure for both lines - and near the triple point,
    // where that liquid's rho dp/drho is 2.5 GPa against a 0.67 Pa pressure, it is ~1e-6 off the pressure the EOS gives
    // CoolProp's own saturated vapour. NButane's saturation pressure is the vapour's, at the same densities.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_SaturationPressureNearTheTriplePoint_IsTheLiquidSidePressure()
    {
        double worst = 0;
        foreach (double t in new[] { Ttriple, 135.0, 137.0, 140.0, 141.28006 })
        {
            Snapshot liquid = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot vapor = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t)));
            Assert.AreEqual(liquid.P, vapor.P, $"one pressure at {t} K");

            // The EOS's pressure of CoolProp's saturated vapour (single phase: both evaluate the EOS to ~1e-13 there)
            double pVapour = new NButane { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(vapor.D) }.Pressure.Pascal;
            worst = Math.Max(worst, Math.Abs(vapor.P / pVapour - 1));
            Assert.AreEqual(pVapour, vapor.P, CoolPropSaturationPressureNoise, $"CoolProp's psat at {t} K");

            var sat = new NButane().SolveAtT(Temperature.FromKelvin(t));
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-10 * pVapour, $"NButane's psat at {t} K");
            Assert.AreEqual(vapor.D, sat.RhomolarV.MolesPerCubicMeter * MolarMass, 1e-10 * vapor.D, $"rhoV at {t} K");
            Assert.AreEqual(liquid.D, sat.RhomolarL.MolesPerCubicMeter * MolarMass, 1e-10 * liquid.D, $"rhoL at {t} K");
        }
        Assert.IsTrue(worst > 5e-7, $"CoolProp's saturation pressure is now within {worst:E1} of its vapour's");
    }

    // CoolProp's triple-point pressure is its liquid-side saturation pressure at Ttriple, 1e-6 below the EOS's (the
    // vapour's). Its Tsat of p_triple is then 5 microK below its own Tmin, and at exactly p_triple its PQ flash reports
    // the liquid's density as the saturated vapour's. NButane's saturation temperature of p_triple is the triple point.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_TriplePointPressure_LiesBelowTheEOSDome()
    {
        var f = new Fluid(FluidList.R600);
        f.UpdatePT(EngineeringUnits.Pressure.FromBar(1), EngineeringUnits.Temperature.FromKelvins(300));
        Assert.AreEqual(Ptriple, f.LimitPressureMin!.Pascal, 1e-12 * Ptriple);

        var e = new NButane();
        double pEos = e.GetSatPressure(Temperature.FromKelvin(Ttriple)).Pascal;
        Assert.AreEqual(0.6656588871711, pEos, 1e-12);
        Assert.AreEqual(1.0e-6, pEos / Ptriple - 1, 0.05e-6);

        double tCoolProp = f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(Ptriple))!.Kelvins;
        Assert.IsTrue(tCoolProp < Ttriple - 4e-6 && tCoolProp > Ttriple - 7e-6, $"CoolProp's Tsat(p_triple) = {tCoolProp:R} K");
        Assert.AreEqual(Ttriple, e.GetSatTemperature(Pressure.FromPascal(Ptriple)).Kelvin);

        // The pressure SharpFluids reports at Ttriple is p_triple a rounding below (it rounds through decimal); there the
        // PQ flash gives the liquid's density as the saturated vapour's
        Snapshot triple = RunSharpFluids(x => x.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(Ttriple)));
        Assert.AreEqual(Ptriple, triple.P, 1e-12 * Ptriple);
        Snapshot liquidLine = RunSharpFluids(x => x.UpdatePX(EngineeringUnits.Pressure.FromPascal(triple.P), 0.0));
        Assert.AreEqual(liquidLine.D, liquidLine.GasD);
        Assert.IsTrue(liquidLine.D > 700);

        Snapshot ef = RunEngineeringFluids(x => x.UpdatePXExact(Pressure.FromPascal(Ptriple), 0.5));
        Assert.AreEqual(Ttriple, ef.T);
        Assert.AreEqual(Ptriple, ef.P);
        Assert.AreEqual(0.5, ef.Q);
        Assert.IsTrue(ef.GasD < 1e-4);
    }

    // Within ~1 mK of Tc CoolProp's PQ flash is erratic: 100 Pa below Pc (1.6 mK below Tc) it matches NButane's exact
    // PX flash to 1e-8, 63 Pa below (1 mK) it is 3e-3 off in density - its own QT flash at that temperature is not - and
    // SharpFluids reads the saturated densities of a two-phase state through it.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_SaturationWithinAMillikelvinOfTc()
    {
        Snapshot sf = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(Pc - 100), 0.0));
        Snapshot ef = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(Pc - 100), 0.0));
        Assert.AreEqual(ef.D, sf.D, 1e-8 * ef.D);

        Snapshot sfOff = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(Pc - 63), 0.0));
        Snapshot efOff = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(Pc - 63), 0.0));
        Assert.IsTrue(Math.Abs(sfOff.D / efOff.D - 1) > 1e-3, $"rhoL CoolProp {sfOff.D} vs {efOff.D}");

        // The QT flash at that temperature is on the dome (the ancillary tables, fitted to it, agree to 1e-6 there)
        Snapshot qt = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(efOff.T)));
        double table = NButaneModel.BubbleDensity(Temperature.FromKelvin(efOff.T)).MolesPerCubicMeter * MolarMass;
        Assert.AreEqual(table, qt.D, 1e-5 * table);
        Assert.AreEqual(table, efOff.D, 1e-6 * table);

        // ...but the saturated densities SharpFluids reports for that state are the PQ flash's
        Snapshot mixed = RunSharpFluids(f => f.UpdateXT(0.5, EngineeringUnits.Temperature.FromKelvins(Tc - 1e-3)));
        Assert.IsTrue(Math.Abs(mixed.LiqD / table - 1) > 1e-3, $"LiquidDensity {mixed.LiqD} vs {table}");
    }

    // CoolProp's TS (and HS, which it solves through TS) flash resolves the pressure of a dilute gas to ~3e-6 at 1 Pa
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_UpdateTS_InADiluteGas_ResolvesThePressureTo3e6()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1), EngineeringUnits.Temperature.FromKelvins(450)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(450), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsTrue(Math.Abs(ts.P - 1) > 1e-6, $"p = {ts.P:R} Pa");
        Assert.AreEqual(1.0, ts.P, 1e-5);

        Snapshot ef = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(450), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.AreEqual(1.0, ef.P, 1e-9);
    }

    // 1 K below Tc CoolProp's DT flash at its own saturated vapour density says phase Gas but quality 1 (at 400 and
    // 420 K the same state is Gas with quality -1). NButane: on the saturation line, quality 1.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_UpdateDT_SaturatedVapourNearTc_IsGasWithQualityOne()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(424)));
        Snapshot sf = RunSharpFluids(f => f.UpdateDT(EngineeringUnits.Density.FromKilogramPerCubicMeter(sat.D), EngineeringUnits.Temperature.FromKelvins(424)));
        Assert.AreEqual((int)Phases.Gas, sf.Phase);
        Assert.AreEqual(1.0, sf.Q);
        Assert.AreEqual(sf.D, sf.LiqD);

        Snapshot ef = RunEngineeringFluids(e => e.UpdateDT(Density.FromKilogramPerCubicMeter(sat.D), Temperature.FromKelvin(424)));
        Assert.AreEqual((int)Phases.Twophase, ef.Phase);
        Assert.AreEqual(1.0, ef.Q, 1e-9);
        Assert.AreEqual(sat.P, ef.P, 1e-9 * sat.P);
    }

    // Not a defect: (h, s) on the saturated liquid line at 1 Pa fix the temperature only to dh / (v dpsat/dT), with
    // v dpsat/dT = 2e-4 J/kg/K. CoolProp's HS flash and NButane's both meet h and s to 1e-9, at qualities 2e-9 and 3e-8
    // whose densities (vV/vL = 2e7) are 2.5% and 30% below the saturated liquid's. So HS is not compared there.
    [TestMethod]
    public void UpdateHS_NearTheLowPressureSaturatedLiquid_IsIllConditioned()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(1), 0.0));
        Snapshot sf = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(sat.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Snapshot ef = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(sat.H), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        foreach (Snapshot s in new[] { sf, ef })
        {
            Assert.AreEqual(sat.H, s.H, 1e-9 * Math.Abs(sat.H));
            Assert.AreEqual(sat.S, s.S, 1e-9 * Math.Abs(sat.S));
            Assert.AreEqual(sat.T, s.T, 1e-4);
        }
        Assert.IsTrue(Math.Abs(sf.D / sat.D - 1) > 1e-3, $"CoolProp: {sf.D} vs {sat.D} kg/m3");

        // At 10 kPa the same inputs are well posed: both land on the saturated liquid
        Snapshot sat10k = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(1e4), 0.0));
        Snapshot ef10k = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(sat10k.H), SpecificEntropy.FromJoulePerKilogramKelvin(sat10k.S)));
        Assert.AreEqual(sat10k.D, ef10k.D, 1e-6 * sat10k.D);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for n-butane too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NButane_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.R600);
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
