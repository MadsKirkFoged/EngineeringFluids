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

// n-Pentane (R601, Thol et al. 2019, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has the states of a heat pump or ORC:
//  - Condenser: two-phase at -30 .. +120 C saturation, q = 0, 0.5, 1 (UpdateXT(1, Tsat) is how a unit gets its
//    saturation pressure);
//  - SuctionGas and Subcooled: superheated vapour 1 - 40 K above and subcooled liquid 1 - 20 K below those saturation
//    temperatures, at their saturation pressures (UpdatePT, then UpdatePH and the rest at those states).
//
// n-Pentane's dome is very wide: 0.078 Pa at the triple point (143.47 K), where vV/vL is 1.6e8. Its own
// SharpFluids/CoolProp behaviour, each pinned by a Known* test below:
//  - CoolProp 8's saturation pressure is its superancillary's, which near the triple point is up to 7.5e-8 Pa off the
//    pressure the EOS gives its own (right) saturated densities: 9.6e-7 at the triple point, 2.6e-7 at 150 K, 4.5e-8 at
//    160 K, 2.5e-9 at 180 K. NPentane's is the dome's. So GetSatPressure, GetSatTemperature and two-phase pressures are
//    compared to at least that resolution (SaturationPressureNoise), and the two-phase reference states - whose inputs
//    mix CoolProp's pressure with its densities - start at 180 K (23 Pa).
//  - CoolProp's TS flash resolves the pressure of a dilute gas to 5e-7 at 10 Pa (650 K): TS of gas is compared from
//    100 Pa (Excluded).
//  - Not a defect, but no comparison either: (h, s) on or near the saturated liquid below 1 kPa fix the temperature
//    only to dh / (v dpsat/dT). HS is not compared there (Excluded).
[TestClass]
public sealed class NPentaneParityTests : FluidParityTests<NPentaneParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: the critical point located on the EOS (469.69999987 K,
    // 3367518.984 Pa; the EOS's reducing temperature is 469.7 K) and the triple point
    private static readonly double Tc = NPentaneModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = NPentaneModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = NPentaneModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = NPentaneModel.TripleLiquid.Pressure.Pascal;
    private const double MolarMass = 0.07214878;

    // CoolProp 8's saturation pressure near the triple point, off the dome by up to 7.5e-8 Pa, with headroom
    private const double CoolPropSaturationPressureNoise = 1.5e-7;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "n-Pentane",
        SharpFluids = FluidList.nPentane,
        Create = () => new NPentane(),
        Names = ["n-Pentane", "nPentane", "Pentane", "R601", "NC5H12", "n-C5H12"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = NPentaneModel.Critical.MolarDensity.MolesPerCubicMeter * NPentaneModel.MolarMass.KilogramPerMole, // 231.6 kg/m3
        Tmax = 650,
        Pmax = 7.8e8,
        MolarMass = MolarMass,

        // 143.475 K is 5 mK above the triple point (RangeEdge); the melting line runs from there to 780 MPa at 230 K
        GridTemperatures =
        [
            143.475, 150, 160, 180, 200, 225, 250, 275, 300, 325, 350, 375, 400, 425, 450, 460, 468, 471, 475, 500, 550, 600,
            650,
        ],
        GridPressures = [10, 100, 1e3, 1e4, 3e4, 1e5, 2e5, 5e5, 1e6, 2e6, 3e6, 3.3e6, 3.4e6, 4e6, 5e6, 1e7, 3e7, 1e8, 3e8, 7.8e8],

        // From 20 Pa (178.5 K, where CoolProp's saturation pressure is 3e-9 off the dome) to 3 mK below Tc (Pc - 100 Pa)
        SaturationPressures = Enumerable.Range(0, 20).Select(i => Math.Exp(Math.Log(20) + i * (Math.Log(3.3e6) - Math.Log(20)) / 19))
            .Concat([3.34e6, 3.36e6, 3.365e6, Pc - 100]).ToArray(),
        // From 180 K to 5 mK below Tc
        SaturationTemperatures = [180, 200, 225, 250, 275, 300, 325, 350, 375, 400, 425, 450, 465, 469, 469.6, 469.695],

        ExtraStates = HeatPumpStates().ToArray(),

        // (KnownCoolPropDefect_NPentane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities)
        SaturationPressureNoise = CoolPropSaturationPressureNoise,

        Excluded = (flash, state) =>
            // CoolProp's TS flash leaves a dilute gas's pressure 5e-7 off at 10 Pa
            // (KnownSharpFluidsBehaviour_NPentane_UpdateTS_InADiluteGas_ResolvesThePressureTo5e7)
            (flash == "TS" && !state.LiquidLike && !state.TwoPhase && state.P < 100)
            // (h, s) on or near the low-pressure saturated liquid do not fix the state
            // (UpdateHS_NearTheLowPressureSaturatedLiquid_IsIllConditioned)
            || (flash == "HS" && state.LiquidLike && state.P < 1e3),
    };

    // A heat pump or ORC: saturation at -30 .. +120 C (UpdateXT(1, Tsat) gives the pressure), then vapour and liquid at
    // that pressure
    private static IEnumerable<ExtraState> HeatPumpStates()
    {
        for (int celsius = -30; celsius <= 120; celsius += 10)
        {
            double tsat = celsius + 273.15;
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
                yield return ExtraState.QT("Condenser", q, tsat);

            var f = new Fluid(FluidList.nPentane);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(tsat));
            double psat = f.Pressure!.Pascal;
            foreach (double dt in new[] { 1.0, 2, 5, 10, 20, 40 })
                yield return ExtraState.PT("SuctionGas", psat, tsat + dt);
            foreach (double dt in new[] { 1.0, 2, 5, 10, 20 })
                yield return ExtraState.PT("Subcooled", psat, tsat - dt);
        }
    }

    // The flow of a unit end to end: the saturation pressure of a condensing temperature, then the vapour and liquid at it
    [TestMethod]
    public void SaturationThenSinglePhaseFlow_MatchesSharpFluids()
    {
        foreach (double celsius in new[] { -30.0, 0, 30, 60, 90, 120 })
        {
            double t = celsius + 273.15;
            var f = new Fluid(FluidList.nPentane);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t));
            var e = new NPentane();
            e.UpdateXT(1, Temperature.FromKelvin(t));
            Assert.AreEqual(f.Pressure!.Pascal, e.Pressure.Pascal, 1e-9 * f.Pressure.Pascal, $"psat at {celsius} C");

            foreach (double dt in new[] { -10.0, -1, 1, 10, 40 })
            {
                var g = new Fluid(FluidList.nPentane);
                g.UpdatePT(f.Pressure, EngineeringUnits.Temperature.FromKelvins(t + dt));
                var h = new NPentane();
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

    // The melting line (Simon, 143.47 K to 230.3 K at 780 MPa) against CoolProp's PT rejection right below and above
    // it, below and above Pc: CoolProp accepts liquid from 1 mK below the line, and so does NPentane
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1e5, 1e6, 3e6, 5e6, 3e7, 1e8, 3e8, 7.8e8 })
        {
            double tm = NPentaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple + 0.01 && tm < 230.3, $"Tm({p} Pa) = {tm} K");
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN below p_triple, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(NPentaneModel.MeltingTemperature(Pressure.FromPascal(0.05)).Kelvin));
    }

    // ------------------------------------------------------------------
    // n-Pentane's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp 8's two-phase pressure is its superancillary's, one pressure for both lines, and near the triple point it is
    // off the pressure the EOS gives CoolProp's own saturated vapour - whose density is right, to 1e-10 - by 9.6e-7 at the
    // triple point (7.5e-8 Pa), 2.6e-7 at 150 K and 2.5e-9 at 180 K. NPentane's saturation pressure is the vapour's, at
    // the same densities.
    [TestMethod]
    public void KnownCoolPropDefect_NPentane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities()
    {
        double worst = 0, worstAbsolute = 0;
        foreach (double t in new[] { Ttriple, 143.475, 146.0, 150.0, 160.0, 180.0 })
        {
            Snapshot liquid = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot vapor = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t)));
            Assert.AreEqual(liquid.P, vapor.P, $"one pressure at {t} K");

            // The EOS's pressure of CoolProp's saturated vapour (single phase: both evaluate the EOS to ~1e-13 there)
            double pVapour = new NPentane { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(vapor.D) }.Pressure.Pascal;
            worst = Math.Max(worst, Math.Abs(vapor.P / pVapour - 1));
            worstAbsolute = Math.Max(worstAbsolute, Math.Abs(vapor.P - pVapour));
            Assert.AreEqual(pVapour, vapor.P, CoolPropSaturationPressureNoise, $"CoolProp's psat at {t} K");

            var sat = new NPentane().SolveAtT(Temperature.FromKelvin(t));
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-10 * pVapour, $"NPentane's psat at {t} K");
            Assert.AreEqual(vapor.D, sat.RhomolarV.MolesPerCubicMeter * MolarMass, 1e-10 * vapor.D, $"rhoV at {t} K");
            Assert.AreEqual(liquid.D, sat.RhomolarL.MolesPerCubicMeter * MolarMass, 1e-10 * liquid.D, $"rhoL at {t} K");
        }
        Assert.IsTrue(worst > 5e-7, $"CoolProp's saturation pressure is now within {worst:E1} of its vapour's");
        Assert.IsTrue(worstAbsolute > 5e-8, $"CoolProp's saturation pressure is now within {worstAbsolute:E1} Pa of its vapour's");
    }

    // CoolProp's TS flash resolves the pressure of a dilute gas to ~5e-7 at 10 Pa and 650 K (n-butane's: 1.4e-7)
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NPentane_UpdateTS_InADiluteGas_ResolvesThePressureTo5e7()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(10), EngineeringUnits.Temperature.FromKelvins(650)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(650), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsTrue(Math.Abs(ts.P / 10 - 1) > 3e-7, $"p = {ts.P:R} Pa");
        Assert.AreEqual(10.0, ts.P, 1e-4);

        Snapshot ef = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(650), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.AreEqual(10.0, ef.P, 1e-8);
    }

    // Not a defect: (h, s) on the saturated liquid line at 1 Pa fix the temperature only to dh / (v dpsat/dT). CoolProp's
    // HS flash and NPentane's both meet h and s to 1e-9, at states far apart in density (vV/vL = 1e7 at 1 Pa). So HS is
    // not compared there.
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
        Assert.IsTrue(Math.Abs(sf.D / ef.D - 1) > 1e-3, $"CoolProp {sf.D} vs NPentane {ef.D} kg/m3");

        // At 10 kPa the same inputs are well posed: both land on the saturated liquid
        Snapshot sat10k = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(1e4), 0.0));
        Snapshot ef10k = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(sat10k.H), SpecificEntropy.FromJoulePerKilogramKelvin(sat10k.S)));
        Assert.AreEqual(sat10k.D, ef10k.D, 1e-6 * sat10k.D);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for n-pentane too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NPentane_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.nPentane);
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
