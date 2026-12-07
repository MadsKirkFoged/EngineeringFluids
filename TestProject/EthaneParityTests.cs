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

// Ethane (R170, Buecker-Wagner 2006, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has the states of a low-temperature (cascade) stage:
//  - Condenser: two-phase at -100 .. +20 C saturation, q = 0, 0.5, 1 (UpdateXT(1, Tsat) is how a unit gets its
//    saturation pressure);
//  - SuctionGas and Subcooled: superheated vapour 1 - 40 K above and subcooled liquid 1 - 20 K below those saturation
//    temperatures, at their saturation pressures (UpdatePT, then UpdatePH and the rest at those states).
//
// Ethane's dome is wide: 1.14 Pa at the triple point (90.368 K), where vV/vL is 1.4e7. Its own SharpFluids/CoolProp
// behaviour, each pinned by a Known* test below:
//  - CoolProp's triple-point pressure (p_triple 1.1421076 Pa, the range's lower end) is 4.2e-7 below the EOS's own
//    saturation pressure at Ttriple (1.1421081 Pa): CoolProp's Tsat there is 1.3 microK below Ttriple, Ethane's is
//    Ttriple. GetSatTemperature is compared from just above the EOS's pressure (SaturationCheckPmin).
//  - CoolProp 8's saturation pressure is its superancillary's, which near the triple point is up to 8.3e-8 Pa below the
//    pressure the EOS gives its own (right) saturated densities: 7.3e-8 at the triple point, 6.7e-9 at 100 K. Ethane's
//    is the dome's, so GetSatPressure, GetSatTemperature and two-phase pressures are compared to at least that
//    resolution (SaturationPressureNoise).
//  - Above Pc, CoolProp's DP flash of a cold compressed liquid (92 - 96.5 K) answers a state at ~72 K - below the triple
//    point and the melting line - where the EOS, extrapolated, has a second root on the isochore. Ethane finds the state
//    the inputs came from. DP is not compared there (Excluded).
//  - Not a defect, but no comparison either: (h, s) on or near the saturated liquid below 1 kPa fix the temperature
//    only to dh / (v dpsat/dT) - CoolProp and Ethane both meet h and s to 1e-9, at states whose densities differ by up
//    to 30 % at 2 Pa. HS is not compared there (Excluded).
[TestClass]
public sealed class EthaneParityTests : FluidParityTests<EthaneParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: the critical point located on the EOS (305.3220000000155 K,
    // 4872199.978 Pa; the fluid file tabulates 305.322 K and 4872200 Pa) and the triple point
    private static readonly double Tc = EthaneModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = EthaneModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = EthaneModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = EthaneModel.TripleLiquid.Pressure.Pascal;
    private const double MolarMass = 0.03006904;

    // CoolProp 8's saturation pressure near the triple point, off the dome by up to 8.3e-8 Pa, with headroom
    private const double CoolPropSaturationPressureNoise = 1.5e-7;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "Ethane",
        SharpFluids = FluidList.Ethane,
        Create = () => new Ethane(),
        Names = ["Ethane", "R170", "n-C2H6"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = EthaneModel.Critical.MolarDensity.MolesPerCubicMeter * EthaneModel.MolarMass.KilogramPerMole, // 206.2 kg/m3
        Tmax = 675,
        Pmax = 9e8,
        MolarMass = MolarMass,

        // 90.373 K is 5 mK above the triple point (RangeEdge); the melting line runs from there to 900 MPa at 187 K
        GridTemperatures =
        [
            90.373, 95, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 290, 300, 304, 306, 310, 330, 360, 400, 500, 600, 675,
        ],
        GridPressures = [10, 100, 1e3, 1e4, 1e5, 3e5, 1e6, 2e6, 3e6, 4e6, 4.8e6, 4.9e6, 5e6, 6e6, 1e7, 3e7, 1e8, 3e8, 9e8],

        // From 2 Pa (91.7 K) to 1.1 mK below Tc (Pc - 100 Pa)
        SaturationPressures = Enumerable.Range(0, 20).Select(i => 2 * Math.Exp(i * Math.Log(4.8e6 / 2) / 19))
            .Concat([4.85e6, 4.865e6, 4.87e6, Pc - 100]).ToArray(),
        // From 5 mK above the triple point to 5 mK below Tc
        SaturationTemperatures = [90.373, 92, 95, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 300, 304, 305, 305.3, 305.317],

        ExtraStates = LowTemperatureStageStates().ToArray(),

        // GetSatTemperature from just above the EOS's own saturation pressure at the triple point (1.1421081 Pa): below
        // it, at p_triple 4.2e-7 lower, CoolProp's Tsat is 1.3 microK below Ttriple and Ethane's is Ttriple
        // (KnownSharpFluidsBehaviour_Ethane_TriplePointPressure_LiesBelowTheEOSDome)
        SaturationCheckPmin = 1.1421082,

        // (KnownCoolPropDefect_Ethane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities)
        SaturationPressureNoise = CoolPropSaturationPressureNoise,

        Excluded = (flash, state) =>
            // CoolProp's DP flash of a cold compressed liquid lands below the triple point
            // (KnownCoolPropDefect_Ethane_UpdateDP_OfAColdCompressedLiquid_LandsBelowTheTriplePoint)
            (flash == "DP" && state.T < 97 && state.P >= Pc)
            // (h, s) on or near the low-pressure saturated liquid do not fix the state
            // (UpdateHS_NearTheLowPressureSaturatedLiquid_IsIllConditioned)
            || (flash == "HS" && state.LiquidLike && state.P < 1e3),
    };

    // A low-temperature stage: saturation at -100 .. +20 C (UpdateXT(1, Tsat) gives the pressure), then vapour and liquid
    // at that pressure
    private static IEnumerable<ExtraState> LowTemperatureStageStates()
    {
        for (int celsius = -100; celsius <= 20; celsius += 10)
        {
            double tsat = celsius + 273.15;
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
                yield return ExtraState.QT("Condenser", q, tsat);

            var f = new Fluid(FluidList.Ethane);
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
        foreach (double celsius in new[] { -100.0, -80, -60, -40, -20, 0, 20 })
        {
            double t = celsius + 273.15;
            var f = new Fluid(FluidList.Ethane);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t));
            var e = new Ethane();
            e.UpdateXT(1, Temperature.FromKelvin(t));
            Assert.AreEqual(f.Pressure!.Pascal, e.Pressure.Pascal, 1e-9 * f.Pressure.Pascal, $"psat at {celsius} C");

            foreach (double dt in new[] { -10.0, -1, 1, 10, 40 })
            {
                var g = new Fluid(FluidList.Ethane);
                g.UpdatePT(f.Pressure, EngineeringUnits.Temperature.FromKelvins(t + dt));
                var h = new Ethane();
                h.UpdatePT(e.Pressure, Temperature.FromKelvin(t + dt));
                string at = $"{celsius} C {dt:+0;-0} K";
                Assert.AreEqual(g.Density!.KilogramPerCubicMeter, h.Density.KilogramPerCubicMeter, 1e-8 * g.Density.KilogramPerCubicMeter, $"rho {at}");
                Assert.AreEqual(g.Enthalpy!.JoulePerKilogram, h.Enthalpy.JoulePerKilogram, 1e-8 * Math.Abs(g.Enthalpy.JoulePerKilogram) + 1e-3, $"h {at}");
                Assert.AreEqual(g.Cp!.JoulePerKilogramKelvin, h.Cp.JoulePerKilogramKelvin, 1e-8 * g.Cp.JoulePerKilogramKelvin, $"cp {at}");
                Assert.AreEqual(g.DynamicViscosity!.NewtonSecondPerMeterSquared, h.DynamicViscosity.PascalSecond, 1e-8 * g.DynamicViscosity.NewtonSecondPerMeterSquared, $"mu {at}");
                Assert.AreEqual(g.Conductivity!.WattPerMeterKelvin, h.Conductivity.WattPerMeterKelvin, 1e-8 * g.Conductivity.WattPerMeterKelvin, $"k {at}");
                // (at the warm end the vapour 40 K above saturation is above Tc, and so supercritical gas)
                Assert.AreEqual(dt < 0 ? Phases.Liquid : t + dt > Tc ? Phases.SupercriticalGas : Phases.Gas, h.Phase, at);
            }
        }
    }

    // The melting line (polynomial_in_Tr, 90.368 K at 1.14 Pa to 190 K at 978 MPa) against CoolProp's PT rejection right
    // below and above it, below and above Pc: CoolProp accepts liquid from 1 mK below the line, and so does Ethane
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1e5, 1e6, 4e6, 6e6, 3e7, 1e8, 3e8, 9e8 })
        {
            double tm = EthaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple + 0.01 && tm < 190, $"Tm({p} Pa) = {tm} K");
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN below p_triple, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(EthaneModel.MeltingTemperature(Pressure.FromPascal(0.5)).Kelvin));
    }

    // ------------------------------------------------------------------
    // Ethane's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp's triple-point pressure (p_triple of the fluid file) is 4.2e-7 below the EOS's own saturation pressure at
    // Ttriple: its Tsat of p_triple is 1.3 microK below its own Tmin. Ethane's saturation temperature of p_triple is the
    // triple point (to the 2.4e-12 K at which its saturation-temperature table starts). CoolProp 8's saturation pressure
    // at Ttriple - its superancillary's - is the EOS's to 7.3e-8, and its PQ flash there finds the dome.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Ethane_TriplePointPressure_LiesBelowTheEOSDome()
    {
        var f = new Fluid(FluidList.Ethane);
        f.UpdatePT(EngineeringUnits.Pressure.FromBar(1), EngineeringUnits.Temperature.FromKelvins(300));
        double pTriple = f.LimitPressureMin!.Pascal;
        Assert.AreEqual(Ptriple, pTriple, 1e-14 * Ptriple);

        var e = new Ethane();
        double pEos = e.GetSatPressure(Temperature.FromKelvin(Ttriple)).Pascal;
        Assert.AreEqual(1.1421081151325, pEos, 1e-12);
        Assert.AreEqual(4.2e-7, pEos / Ptriple - 1, 0.05e-7);

        double tCoolProp = f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(pTriple))!.Kelvins;
        Assert.IsTrue(tCoolProp < Ttriple - 1e-6 && tCoolProp > Ttriple - 2e-6, $"CoolProp's Tsat(p_triple) = {tCoolProp:R} K");
        Assert.AreEqual(Ttriple, e.GetSatTemperature(Pressure.FromPascal(Ptriple)).Kelvin, 1e-11);

        Snapshot triple = RunSharpFluids(x => x.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(Ttriple)));
        Assert.AreEqual(pEos, triple.P, 1e-7 * pEos);
        Snapshot liquidLine = RunSharpFluids(x => x.UpdatePX(EngineeringUnits.Pressure.FromPascal(triple.P), 0.0));
        Assert.IsTrue(liquidLine.D > 600);
        Assert.IsTrue(liquidLine.GasD < 1e-4);

        Snapshot ef = RunEngineeringFluids(x => x.UpdatePXExact(Pressure.FromPascal(Ptriple), 0.5));
        Assert.AreEqual(Ttriple, ef.T, 1e-11);
        Assert.AreEqual(Ptriple, ef.P);
        Assert.AreEqual(0.5, ef.Q);
        Assert.IsTrue(ef.GasD < 1e-4);
    }

    // CoolProp 8's two-phase pressure is its superancillary's, one pressure for both lines, and near the triple point it is
    // below the pressure the EOS gives CoolProp's own saturated vapour - whose density is right, to 1e-11 - by 7.3e-8 at
    // the triple point (8.3e-8 Pa) and 6.7e-9 at 100 K. Ethane's saturation pressure is the vapour's, at the same
    // densities.
    [TestMethod]
    public void KnownCoolPropDefect_Ethane_SaturationPressureNearTheTriplePoint_IsOffItsOwnDensities()
    {
        double worst = 0;
        foreach (double t in new[] { Ttriple, 90.373, 92.0, 95.0, 100.0, 110.0 })
        {
            Snapshot liquid = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot vapor = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t)));
            Assert.AreEqual(liquid.P, vapor.P, $"one pressure at {t} K");

            // The EOS's pressure of CoolProp's saturated vapour (single phase: both evaluate the EOS to ~1e-13 there)
            double pVapour = new Ethane { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(vapor.D) }.Pressure.Pascal;
            worst = Math.Max(worst, Math.Abs(vapor.P / pVapour - 1));
            Assert.AreEqual(pVapour, vapor.P, CoolPropSaturationPressureNoise, $"CoolProp's psat at {t} K");

            var sat = new Ethane().SolveAtT(Temperature.FromKelvin(t));
            Assert.AreEqual(pVapour, sat.Psat.Pascal, 1e-10 * pVapour, $"Ethane's psat at {t} K");
            Assert.AreEqual(vapor.D, sat.RhomolarV.MolesPerCubicMeter * MolarMass, 1e-10 * vapor.D, $"rhoV at {t} K");
            Assert.AreEqual(liquid.D, sat.RhomolarL.MolesPerCubicMeter * MolarMass, 1e-10 * liquid.D, $"rhoL at {t} K");
        }
        Assert.IsTrue(worst > 5e-8, $"CoolProp's saturation pressure is now within {worst:E1} of its vapour's");
    }

    // Above Pc CoolProp's DP flash of a cold compressed liquid (92 - 96.5 K) answers a state at ~72 K, 18 K below the
    // triple point and below the melting line: the EOS, extrapolated there, has a second root on the isochore (the
    // pressure of 648.3 kg/m3 falls from +5 MPa at 72 K to -39 MPa at 78 K and rises again to +5 MPa at 95 K), and
    // CoolProp's answer has no sound speed (NaN). Below Pc - where it brackets from the saturation state - and from 97 K
    // it finds the right state. Ethane finds the state the inputs came from.
    [TestMethod]
    public void KnownCoolPropDefect_Ethane_UpdateDP_OfAColdCompressedLiquid_LandsBelowTheTriplePoint()
    {
        foreach (double p in new[] { 4.9e6, 1e7 })
        {
            Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(95)));
            Snapshot sf = RunSharpFluids(f => f.UpdateDP(EngineeringUnits.Density.FromKilogramPerCubicMeter(pt.D), EngineeringUnits.Pressure.FromPascal(p)));
            Assert.IsFalse(sf.Failed, $"{p} Pa");
            Assert.IsTrue(sf.T < Ttriple - 15, $"CoolProp's DP at {p} Pa: T = {sf.T} K");
            Assert.IsTrue(double.IsNaN(sf.W), $"CoolProp's sound speed at {p} Pa: {sf.W}");

            Snapshot ef = RunEngineeringFluids(e => e.UpdateDP(Density.FromKilogramPerCubicMeter(pt.D), Pressure.FromPascal(p)));
            Assert.AreEqual(95, ef.T, 1e-7, $"{p} Pa");
            Assert.AreEqual(pt.H, ef.H, 1e-8 * Math.Abs(pt.H), $"{p} Pa");
        }

        // From 97 K CoolProp is right again
        Snapshot pt97 = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(5e6), EngineeringUnits.Temperature.FromKelvins(97)));
        Snapshot sf97 = RunSharpFluids(f => f.UpdateDP(EngineeringUnits.Density.FromKilogramPerCubicMeter(pt97.D), EngineeringUnits.Pressure.FromPascal(5e6)));
        Assert.AreEqual(97, sf97.T, 1e-7);
    }

    // Not a defect: (h, s) on the saturated liquid line at 2 Pa fix the temperature only to dh / (v dpsat/dT). CoolProp's
    // HS flash and Ethane's both meet h and s to 1e-9 - CoolProp 8's on the saturated liquid itself, Ethane's at a tiny
    // quality whose density (vV/vL = 1e7) is far below it. So HS is not compared there.
    [TestMethod]
    public void UpdateHS_NearTheLowPressureSaturatedLiquid_IsIllConditioned()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(2), 0.0));
        Snapshot sf = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(sat.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Snapshot ef = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(sat.H), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        foreach (Snapshot s in new[] { sf, ef })
        {
            Assert.AreEqual(sat.H, s.H, 1e-9 * Math.Abs(sat.H));
            Assert.AreEqual(sat.S, s.S, 1e-9 * Math.Abs(sat.S));
            Assert.AreEqual(sat.T, s.T, 1e-4);
        }
        Assert.IsTrue(Math.Abs(sf.D / ef.D - 1) > 1e-3, $"CoolProp {sf.D} vs Ethane {ef.D} kg/m3");

        // At 10 kPa the same inputs are well posed: both land on the saturated liquid
        Snapshot sat10k = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(1e4), 0.0));
        Snapshot ef10k = RunEngineeringFluids(e => e.UpdateHS(Enthalpy.FromJoulePerKilogram(sat10k.H), SpecificEntropy.FromJoulePerKilogramKelvin(sat10k.S)));
        Assert.AreEqual(sat10k.D, ef10k.D, 1e-6 * sat10k.D);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for ethane too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Ethane_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.Ethane);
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
