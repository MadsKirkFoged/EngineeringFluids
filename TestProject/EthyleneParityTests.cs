using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// Ethylene (R1150, Smukala et al. 2000, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has the states of a low-temperature (cascade) stage:
//  - Condenser: two-phase at -100 .. 0 C saturation, q = 0, 0.5, 1 (UpdateXT(1, Tsat) is how a unit gets its saturation
//    pressure);
//  - SuctionGas and Subcooled: superheated vapour 1 - 40 K above and subcooled liquid 1 - 20 K below those saturation
//    temperatures, at their saturation pressures (UpdatePT, then UpdatePH and the rest at those states).
//
// Ethylene's dome runs from 122 Pa at the triple point (103.989 K) to 5.04 MPa at 282.35 K. Its own SharpFluids/CoolProp
// behaviour, pinned by a Known* test below:
//  - CoolProp 8.0.0's fluid file has no TRANSPORT block: CoolProp has no viscosity or thermal conductivity for ethylene,
//    and SharpFluids reports 0 for them (and for the Prandtl number). Ethylene's are NaN. They are not compared
//    (HasTransport = false); the surface tension (Mulero) is.
[TestClass]
public sealed class EthyleneParityTests : FluidParityTests<EthyleneParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: the critical point located on the EOS (282.35 K, 5041692.17 Pa -
    // 2.1e-5 below the 5041800 Pa the fluid file tabulates) and the triple point
    private static readonly double Tc = EthyleneModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = EthyleneModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = EthyleneModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = EthyleneModel.TripleLiquid.Pressure.Pascal;
    private const double MolarMass = 0.02805376;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "Ethylene",
        SharpFluids = FluidList.Ethylene,
        Create = () => new Ethylene(),
        Names = ["Ethylene", "R1150"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = EthyleneModel.Critical.MolarDensity.MolesPerCubicMeter * EthyleneModel.MolarMass.KilogramPerMole, // 214.2 kg/m3
        Tmax = 450,
        Pmax = 3e8,
        MolarMass = MolarMass,

        // 103.994 K is 5 mK above the triple point (RangeEdge); the melting line runs from there to 300 MPa at 188.7 K
        GridTemperatures =
        [
            103.994, 110, 120, 140, 160, 180, 200, 220, 240, 260, 270, 278, 281, 283, 285, 290, 300, 330, 360, 400, 450,
        ],
        GridPressures = [200, 1e3, 1e4, 1e5, 3e5, 1e6, 2e6, 3e6, 4e6, 4.9e6, 5e6, 5.1e6, 6e6, 1e7, 3e7, 1e8, 3e8],

        // From 200 Pa (105.6 K) to 1.6 mK below Tc (Pc - 100 Pa)
        SaturationPressures = Enumerable.Range(0, 20).Select(i => Math.Exp(Math.Log(200) + i * (Math.Log(4.9e6) - Math.Log(200)) / 19))
            .Concat([5.0e6, 5.03e6, 5.04e6, Pc - 100]).ToArray(),
        // From 5 mK above the triple point to 5 mK below Tc
        SaturationTemperatures = [103.994, 105, 110, 120, 140, 160, 180, 200, 220, 240, 260, 270, 278, 281, 282, 282.3, 282.345],

        ExtraStates = LowTemperatureStageStates().ToArray(),

        // CoolProp has no transport for ethylene (KnownSharpFluidsBehaviour_Ethylene_HasNoViscosityOrConductivity)
        HasTransport = false,
    };

    // A low-temperature stage: saturation at -100 .. 0 C (UpdateXT(1, Tsat) gives the pressure), then vapour and liquid at
    // that pressure
    private static IEnumerable<ExtraState> LowTemperatureStageStates()
    {
        for (int celsius = -100; celsius <= 0; celsius += 10)
        {
            double tsat = celsius + 273.15;
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
                yield return ExtraState.QT("Condenser", q, tsat);

            var f = new Fluid(FluidList.Ethylene);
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
        foreach (double celsius in new[] { -100.0, -80, -60, -40, -20, 0 })
        {
            double t = celsius + 273.15;
            var f = new Fluid(FluidList.Ethylene);
            f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t));
            var e = new Ethylene();
            e.UpdateXT(1, Temperature.FromKelvin(t));
            Assert.AreEqual(f.Pressure!.Pascal, e.Pressure.Pascal, 1e-9 * f.Pressure.Pascal, $"psat at {celsius} C");

            foreach (double dt in new[] { -10.0, -1, 1, 10, 40 })
            {
                var g = new Fluid(FluidList.Ethylene);
                g.UpdatePT(f.Pressure, EngineeringUnits.Temperature.FromKelvins(t + dt));
                var h = new Ethylene();
                h.UpdatePT(e.Pressure, Temperature.FromKelvin(t + dt));
                string at = $"{celsius} C {dt:+0;-0} K";
                Assert.AreEqual(g.Density!.KilogramPerCubicMeter, h.Density.KilogramPerCubicMeter, 1e-8 * g.Density.KilogramPerCubicMeter, $"rho {at}");
                Assert.AreEqual(g.Enthalpy!.JoulePerKilogram, h.Enthalpy.JoulePerKilogram, 1e-8 * Math.Abs(g.Enthalpy.JoulePerKilogram) + 1e-3, $"h {at}");
                Assert.AreEqual(g.Cp!.JoulePerKilogramKelvin, h.Cp.JoulePerKilogramKelvin, 1e-8 * g.Cp.JoulePerKilogramKelvin, $"cp {at}");
                Assert.AreEqual(g.SoundSpeed!.MeterPerSecond, h.SoundSpeed.MeterPerSecond, 1e-8 * g.SoundSpeed.MeterPerSecond, $"w {at}");
                // (the vapour 40 K above saturation at the warm end is above Tc, and so supercritical gas)
                Assert.AreEqual(dt < 0 ? Phases.Liquid : t + dt > Tc ? Phases.SupercriticalGas : Phases.Gas, h.Phase, at);
            }
        }
    }

    // The melting line (polynomial_in_Tr in two segments, 103.989 K at 122.65 Pa to 110.369 K at 46.8 MPa and on to 190 K)
    // against CoolProp's PT rejection right below and above it, below and above Pc: CoolProp accepts liquid from 1 mK below
    // the line, and so does Ethylene
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1e5, 1e6, 4e6, 6e6, 3e7, 1e8, 3e8 })
        {
            double tm = EthyleneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple && tm < 190, $"Tm({p} Pa) = {tm} K");
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN below p_triple, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(EthyleneModel.MeltingTemperature(Pressure.FromPascal(100)).Kelvin));
    }

    // ------------------------------------------------------------------
    // Ethylene's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp 8.0.0's Ethylene.json has no TRANSPORT block, so CoolProp has no viscosity or conductivity for ethylene:
    // SharpFluids reports 0 for both (and for the Prandtl number) in single phase and in two-phase. Ethylene's are NaN -
    // there is none - and its surface tension is CoolProp's (Mulero).
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Ethylene_HasNoViscosityOrConductivity()
    {
        var f = new Fluid(FluidList.Ethylene);
        var e = new Ethylene();
        f.UpdatePT(EngineeringUnits.Pressure.FromBar(10), EngineeringUnits.Temperature.FromKelvins(300));
        e.UpdatePT(Pressure.FromBar(10), Temperature.FromKelvin(300));
        Assert.AreEqual(0, f.DynamicViscosity!.NewtonSecondPerMeterSquared);
        Assert.AreEqual(0, f.Conductivity!.WattPerMeterKelvin);
        Assert.AreEqual(0, f.Prandtl);
        Assert.IsTrue(double.IsNaN(e.DynamicViscosity.PascalSecond));
        Assert.IsTrue(double.IsNaN(e.Conductivity.WattPerMeterKelvin));
        Assert.IsTrue(double.IsNaN(e.Prandtl));
        Assert.AreEqual(f.Density!.KilogramPerCubicMeter, e.Density.KilogramPerCubicMeter, 1e-10 * e.Density.KilogramPerCubicMeter);

        f.UpdateXT(0.5, EngineeringUnits.Temperature.FromKelvins(200));
        e.UpdateXT(0.5, Temperature.FromKelvin(200));
        Assert.AreEqual(0, f.DynamicViscosity!.NewtonSecondPerMeterSquared);
        Assert.AreEqual(0, f.Conductivity!.WattPerMeterKelvin);
        Assert.IsTrue(double.IsNaN(e.DynamicViscosity.PascalSecond));
        Assert.AreEqual(f.SurfaceTension!.NewtonPerMeter, e.SurfaceTension.NewtonPerMeter, 1e-12);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for ethylene too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Ethylene_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.Ethylene);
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
