using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// CO2 (Span-Wagner, CoolProp 6.4.2dev) against SharpFluids, through FluidParityTests. Besides the phase regions it has
// two of its own, for the transcritical racks PlantSolver models:
//  - GasCooler: single phase at 80 - 120 bar and 300 - 420 K, across the pseudo-critical line (cp peaks near 308 K at
//    80 bar) - UpdatePT, UpdatePH and the rest over the states a gas cooler sees;
//  - Refrigeration: two-phase at -50 .. +30 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - the evaporator and condenser
//    states (UpdatePX, UpdateXT, UpdatePH).
//
// CO2's own SharpFluids/CoolProp behaviour, each pinned by a KnownSharpFluidsBehaviour_CarbonDioxide_* test below:
//  - CoolProp's PT flash rejects liquid below the melting line (polynomial_in_Theta, 216.59 K at the triple point to
//    218.05 K at Pc) and anything at the triple-point temperature below the triple-point pressure; CarbonDioxide does the
//    same (the generic MeltingLine with the UpdatePT check), so those grid states are absent from both.
//  - DS on the saturation lines: for most pressures CoolProp reports h and s of another state (with a single-phase
//    quality sentinel). CarbonDioxide finds the saturated state; FluidParityTests counts that as verified.
//  - Within ~0.2 mK of Tc CoolProp's QT and PQ flashes drift off the EOS's dome (2e-5 in density 49 microK below Tc), so
//    the two-phase reference states stop 0.37 mK below Tc.
//  - Between Mulero's surface-tension Tc (304.128 K) and the EOS's (304.1282 K) SharpFluids reports a surface tension of
//    0 (CoolProp has none there); CarbonDioxide reports NaN.
[TestClass]
public sealed class CarbonDioxideParityTests : FluidParityTests<CarbonDioxideParityTests>, IFluidParity
{
    private const double Tc = 304.1282;
    private const double Pc = 7377300.0;
    private const double Ttriple = 216.592;
    private const double Ptriple = 517964.34344772578;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "CarbonDioxide",
        SharpFluids = FluidList.CO2,
        Create = () => new CarbonDioxide(),
        Names = ["CarbonDioxide", "CO2", "R744"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = 467.6, // 10624.9063 mol/m3 * 0.0440098 kg/mol
        Tmax = 2000,
        Pmax = 8e8,
        MolarMass = 0.0440098,

        // 216.6 K is 8 mK above the triple point (RangeEdge); liquid there exists only up to ~5.2 bar (the melting line)
        GridTemperatures =
        [
            216.6, 220, 230, 240, 250, 260, 270, 280, 290, 295, 300, 303, 305, 307, 310, 315, 320, 330, 350, 400, 500, 700,
            1000, 1500, 2000,
        ],
        GridPressures = [1e4, 1e5, 3e5, 5.2e5, 1e6, 2e6, 3e6, 4.5e6, 6e6, 7e6, 7.5e6, 8e6, 1e7, 1.5e7, 2.5e7, 5e7, 1e8, 3e8, 8e8],

        // From just above the triple point to 0.37 mK below Tc (7.3772 MPa). Closer than ~0.2 mK CoolProp's own saturation
        // solve drifts off the dome (see KnownSharpFluidsBehaviour_CarbonDioxide_SaturationWithinATenthOfAMillikelvinOfTc).
        SaturationPressures = Enumerable.Range(0, 18).Select(i => Math.Exp(Math.Log(5.2e5) + i * (Math.Log(7.3e6) - Math.Log(5.2e5)) / 17))
            .Concat([7.35e6, 7.37e6, 7.375e6, 7.377e6, 7.3772e6]).ToArray(),
        SaturationTemperatures = [Ttriple, 220, 230, 240, 250, 260, 270, 280, 290, 300, 303, 304, 304.1, 304.12, 304.127],

        ExtraStates = GasCoolerStates().Concat(RefrigerationStates()).ToArray(),
    };

    private static IEnumerable<ExtraState> GasCoolerStates()
    {
        foreach (double bar in new[] { 80.0, 85, 90, 100, 110, 120 })
            foreach (double t in new[] { 300.0, 303, 305, 307, 308, 309, 310, 312, 315, 320, 330, 340, 360, 380, 400, 420 })
                yield return ExtraState.PT("GasCooler", bar * 1e5, t);
    }

    private static IEnumerable<ExtraState> RefrigerationStates()
    {
        for (int celsius = -50; celsius <= 30; celsius += 5)
            foreach (double q in new[] { 0.0, 0.25, 0.5, 0.75, 1.0 })
                yield return ExtraState.QT("Refrigeration", q, celsius + 273.15);
    }

    // ------------------------------------------------------------------
    // CO2's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // CoolProp's PT flash checks liquid against the melting line between the triple-point and critical pressures (1 mK
    // tolerance), and below the triple-point pressure accepts only vapor above the triple-point temperature
    [TestMethod]
    public void KnownSharpFluidsBehaviour_CarbonDioxide_UpdatePT_RejectsSolidStates()
    {
        // 50 bar: the melting temperature is 217.546 K
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromBar(50), EngineeringUnits.Temperature.FromKelvins(217.5))).Failed);
        Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromBar(50), EngineeringUnits.Temperature.FromKelvins(217.6))).Failed);
        Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromBar(50), Temperature.FromKelvin(217.5))).Failed);
        Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromBar(50), Temperature.FromKelvin(217.6))).Failed);

        // Below the triple-point pressure, at the triple-point temperature
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromBar(5), EngineeringUnits.Temperature.FromKelvins(Ttriple))).Failed);
        Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromBar(5), Temperature.FromKelvin(Ttriple))).Failed);

        // Above Pc nothing is checked: a liquid at 1000 bar and 216 K - below the triple point - is a state to both
        Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromBar(1000), EngineeringUnits.Temperature.FromKelvins(216)));
        Snapshot ef = RunEngineeringFluids(e => e.UpdatePT(Pressure.FromBar(1000), Temperature.FromKelvin(216)));
        Assert.IsFalse(sf.Failed);
        Assert.AreEqual((int)Phases.SupercriticalLiquid, sf.Phase);
        Assert.AreEqual(sf.D, ef.D, StateTol * sf.D);
        Assert.AreEqual(sf.Phase, ef.Phase);
    }

    // The melting line itself, against CoolProp's melting_line(T, P, p) - PropsSI("T", "P", p, "Q", ...) is not it, so
    // the check is CoolProp's own PT rejection right below and above the line, at several pressures
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 5.2e5, 1e6, 3e6, 5e6, 7e6, 7.3e6 })
        {
            double tm = CarbonDioxideModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple && tm < 218.1, $"Tm({p} Pa) = {tm} K");
            // CoolProp accepts T >= Tm - 1 mK
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN outside [p_triple, pc], where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(CarbonDioxideModel.MeltingTemperature(Pressure.FromPascal(5e5)).Kelvin));
        Assert.IsTrue(double.IsNaN(CarbonDioxideModel.MeltingTemperature(Pressure.FromPascal(7.4e6)).Kelvin));
    }

    // DS on a saturation line: for most pressures (19 of 28 on each line) CoolProp lands on the right T, p and density
    // but reports h and s of another state, with a single-phase quality sentinel - here h = 3.62 MJ/kg instead of
    // 81 kJ/kg. CarbonDioxide finds the saturated state.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_CarbonDioxide_UpdateDS_OnTheSaturationLines_ReportsAnotherState()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(5.2e5), 0.0));
        Snapshot ds = RunSharpFluids(f => f.UpdateDS(EngineeringUnits.Density.FromKilogramPerCubicMeter(sat.D), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.IsFalse(ds.Failed);
        Assert.AreEqual(sat.T, ds.T, 1e-6);
        Assert.IsTrue(Math.Abs(ds.H / sat.H - 1) > 1, $"h={ds.H} vs {sat.H}");
        Assert.IsTrue(ds.Q > 1, $"q={ds.Q}");

        Snapshot ef = RunEngineeringFluids(e => e.UpdateDS(Density.FromKilogramPerCubicMeter(sat.D), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.AreEqual(sat.H, ef.H, StateTol * sat.H);
        Assert.AreEqual(sat.S, ef.S, StateTol * sat.S);
        Assert.AreEqual(0.0, ef.Q, 1e-9);
    }

    // Within ~0.2 mK of Tc CoolProp's QT flash stops resolving the dome: 49 microK below Tc its saturated densities are
    // 2e-5 off the EOS's own dome, which CarbonDioxide's SolveAtT and the ancillary tables (fitted to that dome, traced
    // by continuation to 1 microK below Tc) agree on to 1e-7. So the reference states stop 0.37 mK below Tc.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_CarbonDioxide_SaturationWithinATenthOfAMillikelvinOfTc()
    {
        double t = Tc - 4.9e-5;
        Snapshot sfL = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
        Snapshot sfV = RunSharpFluids(f => f.UpdateXT(1, EngineeringUnits.Temperature.FromKelvins(t)));

        var c = new CarbonDioxide();
        c.UpdateXTExact(0, Temperature.FromKelvin(t));
        double efL = c.Density.KilogramPerCubicMeter;
        c.UpdateXTExact(1, Temperature.FromKelvin(t));
        double efV = c.Density.KilogramPerCubicMeter;
        double tableL = CarbonDioxideModel.BubbleDensity(Temperature.FromKelvin(t)).MolesPerCubicMeter * 0.0440098;
        double tableV = CarbonDioxideModel.DewDensity(Temperature.FromKelvin(t)).MolesPerCubicMeter * 0.0440098;

        Assert.AreEqual(tableL, efL, 1e-7 * tableL);
        Assert.AreEqual(tableV, efV, 1e-7 * tableV);
        Assert.IsTrue(Math.Abs(sfL.D / efL - 1) > 1e-5, $"rhoL CoolProp {sfL.D} vs {efL}");
        Assert.IsTrue(Math.Abs(sfV.D / efV - 1) > 1e-7, $"rhoV CoolProp {sfV.D} vs {efV}");
    }

    // Mulero's surface tension correlation has its own Tc, 304.128 K, 0.2 mK below the EOS's: in between CoolProp has no
    // surface tension (it throws), and SharpFluids reports 0; CarbonDioxide reports NaN, as it does above Tc
    [TestMethod]
    public void KnownSharpFluidsBehaviour_CarbonDioxide_SurfaceTensionAboveTheCorrelationsTc()
    {
        Snapshot sf = RunSharpFluids(f => f.UpdateXT(0.5, EngineeringUnits.Temperature.FromKelvins(304.1281)));
        Assert.IsFalse(sf.Failed);
        Assert.AreEqual(0.0, sf.Sigma);

        Snapshot ef = RunEngineeringFluids(e => e.UpdateXTExact(0.5, Temperature.FromKelvin(304.1281)));
        Assert.IsTrue(double.IsNaN(ef.Sigma));
        Snapshot below = RunEngineeringFluids(e => e.UpdateXTExact(0.5, Temperature.FromKelvin(304.12)));
        Assert.IsTrue(below.Sigma > 0);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for CO2 too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_CarbonDioxide_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.CO2);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(30), 0.0);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.AreEqual(0, f.SurfaceTension!.NewtonPerMeter);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(30), 0.5);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.IsTrue(f.SurfaceTension!.NewtonPerMeter > 1e-3);
        Assert.AreEqual(0, f.Tau);
        Assert.AreEqual(0, f.AlphaR);
    }
}
