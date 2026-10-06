using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Linq;

namespace TestProject;

// n-Propane (R290; Lemmon-JCED-2009, CoolProp 8.0.0) against SharpFluids, through FluidParityTests. Besides the phase
// regions it has two of its own, for a propane refrigeration circuit:
//  - Refrigeration: two-phase at -50 .. +60 C saturation, q = 0, 0.25, 0.5, 0.75, 1 - the evaporator and condenser
//    states (UpdatePX, UpdateXT, UpdatePH);
//  - Cycle: single phase at the cycle's pressures (1 - 21 bar, -50 .. +60 C saturation) from -50 C to 100 C - the
//    subcooled liquid and the superheated vapor.
//
// Propane's own SharpFluids/CoolProp behaviour, each pinned by a Known* test below:
//  - Below ~150 K the saturation pressure CoolProp 8 reports - its superancillary's - is off the pressure the EOS gives
//    its own saturated densities (which are right, to 1e-11): 5.7e-4 at the triple point, 9.7e-5 at 90 K, 3.4e-6 at
//    100 K, 3.7e-9 at 130 K, 1.9e-10 at 150 K. Its PQ flash inverts that pressure, so it is off the dome as much in T:
//    1.4 mK at the triple point, 0.26 mK at 1 mPa (90 K), 3.4e-7 K at 1 Pa. So the two-phase reference states start at
//    130 K (18 Pa), GetSatPressure is compared from 160 K up and GetSatTemperature from 1 Pa; below, NPropaneEosTests
//    holds the solver to the dome and to CoolProp's saturated densities. (CoolProp 6.4's QT pressure carried its
//    liquid's rounding instead, 6e-4 off at 90 K.)
//  - CoolProp's triple-point pressure (0.000171848 Pa) is 1.2e-3 below the EOS's own saturation pressure at the triple
//    point (0.000172046 Pa): CoolProp's PQ flash there puts it 1.4 mK below Tmin; NPropane's saturation state is the
//    triple point's (as its ancillary tables have it).
//  - CoolProp's TS flash leaves a dilute gas's pressure ~3e-6 off at 1 Pa, so the grid starts at 1 kPa.
// What CoolProp 6.4 did and 8 no longer does: within 0.36 mK of Tc its QT flash read linear "critical splines" (with a
// negative cp), and within ~1 mK its PQ flash collapsed the dome; its DT flash labelled the saturated vapour 0.9 K below
// Tc gas with q = 1. The two-phase reference states still stop 10 mK below Tc.
[TestClass]
public sealed class NPropaneParityTests : FluidParityTests<NPropaneParityTests>, IFluidParity
{
    // CoolProp 8's constants, as the model carries them: the critical point located on the EOS (369.8900089509634 K,
    // 4251165.33 Pa, 5000.0006 mol/m3; 6.4 tabulated 369.89 K, 4251200 Pa, 5000 mol/m3) and the triple point
    private static readonly double Tc = NPropaneModel.Critical.Temperature.Kelvin;
    private static readonly double Pc = NPropaneModel.Critical.Pressure.Pascal;
    private static readonly double Ttriple = NPropaneModel.TripleLiquid.Temperature.Kelvin;
    private static readonly double Ptriple = NPropaneModel.TripleLiquid.Pressure.Pascal;
    private const double MolarMass = 0.04409562;

    public static FluidParityDefinition Definition { get; } = new()
    {
        Name = "n-Propane",
        SharpFluids = FluidList.nPropane,
        Create = () => new NPropane(),
        Names = ["n-Propane", "Propane", "R290", "C3H8", "NC3H8", "n-C3H8"],
        Ttriple = Ttriple,
        Ptriple = Ptriple,
        Tc = Tc,
        Pc = Pc,
        RhoCrit = NPropaneModel.Critical.MolarDensity.MolesPerCubicMeter * NPropaneModel.MolarMass.KilogramPerMole,
        Tmax = 650,
        Pmax = 1e9,
        MolarMass = MolarMass,

        // 85.53 K is 5 mK above the triple point (RangeEdge); liquid there exists only up to ~4e4 Pa (the melting line)
        GridTemperatures =
        [
            85.53, 90, 100, 120, 150, 180, 200, 223.15, 240, 260, 273.15, 290, 300, 320, 333.15, 350, 360, 365, 368, 369.5,
            370, 371, 373, 380, 400, 420, 450, 500, 575, 650,
        ],
        // From 1 kPa: below it a cold liquid's pressure is resolved by neither (Z = 1e-6 at 90 K and 1 kPa; see
        // UpdatePT_ColdLiquidAtLowPressure), and CoolProp's TS flash leaves a dilute gas's pressure ~3e-6 off at 1 Pa
        GridPressures = [1e3, 1e4, 5e4, 1e5, 3e5, 1e6, 2e6, 3e6, 4e6, 4.2e6, 4.3e6, 5e6, 7e6, 1e7, 2e7, 5e7, 1e8, 3e8, 1e9],

        // From 18 Pa (130 K, where CoolProp's QT pressure is 3.7e-9 off the dome) to 4.25 MPa (13 mK below Tc), and to 10 mK
        // below Tc (where CoolProp 6.4's PQ flash collapsed the dome)
        SaturationPressures = Enumerable.Range(0, 18).Select(i => Math.Exp(Math.Log(18) + i * (Math.Log(4.2e6) - Math.Log(18)) / 17))
            .Concat([4.24e6, 4.25e6]).ToArray(),
        SaturationTemperatures = [130, 150, 175, 200, 223.15, 250, 273.15, 300, 320, 340, 360, 365, 369, 369.5, 369.8, 369.88],

        // GetSatPressure from 160 K (CoolProp's QT pressure 1e-10 off the dome); GetSatTemperature (CoolProp's PQ flash,
        // 3e-9 off it in T there) from 1 Pa (114.7 K) - at 1 mPa it is 2.9e-6 off
        SaturationCheckTmin = 160,
        SaturationCheckPmin = 1,

        ExtraStates = RefrigerationStates().Concat(CycleStates()).ToArray(),
    };

    private static IEnumerable<ExtraState> RefrigerationStates()
    {
        for (int celsius = -50; celsius <= 60; celsius += 5)
            foreach (double q in new[] { 0.0, 0.25, 0.5, 0.75, 1.0 })
                yield return ExtraState.QT("Refrigeration", q, celsius + 273.15);
    }

    private static IEnumerable<ExtraState> CycleStates()
    {
        // Saturation at about -50, -30, -10, 10, 30, 45 and 60 C
        foreach (double bar in new[] { 0.7, 1.7, 3.5, 6.4, 10.8, 15.4, 21.2 })
            for (int celsius = -50; celsius <= 100; celsius += 10)
                yield return ExtraState.PT("Cycle", bar * 1e5, celsius + 273.15);
    }

    private static EngineeringUnits.Pressure SfP(double pascal) => EngineeringUnits.Pressure.FromPascal(pascal);
    private static EngineeringUnits.Temperature SfT(double kelvin) => EngineeringUnits.Temperature.FromKelvins(kelvin)!;

    // ------------------------------------------------------------------
    // Propane's SharpFluids behaviour the comparison relies on. If one of these starts failing, SharpFluids has changed.
    // ------------------------------------------------------------------

    // Below ~150 K CoolProp 8's QT flash reports its superancillary's saturation pressure, which is off the pressure the EOS
    // gives its own saturated densities - those are right, to 1e-12: 9.7e-5 at 90 K, 3.4e-6 at 100 K. Its PQ flash inverts
    // the same superancillary, so it takes that pressure back to t, and NPropane's (the dome's) to a temperature 0.26 mK
    // above 90 K (12 microK above 100 K). (CoolProp 6.4's QT pressure was the mean of its two phases' and carried the
    // liquid's rounding, 5.9e-4 off at 90 K; its PQ flash was right.)
    [TestMethod]
    public void KnownCoolPropDefect_NPropane_SaturationPressureBelow150K_IsOffItsOwnDensities()
    {
        // (T, how far off CoolProp's pressure is at least, how far off the temperature its PQ flash puts NPropane's at least)
        foreach (var (t, offAtLeast, backAtLeast) in new[] { (90.0, 5e-5, 1e-6), (100.0, 1e-6, 5e-8) })
        {
            Snapshot qt = RunSharpFluids(f => f.UpdateXT(0, SfT(t)));
            Snapshot qtV = RunSharpFluids(f => f.UpdateXT(1, SfT(t)));
            var e = new NPropane();
            double psat = e.GetSatPressure(Temperature.FromKelvin(t)).Pascal;
            e.UpdateXTExact(0, Temperature.FromKelvin(t));

            Assert.IsTrue(Math.Abs(qt.P / psat - 1) > offAtLeast, $"{t} K: CoolProp p {qt.P} vs {psat}");
            Assert.AreEqual(qt.D, e.Density.KilogramPerCubicMeter, 1e-12 * qt.D, $"{t} K: rhoL");
            Assert.AreEqual(psat, e.Pressure.Pascal, 1e-15 * psat);
            // the EOS's pressure of CoolProp's own saturated vapour is NPropane's
            double pV = new NPropane { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(qtV.D) }.Pressure.Pascal;
            Assert.AreEqual(psat, pV, 1e-10 * psat, $"{t} K: p(T, CoolProp's rhoV)");

            // CoolProp's own PQ flash: its QT pressure is at t, NPropane's is not
            Snapshot back = RunSharpFluids(f => f.UpdatePX(SfP(qt.P), 0.0));
            Assert.AreEqual(t, back.T, 1e-11 * t, $"{t} K: CoolProp PQ(its own QT p)");
            Snapshot ours = RunSharpFluids(f => f.UpdatePX(SfP(psat), 0.0));
            Assert.IsTrue(Math.Abs(ours.T - t) > backAtLeast * t, $"{t} K: CoolProp PQ(NPropane's psat) T = {ours.T}");
        }

        // From ~150 K on CoolProp's QT pressure is on the dome to the comparison's 1e-8 (GetSatPressure starts at 160 K)
        Snapshot at160 = RunSharpFluids(f => f.UpdateXT(0, SfT(160)));
        Assert.AreEqual(new NPropane().GetSatPressure(Temperature.FromKelvin(160)).Pascal, at160.P, 1e-8 * at160.P);
    }

    // CoolProp's triple-point pressure, sat_min_liquid.p of the fluid file, is 1.2e-3 below the EOS's own saturation
    // pressure at Tmin. CoolProp 8's PQ flash, the inverse of its superancillary p(T) (itself 5.7e-4 off the dome at Tmin),
    // puts p_triple 1.43 mK below Tmin, and the EOS's own saturation pressure at Tmin 1.39 mK above it (CoolProp 6.4
    // extrapolated the dome 2.8 mK below Tmin at p_triple). NPropane stays at the triple point below that pressure, as its
    // ancillary tables do - the saturation state there, at the requested pressure - and is on the dome above it.
    [TestMethod]
    public void KnownCoolPropDefect_NPropane_PQFlashNearTheTriplePoint_IsOffTheDome()
    {
        Snapshot sf = RunSharpFluids(f => f.UpdatePX(SfP(Ptriple), 0.0));
        Assert.IsFalse(sf.Failed);
        Assert.AreEqual(85.52357, sf.T, 1e-5);

        var e = new NPropane();
        double psatTriple = e.GetSatPressure(Temperature.FromKelvin(Ttriple)).Pascal;
        Assert.AreEqual(0.000172046, psatTriple, 1e-9);
        Assert.AreEqual(85.52639, RunSharpFluids(f => f.UpdatePX(SfP(psatTriple), 0.0)).T, 1e-5);
        Assert.AreEqual(Ttriple, e.GetSatTemperature(Pressure.FromPascal(Ptriple)).Kelvin, 1e-12);
        Assert.AreEqual(Ttriple, e.GetSatTemperature(Pressure.FromPascal(0.5 * (Ptriple + psatTriple))).Kelvin, 1e-12);
        Assert.AreEqual(Ttriple, e.GetSatTemperature(Pressure.FromPascal(psatTriple)).Kelvin, 1e-9);

        e.UpdatePXExact(Pressure.FromPascal(Ptriple), 0.0);
        Assert.AreEqual(Ttriple, e.Temperature.Kelvin, 1e-12);
        Assert.AreEqual(Ptriple, e.Pressure.Pascal);
        e.UpdatePX(Pressure.FromPascal(Ptriple), 0.0);
        Assert.AreEqual(Ttriple, e.Temperature.Kelvin, 1e-9);

        // Just above the EOS's own triple-point saturation pressure NPropane is on the dome again, CoolProp still 1.2 mK off
        double t2e4 = e.GetSatTemperature(Pressure.FromPascal(2e-4)).Kelvin;
        Assert.AreEqual(2e-4, e.GetSatPressure(Temperature.FromKelvin(t2e4)).Pascal, 1e-9 * 2e-4);
        Assert.IsTrue(Math.Abs(RunSharpFluids(f => f.UpdatePX(SfP(2e-4), 0.0)).T - t2e4) > 1e-3);
    }

    // CoolProp 6.4's QT flash read linear "critical splines" within 0.36 mK of Tc (0.1 mK below Tc 1.9e-3 off the dome,
    // with a negative cp), and within ~1 mK its PQ flash returned a collapsed dome at another temperature. CoolProp 8's
    // superancillary is on the dome: 0.1 and 1 mK below Tc its saturated liquid and NPropane's agree to 1e-7 (1.6e-8
    // measured), and its PQ flash at the dome's pressure 1 mK below Tc gives that temperature to 1e-8 K.
    [TestMethod]
    public void Saturation_WithinAMillikelvinOfTc_MatchesCoolProp()
    {
        foreach (double t in new[] { 369.8899, 369.889 })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdateXT(0, SfT(t)));
            Snapshot ef = RunEngineeringFluids(e => e.UpdateXTExact(0, Temperature.FromKelvin(t)));
            Assert.IsTrue(sf.Cp > 0, $"cp={sf.Cp}");
            Assert.AreEqual(sf.D, ef.D, 1e-7 * sf.D, $"rhoL at {t} K");
            Assert.AreEqual(sf.P, ef.P, 1e-12 * sf.P, $"p at {t} K");
        }

        Snapshot solved = RunSharpFluids(f => f.UpdateXT(0, SfT(369.889)));
        Snapshot px = RunSharpFluids(f => f.UpdatePX(SfP(solved.P), 0.0));
        Snapshot efPx = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(solved.P), 0.0));
        Assert.AreEqual(369.889, px.T, 1e-8);
        Assert.AreEqual(px.T, efPx.T, 1e-8);
        Assert.AreEqual(px.D, efPx.D, 1e-7 * px.D);
    }

    // CoolProp 8's DT flash at the saturated-vapor density 0.9 K below Tc finds the saturated vapor, two-phase with q = 1
    // to rounding (CoolProp 6.4 labelled it gas with q = 1); so does NPropane - the same state
    [TestMethod]
    public void UpdateDT_OnTheSaturatedVaporLine_MatchesCoolProp()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdateXT(1, SfT(369)));
        Snapshot dt = RunSharpFluids(f => f.UpdateDT(EngineeringUnits.Density.FromKilogramPerCubicMeter(sat.D), SfT(369)));
        Snapshot ef = RunEngineeringFluids(e => e.UpdateDT(Density.FromKilogramPerCubicMeter(sat.D), Temperature.FromKelvin(369)));
        foreach (Snapshot s in new[] { dt, ef })
        {
            Assert.AreEqual((int)EngineeringFluids.Helmholtz.Phase.Phases.Twophase, s.Phase);
            Assert.AreEqual(1.0, s.Q, 1e-9);
            Assert.AreEqual(sat.P, s.P, StateTol * sat.P);
            Assert.AreEqual(sat.H, s.H, StateTol * sat.H);
        }
    }

    // In a dilute gas s depends on p only through R ln(p), and CoolProp's TS flash leaves the pressure ~3e-6 off at 1 Pa
    // (its HS flash did too in CoolProp 6.4). NPropane's TS flash finds the pressure the entropy came from.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NPropane_UpdateTS_InADiluteGas_LeavesThePressureOff()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(SfP(1), SfT(400)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(SfT(400), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsTrue(Math.Abs(ts.P - 1) > 1e-6, $"p={ts.P}");

        Snapshot ef = RunEngineeringFluids(e => e.UpdateTS(Temperature.FromKelvin(400), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.AreEqual(1.0, ef.P, 1e-12);
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for propane too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_NPropane_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.nPropane);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(5), 0.0);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.AreEqual(0, f.SurfaceTension!.NewtonPerMeter);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(5), 0.5);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.IsTrue(f.SurfaceTension!.NewtonPerMeter > 1e-3);
        Assert.AreEqual(0, f.Tau);
        Assert.AreEqual(0, f.AlphaR);
    }

    // ------------------------------------------------------------------
    // Propane's own edges
    // ------------------------------------------------------------------

    // CoolProp's PT flash checks liquid against the melting line (Simon, Reeves-JCP-1964: 85.525 K at the triple point,
    // 85.92 K at Pc, 168.8 K at 1 GPa) from the triple-point pressure up - CoolProp 8 above Pc too, 6.4 did not - with a
    // 1 mK tolerance; NPropane does the same (the generic MeltingLine with the UpdatePT check)
    [TestMethod]
    public void MeltingLine_MatchesCoolPropsPTRejection()
    {
        foreach (double p in new[] { 1e4, 1e5, 1e6, 3e6, 4.2e6, 5e6, 1e8, 1e9 })
        {
            double tm = NPropaneModel.MeltingTemperature(Pressure.FromPascal(p)).Kelvin;
            Assert.IsTrue(tm > Ttriple && tm < 169, $"Tm({p} Pa) = {tm} K");
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(SfP(p), SfT(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(SfP(p), SfT(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
            Assert.IsTrue(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 2e-3))).Failed, $"{p} Pa, Tm - 2 mK");
            Assert.IsFalse(RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(tm - 0.5e-3))).Failed, $"{p} Pa, Tm - 0.5 mK");
        }

        // NaN below p_triple, where CoolProp does not check the line
        Assert.IsTrue(double.IsNaN(NPropaneModel.MeltingTemperature(Pressure.FromPascal(1e-4)).Kelvin));
    }

    // On the saturated-liquid line at low pressure the vapor is 2e5 - 1e6 times less dense than the liquid, so a quality of
    // 1e-11 - an enthalpy 5e-6 J/kg inside the line, CoolProp's and NPropane's saturated liquids apart at 77 Pa - moves the
    // mixture density by 2e-6 and its compressibility negative. The exact PH and PS flashes put a target that close to the
    // line on it, from either side: q = 0, the saturated liquid itself.
    [TestMethod]
    public void UpdatePHAndPSExact_OnTheLowPressureSaturatedLiquidLine_AreOnIt()
    {
        foreach (double p in new[] { 18.0, 77.0547092, 1000 })
        {
            var sat = new NPropane();
            sat.UpdatePXExact(Pressure.FromPascal(p), 0.0);
            double h = sat.Enthalpy.JoulePerKilogram, s = sat.Entropy.JoulePerKilogramKelvin;
            foreach (double offset in new[] { 0.0, 1e-5, -1e-5 })
            {
                var e = new NPropane();
                e.UpdatePHExact(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(h + offset));
                Assert.AreEqual(0.0, e.Quality, $"PH at {p} Pa, h {offset:+0e0;-0e0;0} J/kg");
                Assert.AreEqual(sat.Density.KilogramPerCubicMeter, e.Density.KilogramPerCubicMeter, 1e-14 * sat.Density.KilogramPerCubicMeter);
                Assert.IsTrue(e.Compressibility > 0, $"Z={e.Compressibility}");
                e.UpdatePSExact(Pressure.FromPascal(p), SpecificEntropy.FromJoulePerKilogramKelvin(s + 1e-3 * offset));
                Assert.AreEqual(0.0, e.Quality, $"PS at {p} Pa, s {1e-3 * offset:+0e0;-0e0;0} J/kg/K");
                Assert.AreEqual(sat.Density.KilogramPerCubicMeter, e.Density.KilogramPerCubicMeter, 1e-14 * sat.Density.KilogramPerCubicMeter);
            }
        }
    }

    // A liquid far below the pressure its density is stiff to: at 90 K and 1 Pa (Z = 1e-8) one ulp of the density moves
    // the pressure by 5e-7 of itself, so no density reproduces 1 Pa to UpdatePT's 1e-8 - it converges to the nearest
    // ones, as CoolProp does (both report p within 1e-6 of 1 Pa, from the same density)
    [TestMethod]
    public void UpdatePT_ColdLiquidAtLowPressure_MatchesCoolProp()
    {
        foreach (double t in new[] { Ttriple + 5e-3, 90, 100 })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdatePT(SfP(1), SfT(t)));
            Snapshot ef = RunEngineeringFluids(e => e.UpdatePT(Pressure.FromPascal(1), Temperature.FromKelvin(t)));
            Assert.IsFalse(ef.Failed, ef.Error);
            Assert.AreEqual(sf.D, ef.D, 1e-14 * sf.D, $"{t} K");
            Assert.AreEqual(sf.H, ef.H, 1e-11 * Math.Abs(sf.H), $"{t} K");
            Assert.AreEqual(1.0, ef.P, 2e-6, $"{t} K");
            Assert.AreEqual((int)EngineeringFluids.Helmholtz.Phase.Phases.Liquid, ef.Phase);
        }
    }
}
