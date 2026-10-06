using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Runtime.InteropServices;
using static TestProject.WaterParityTests;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// Water's properties against CoolProp at one and the same (T, rho) - so these check the EOS, its derivatives and the
// transport and surface-tension correlations themselves, independent of how accurately a flash found the state.
// WaterReferenceValueTests pins the CoolProp numbers the port is held to.
//
// The oracle is SharpFluids' Fluid.UpdateDT (CoolProp's DT flash), except for the two values SharpFluids hides - the
// sound speed on the saturation lines and the surface tension at q = 0 and 1 - which come from CoolProp's PropsSI,
// called straight into the CoolProp64 library SharpFluids ships. PropsSI crashes the process (AccessViolation) on any
// input CoolProp rejects, so it is only called on saturation states between the triple point and 647.095 K.
[TestClass]
public class WaterPropertyTests
{
    internal static class CoolProp
    {
        [DllImport("CoolProp64", EntryPoint = "CSharp_PropsSI")]
        public static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);
    }

    // The same formulas evaluated by two programs at the same (T, rho): only the order of floating-point operations differs
    private const double SameStateTol = 1e-9;

    // Saturation states come from each side's own saturation solver, which agree to ~1e-10 in density
    private const double SaturatedStateTol = 1e-7;

    private static double RelErr(double actual, double expected) => Math.Abs(actual - expected) / Math.Abs(expected);

    // The oracle's view of one (T, rho): T and rho exactly as CoolProp got them, then its properties there
    private sealed record OracleState(double T, double D, double Q, double Cp, double Cv, double W, double Mu, double K, double Pr);

    private static OracleState AtTD(double t, double d)
    {
        var f = new Fluid(FluidList.Water);
        var temperature = EngineeringUnits.Temperature.FromKelvins(t)!;
        var density = EngineeringUnits.Density.FromKilogramPerCubicMeter(d);
        f.UpdateDT(density, temperature);
        Assert.IsFalse(f.FailState, $"SharpFluids DT at {t} K, {d} kg/m3");
        return new OracleState(temperature.Kelvins, density.KilogramPerCubicMeter, f.Quality, f.Cp!.JoulePerKilogramKelvin,
            f.Cv!.JoulePerKilogramKelvin, f.SoundSpeed!.MeterPerSecond, f.DynamicViscosity!.NewtonSecondPerMeterSquared,
            f.Conductivity!.WattPerMeterKelvin, f.Prandtl);
    }

    private sealed class Worst
    {
        private readonly Dictionary<string, (double err, string at)> _worst = new();

        public void Add(string name, double actual, double expected, string at)
        {
            double err = RelErr(actual, expected);
            if (!_worst.TryGetValue(name, out var w) || !(err <= w.err))
                _worst[name] = (err, at);
        }

        public void AssertBelow(double tol)
        {
            foreach (var (name, (err, at)) in _worst)
                Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"{name,-17} worst rel {err:E2} at {at}"));
            foreach (var (name, (err, at)) in _worst)
                Assert.IsTrue(err <= tol, $"{name}: relative error {err:E2} at {at}");
        }
    }

    // Every single-phase reference state of the parity tests: liquid incl. the density maximum, compressed liquid to
    // 1 GPa, steam, supercritical to 2000 K
    [TestMethod]
    public void SinglePhase_CaloricAndTransportProperties_MatchCoolPropAtTheSameState()
    {
        List<OracleState> oracle = States.Value.Where(s => !s.TwoPhase).Select(s => AtTD(s.T, s.D)).ToList();
        Assert.IsTrue(oracle.Count > 400, $"Only {oracle.Count} states - the grid no longer covers the domain.");

        var worst = new Worst();
        foreach (OracleState o in oracle)
        {
            var w = new Water { Temperature = Temperature.FromKelvin(o.T), Density = Density.FromKilogramPerCubicMeter(o.D) };
            string at = string.Create(CultureInfo.InvariantCulture, $"T={o.T:G6} K, rho={o.D:G8} kg/m3");
            worst.Add("Cp", w.Cp.JoulePerKilogramKelvin, o.Cp, at);
            worst.Add("Cv", w.Cv.JoulePerKilogramKelvin, o.Cv, at);
            if (!(o.Q is >= 0 and <= 1)) // SharpFluids: 0 for a state CoolProp puts on the saturation line
                worst.Add("SoundSpeed", w.SoundSpeed.MeterPerSecond, o.W, at);
            worst.Add("DynamicViscosity", w.DynamicViscosity.PascalSecond, o.Mu, at);
            worst.Add("Conductivity", w.Conductivity.WattPerMeterKelvin, o.K, at);
            worst.Add("Prandtl", w.Prandtl, o.Pr, at);
        }
        worst.AssertBelow(SameStateTol);
    }

    // In two-phase CoolProp evaluates cp, cv and the transport properties at the bulk state (saturation T, mixture
    // density), a point inside the dome with no physical meaning - but it is what every SharpFluids user gets, so the
    // same bulk convention is kept. Water is put into exactly that (T, rho) by its DT flash.
    [TestMethod]
    public void TwoPhase_BulkProperties_MatchCoolPropAtTheSameMixtureDensity()
    {
        var cases = new List<(double t, double q, OracleState o)>();
        foreach (double t in Enumerable.Range(0, 20).Select(i => 273.16 + i * (646.0 - 273.16) / 19))
        {
            foreach (double q in new[] { 0.1, 0.5, 0.9 })
            {
                var f = new Fluid(FluidList.Water);
                f.UpdateXT(q, EngineeringUnits.Temperature.FromKelvins(t));
                cases.Add((t, q, AtTD(f.Temperature!.Kelvins, f.Density!.KilogramPerCubicMeter)));
            }
        }

        var worst = new Worst();
        foreach (var (t, q, o) in cases)
        {
            var w = new Water();
            w.UpdateDT(Density.FromKilogramPerCubicMeter(o.D), Temperature.FromKelvin(o.T));
            Assert.AreEqual(Phases.Twophase, w.Phase, $"T={t}, q={q}");
            string at = string.Create(CultureInfo.InvariantCulture, $"T={t:G6} K, q={q}");
            worst.Add("Cp", w.Cp.JoulePerKilogramKelvin, o.Cp, at);
            worst.Add("Cv", w.Cv.JoulePerKilogramKelvin, o.Cv, at);
            worst.Add("DynamicViscosity", w.DynamicViscosity.PascalSecond, o.Mu, at);
            worst.Add("Conductivity", w.Conductivity.WattPerMeterKelvin, o.K, at);
        }
        worst.AssertBelow(SameStateTol);
    }

    private static IEnumerable<double> SaturationTemperatures(int n) => Enumerable.Range(0, n).Select(i => 273.16 + i * (647.09 - 273.16) / (n - 1));

    // Surface tension depends on T only (Mulero 2012, as in CoolProp's Water.json) and is defined in two-phase only -
    // the saturation lines included, where SharpFluids hides it
    [TestMethod]
    public void SurfaceTension_MatchesCoolPropInTwoPhase()
    {
        var cases = SaturationTemperatures(40).SelectMany(t => new[] { 0.0, 0.5, 1.0 }.Select(q => (t, q, expected: CoolProp.PropsSI("I", "T", t, "Q", q, "Water")))).ToList();
        // CoolProp 6.4.2dev: 0.0757055097380121 N/m at 273.16 K
        Assert.AreEqual(0.0757055097380121, cases[0].expected, 1e-16);

        foreach (var (t, q, expected) in cases)
        {
            var w = new Water();
            w.UpdateTXExact(Temperature.FromKelvin(t), q);
            Assert.AreEqual(expected, w.SurfaceTension.NewtonPerMeter, 1e-13 * expected, $"T={t:G6} K, q={q}");
        }

        var single = new Water();
        single.UpdatePT(Pressure.FromBar(1), Temperature.FromKelvin(300));
        Assert.IsTrue(double.IsNaN(single.SurfaceTension.NewtonPerMeter), "Surface tension is only defined in two-phase.");
    }

    // Like CoolProp: on the saturation lines the saturated liquid/vapor value, NaN in between (it depends on how the
    // phases are distributed). SharpFluids reports 0 on the lines, so this is the one place they are compared. Up to 1 K
    // below Tc: closer, the saturated densities of the two solvers drift apart (see WaterParityTests.NearCriticalBand)
    // and the sound speed with them (7e-6 at 647.09 K).
    [TestMethod]
    public void SoundSpeed_OnTheSaturationLines_MatchesCoolProp()
    {
        var cases = Enumerable.Range(0, 40).Select(i => 273.16 + i * (646.0 - 273.16) / 39)
            .SelectMany(t => new[] { 0.0, 1.0 }.Select(q => (t, q, expected: CoolProp.PropsSI("A", "T", t, "Q", q, "Water")))).ToList();
        // CoolProp 8.0.0: 1402.2720536127722 m/s for the saturated liquid at 273.16 K (6.4.2dev: 1402.2720536132958, 3.7e-13
        // higher - the saturated density of its Maxwell solve against 8.0's superancillary)
        Assert.AreEqual(1402.2720536127722, cases[0].expected, 1e-10);

        foreach (var (t, q, expected) in cases)
        {
            var w = new Water();
            w.UpdateTXExact(Temperature.FromKelvin(t), q);
            Assert.IsTrue(RelErr(w.SoundSpeed.MeterPerSecond, expected) <= SaturatedStateTol, $"T={t:G6} K, q={q}: {w.SoundSpeed.MeterPerSecond} vs {expected}");

            var mid = new Water();
            mid.UpdateTXExact(Temperature.FromKelvin(t), 0.5);
            Assert.IsTrue(double.IsNaN(mid.SoundSpeed.MeterPerSecond), $"q=0.5 at T={t:G6} K should be NaN");
        }
    }
}

// The CoolProp 6.4.2dev values (SharpFluids 3.0.510, CoolProp c2bd2d99) the water port is held to, pinned so they do not
// depend on the oracle at run time. The EOS states are IAPWS-95's own check values (Tables 7 and 8 of the release):
// CoolProp agrees with the 9 digits printed there, and its full-precision values are what is pinned. The transport values
// agree with the IAPWS 2008 viscosity and IAPWS 2011 conductivity check values, as CoolProp's own tests assert.
[TestClass]
public class WaterReferenceValueTests
{
    // Same formulas, same state: only the order of floating-point operations differs
    private const double ReferenceTol = 1e-9;

    // Saturation states come from the saturation solver, converged to 1e-9 in pressure - except below ~300 K, where psat
    // is only resolved to ~5e-8 (see WaterParityTests.SaturationTol), and rhoV, proportional to it, with it
    private const double SaturationReferenceTol = 1e-8;
    private static double SaturationTolerance(double t) => t < 300 ? WaterParityTests.NearTripleSaturationPressureTol : SaturationReferenceTol;

    // UpdatePT converges the pressure to 1e-8 relative, which a gas density follows one to one
    private const double PtReferenceTol = 2e-8;

    private static void AssertRel(double expected, double actual, double tol, string what)
        => Assert.IsTrue(Math.Abs(actual - expected) <= tol * Math.Abs(expected), $"{what}: expected {expected:R}, got {actual:R} (rel {Math.Abs(actual - expected) / Math.Abs(expected):E2})");

    // IAPWS-95 Table 7: (T K, rho kg/m3) -> p Pa, cv J/kg/K, w m/s, s J/kg/K (+ h J/kg and cp J/kg/K, from CoolProp)
    private static readonly (double T, double D, double P, double Cv, double W, double S, double H, double Cp)[] Table7 =
    {
        (300, 996.556, 99241.83518674466, 4130.181115858243, 1501.51913808126, 393.0626428807713, 112652.98162361907, 4180.641665193938),
        (300, 1005.308, 20002251.52812666, 4067.983470885732, 1534.9250109621473, 387.40540099919093, 130839.81255506018, 4128.217675643049),
        (300, 1188.202, 700004703.5497442, 3461.3558020375854, 2443.579916740135, 132.6096164207601, 668517.9252354015, 3773.219434387476),
        (500, 0.435, 99967.94231759741, 1508.175413910971, 548.3142526543145, 7944.88271364604, 2928559.658042811, 1981.2493172450072),
        (500, 4.532, 999938.1248398648, 1669.9102452454263, 535.7390013452018, 6825.027252768632, 2891221.0832680603, 2279.4527878854574),
        (500, 838.025, 10000385.800921902, 3221.062186740414, 1271.2844091476063, 2566.9091854221347, 977181.6241412564, 4602.2244813901),
        (500, 1084.564, 700000405.4945503, 3074.3769300452973, 2412.008765744615, 2032.3750919065428, 1411113.9823879234, 3671.541091270489),
        (647, 358, 22038475.57065112, 6183.157276667888, 252.14507827000466, 4320.9230667548, 2028509.6934035295, 3531798.4246984622),
        (900, 0.241, 100062.55868265707, 1758.9065704447287, 724.027146529172, 9166.531938551945, 3764975.7577562546, 2221.6446851015407),
        (900, 52.615, 20000069.037213653, 1935.1052551261307, 698.4456738367786, 6590.702248509813, 3612785.554762328, 2719.285382689454),
        (900, 870.769, 700000005.7556194, 2664.2234977935705, 2019.3360824867846, 4172.238015846127, 2865524.558533538, 3580.319856905276),
    };

    [TestMethod]
    public void IapwsTable7_SinglePhaseStates()
    {
        foreach (var r in Table7)
        {
            var w = new Water { Temperature = Temperature.FromKelvin(r.T), Density = Density.FromKilogramPerCubicMeter(r.D) };
            string at = $"T={r.T} K, rho={r.D} kg/m3";
            AssertRel(r.P, w.Pressure.Pascal, ReferenceTol, "p at " + at);
            AssertRel(r.Cv, w.Cv.JoulePerKilogramKelvin, ReferenceTol, "cv at " + at);
            AssertRel(r.W, w.SoundSpeed.MeterPerSecond, ReferenceTol, "w at " + at);
            AssertRel(r.S, w.Entropy.JoulePerKilogramKelvin, ReferenceTol, "s at " + at);
            AssertRel(r.H, w.Enthalpy.JoulePerKilogram, ReferenceTol, "h at " + at);
            AssertRel(r.Cp, w.Cp.JoulePerKilogramKelvin, ReferenceTol, "cp at " + at);
        }
    }

    // IAPWS-95 Table 8: T K -> psat Pa, rhoL, rhoV kg/m3, hL, hV J/kg, sL, sV J/kg/K
    private static readonly (double T, double P, double DL, double DV, double HL, double HV, double SL, double SV)[] Table8 =
    {
        (275, 698.4512301798098, 999.8874061199016, 0.005506649185041584, 7759.722015637574, 2504289.9500403865, 28.309466959451573, 9106.601205231691),
        (450, 932203.5636288953, 890.3412497616716, 4.812003601259124, 749161.5850121274, 2774410.7798894453, 2108.658446884373, 6609.21221327822),
        (625, 16908269.318603143, 567.0903851468977, 118.2902804511449, 1686269.7594691087, 2550716.2456233953, 3801.9468301102333, 5185.061207957245),
    };

    [TestMethod]
    public void IapwsTable8_SaturationStates()
    {
        foreach (var r in Table8)
        {
            var l = new Water();
            l.UpdateTXExact(Temperature.FromKelvin(r.T), 0);
            var v = new Water();
            v.UpdateTXExact(Temperature.FromKelvin(r.T), 1);
            string at = $"T={r.T} K";
            AssertRel(r.P, l.Pressure.Pascal, SaturationTolerance(r.T), "psat at " + at);
            AssertRel(r.DL, l.Density.KilogramPerCubicMeter, SaturationReferenceTol, "rhoL at " + at);
            AssertRel(r.DV, v.Density.KilogramPerCubicMeter, SaturationTolerance(r.T), "rhoV at " + at);
            AssertRel(r.HL, l.Enthalpy.JoulePerKilogram, SaturationReferenceTol, "hL at " + at);
            AssertRel(r.HV, v.Enthalpy.JoulePerKilogram, SaturationReferenceTol, "hV at " + at);
            AssertRel(r.SL, l.Entropy.JoulePerKilogramKelvin, SaturationReferenceTol, "sL at " + at);
            AssertRel(r.SV, v.Entropy.JoulePerKilogramKelvin, SaturationReferenceTol, "sV at " + at);
        }
    }

    // Viscosity and conductivity at (T K, rho kg/m3), including the critical enhancement near (647.35 K, 322 kg/m3) and
    // the dilute-gas limit
    private static readonly (double T, double D, double Mu, double K)[] Transport =
    {
        (298.15, 998, 0.00088973510014980935, 0.607712867588055),
        (298.15, 1200, 0.0014376494666883794, 0.79903814356551861),
        (373.15, 1000, 0.00030788362234152343, 0.73013049906873162),
        (433.15, 1, 1.453832448577843E-05, 0.030083862400740173),
        (873.15, 600, 7.7430195293259953E-05, 0.48566759942448418),
        (1173.15, 400, 6.4154607848361484E-05, 0.38243955301226479),
        (647.35, 122, 2.5520676836476175E-05, 0.13092288520449896),
        (647.35, 322, 4.2961578810243147E-05, 1.4437555614266426),
        (647.35, 422, 4.9436256014949948E-05, 0.44888348728388222),
        (647.35, 750, 9.4014983175893033E-05, 0.6009613455848507),
        (298.15, 1e-14, 9.7090452193945517E-06, 0.018434188349643506),
    };

    [TestMethod]
    public void ViscosityAndConductivity_AtFixedStates()
    {
        foreach (var r in Transport)
        {
            var w = new Water { Temperature = Temperature.FromKelvin(r.T), Density = Density.FromKilogramPerCubicMeter(r.D) };
            string at = $"T={r.T} K, rho={r.D} kg/m3";
            AssertRel(r.Mu, w.DynamicViscosity.PascalSecond, ReferenceTol, "viscosity at " + at);
            AssertRel(r.K, w.Conductivity.WattPerMeterKelvin, ReferenceTol, "conductivity at " + at);
        }
    }

    // On the saturation lines: T K -> surface tension N/m, then viscosity Pa s and conductivity W/m/K of the saturated
    // liquid and vapor
    private static readonly (double T, double Sigma, double MuL, double KL, double MuV, double KV)[] Saturated =
    {
        (273.16, 0.0757055097380121, 0.0017913578521483893, 0.55559853949349081, 8.9457814641845512E-06, 0.016760576323722728),
        (300, 0.071769324052462113, 0.00085375135424305235, 0.609444986677558, 9.759577077891826E-06, 0.018562921669707941),
        (373.15, 0.058920585659229238, 0.0002815820076656736, 0.677210514516111, 1.2232152237186659E-05, 0.024570253748875514),
        (500, 0.031264474019764094, 0.00011789837693445807, 0.63943791903106173, 1.6593767239137638E-05, 0.044197188012712885),
        (600, 0.0083003258382644343, 7.5667448743232683E-05, 0.50767308001809386, 2.1276334503547485E-05, 0.093663979182223508),
        (640, 0.00082229348832465717, 5.5307299905514279E-05, 0.43251932927451503, 2.7860448210414812E-05, 0.26818312084708307),
    };

    [TestMethod]
    public void SurfaceTensionAndTransport_OnTheSaturationLines()
    {
        foreach (var r in Saturated)
        {
            var l = new Water();
            l.UpdateTXExact(Temperature.FromKelvin(r.T), 0);
            var v = new Water();
            v.UpdateTXExact(Temperature.FromKelvin(r.T), 1);
            string at = $"T={r.T} K";
            AssertRel(r.Sigma, l.SurfaceTension.NewtonPerMeter, 1e-13, "surface tension at " + at);
            AssertRel(r.MuL, l.DynamicViscosity.PascalSecond, SaturationReferenceTol, "liquid viscosity at " + at);
            AssertRel(r.KL, l.Conductivity.WattPerMeterKelvin, SaturationReferenceTol, "liquid conductivity at " + at);
            AssertRel(r.MuV, v.DynamicViscosity.PascalSecond, SaturationReferenceTol, "vapor viscosity at " + at);
            AssertRel(r.KV, v.Conductivity.WattPerMeterKelvin, SaturationReferenceTol, "vapor conductivity at " + at);
        }

        // and the heat capacities of the saturated liquid at 300 K
        var sat = new Water();
        sat.UpdateTXExact(Temperature.FromKelvin(300), 0);
        AssertRel(4180.912296564632, sat.Cp.JoulePerKilogramKelvin, SaturationReferenceTol, "cp of saturated liquid at 300 K");
        AssertRel(4130.4968852044358, sat.Cv.JoulePerKilogramKelvin, SaturationReferenceTol, "cv of saturated liquid at 300 K");
    }

    // (p Pa, T K) -> rho kg/m3, h J/kg, viscosity Pa s, conductivity W/m/K: the brine range PlantSolver lives in, steam,
    // near-critical, cold compressed liquid and both ends of the EOS's range
    private static readonly (double P, double T, double D, double H, double Mu, double K, Phases Phase)[] PtStates =
    {
        (101325, 293.15, 998.2071504679284, 84007.3008506628, 0.0010015961431205946, 0.598012355523438, Phases.Liquid),
        (3e5, 280.15, 1000.0007583946797, 29721.63011244353, 0.001426805733385662, 0.5724488968806476, Phases.Liquid),
        (5e5, 323.15, 988.208967574239, 209762.27811987884, 0.0005465965280606111, 0.640829508068384, Phases.Liquid),
        (1e6, 473.15, 4.853858845701027, 2828264.475937296, 1.5876042973405564E-05, 0.0363119377573586, Phases.Gas),
        (25e6, 650, 488.84603410096, 1876352.0773404257, 5.6551974670928765E-05, 0.41094259804705663, Phases.Supercritical),
        (1e8, 273.16, 1045.2757858619577, 95443.65792809044, 0.0016600709475576478, 0.6166234754487842, Phases.SupercriticalLiquid),
        (1e9, 2000, 612.7536360976928, 6802348.395355199, 8.308409565817687E-05, 0.8278805681566702, Phases.Supercritical),
        (1e3, 2000, 0.001083380824155317, 6588431.280574423, 7.177802986709957E-05, 0.24016196501276635, Phases.SupercriticalGas),
    };

    [TestMethod]
    public void UpdatePT_AtFixedStates()
    {
        foreach (var r in PtStates)
        {
            var w = new Water();
            w.UpdatePT(Pressure.FromPascal(r.P), Temperature.FromKelvin(r.T));
            string at = $"p={r.P} Pa, T={r.T} K";
            Assert.AreEqual(r.Phase, w.Phase, "phase at " + at);
            AssertRel(r.D, w.Density.KilogramPerCubicMeter, PtReferenceTol, "density at " + at);
            AssertRel(r.H, w.Enthalpy.JoulePerKilogram, PtReferenceTol, "enthalpy at " + at);
            AssertRel(r.Mu, w.DynamicViscosity.PascalSecond, PtReferenceTol, "viscosity at " + at);
            AssertRel(r.K, w.Conductivity.WattPerMeterKelvin, PtReferenceTol, "conductivity at " + at);
        }
    }
}
