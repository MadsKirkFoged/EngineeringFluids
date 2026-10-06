using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;

namespace TestProject;

// Water against SharpFluids (3.0.518, CoolProp 8.0.0, IAPWS-95), update by update and region by region: the same inputs go
// into SharpFluids' Fluid and into Water, and every property both expose must agree. Built like SharpFluidsParityTests,
// which lists the SharpFluids behaviour common to every fluid (Helmholtz diagnostics that are 0, sound speed 0 in
// two-phase, surface tension 0 on the saturation lines and stale in single phase, update-dependent quality sentinels).
//
// SharpFluids' UpdatePX/XT/PH/PS map to the Exact variants (the fast ones read the ancillary fits in two-phase; they are
// checked against the Exact ones in WaterFastVsExactTests); everything else to the method of the same name.
//
// Each test case runs all its SharpFluids flashes first and only then Water's, so a broken oracle call shows up as such
// and not as an EngineeringFluids failure.
//
// The cases are (update, region). Besides the phase regions there are two of their own: NearCritical (two-phase within
// 0.25 K of Tc, where the dome is so flat that two converged saturation solves differ by ~1e-6) and RangeEdge (the
// triple point, 2000 K and 1 GPa, where every flash's search interval ends - a failure there is a boundary-handling
// problem of that flash, not of the EOS).
//
// Water's own oracle quirks, each pinned by a Known* test below (so a fix in SharpFluids shows up as a failing test
// there):
//  - SharpFluids answers some inputs with a state that does not satisfy them, or with an unphysical one (negative
//    pressure): TS near the density maximum (the stretched-liquid root). Such an answer is set aside, and Water must give
//    a valid state for the inputs instead.
//  - Where SharpFluids fails outright (the PT flash below the melting line - from CoolProp 8 on above Pc too: ice VI at
//    1 GPa melts at 301 K - ...), Water must reproduce the reference state the inputs came from.
//  - Near the density maximum (0-10 C) the entropy hardly depends on pressure ((dp/ds)_T up to 6e7 Pa per J/kg/K), so
//    CoolProp's TS flash, converged in s, leaves the pressure up to ~2e-5 off: there the pressure - and the enthalpy and
//    Tsat that follow from it - are compared with IllConditionedPressureTol.
//  - A liquid's (h, s) fix its pressure only as well as the enthalpy is met (dh = v dp along the isentrope), and CoolProp's
//    HS misses h by up to 1.1e-8: HS pressures of liquid are compared allowing for both systems' misses (LoosePressure).
//  - DP of liquid colder than the temperature of maximum density has two roots and CoolProp takes the warm one: that
//    band has its own test (WaterDensityMaximumTests.UpdateDP_NearTheDensityMaximum_GivesTheSameRootAsCoolProp).
// What CoolProp 6.4 did and 8 no longer does (the *_MatchesCoolProp tests below): its PT flash failed between 0.9999 x
// p_triple and the melting line's 611.657 Pa; its PQ flash reported the liquid's pressure; its PH flash gave the
// low-pressure saturated liquid a negative quality; its DS flash reported another entropy on the saturated-vapor line;
// its DH/DS flashes failed for liquid at the triple-point temperature, its PH/PS flashes for cold liquid at 1 GPa; its HS
// flash took 1-3 s for liquid below ~450 K and missed the input; within 0.6 mK of Tc its QT flash read linear "critical
// splines". The two-phase reference states still stop 3.7 mK below Tc (22.063 MPa).
[TestClass]
public class WaterParityTests
{
    // CoolProp 8's critical point, located on the EOS (1.3e-11 K and 2.2e-6 Pa below the tabulated 647.096 K and
    // 22064000 Pa, IAPWS-95's reducing state), as the model carries it, and the triple point
    internal static readonly double Tc = WaterModel.Critical.Temperature.Kelvin;
    internal static readonly double Pc = WaterModel.Critical.Pressure.Pascal;
    internal static readonly double Ptriple = WaterModel.TripleLiquid.Pressure.Pascal;
    private const double PmaxEos = 1e9;

    // The density-maximum band: liquid from the triple point to 10 C
    internal const double ColdLiquidTmax = 283.15;

    internal static class Regions
    {
        public const string ColdLiquid = "ColdLiquid";             // liquid at or below 10 C, any pressure
        public const string Liquid = "Liquid";                     // subcooled liquid below Pc, above 10 C
        public const string CompressedLiquid = "CompressedLiquid"; // T < Tc, p >= Pc, above 10 C
        public const string Steam = "Steam";                       // vapor below Pc (superheated, or above Tc)
        public const string Supercritical = "Supercritical";       // T > Tc, p >= Pc
        public const string SaturatedLiquid = "SaturatedLiquid";   // q = 0
        public const string TwoPhase = "TwoPhase";                 // q = 0.5
        public const string SaturatedVapor = "SaturatedVapor";     // q = 1
        public const string NearCritical = "NearCritical";         // two-phase within NearCriticalBand of Tc
        public const string RangeEdge = "RangeEdge";               // at the EOS's limits: the triple point, 2000 K, 1 GPa
    }

    // The saturation dome is flat near the critical point, so the saturated densities both systems converge to (each to
    // its own pressure tolerance) differ by up to ~1e-6 there (8.8e-7 at 647.09 K, 6 mK below Tc), and cp, cv and the
    // conductivity of the saturated states - which diverge at Tc - by up to ~1e-4. Two-phase states this close to Tc are
    // compared with the NearCritical tolerances.
    private const double NearCriticalBand = 0.25; // K below Tc
    private const double NearCriticalStateTol = 1e-5;
    private const double NearCriticalPropertyTol = 1e-3;
    private const double NearCriticalQualityTol = 1e-4;

    // At the EOS's limits: within 10 mK of the triple point (where IAPWS-95 puts h = s = 0, so relative residuals in h
    // and s are measured against the floor of 1 J/kg), at its maximum temperature and at its maximum pressure. Every
    // flash's search interval ends exactly there, so these states are kept apart from the interior: a failure here is a
    // boundary-handling problem of that flash.
    private const double RangeEdgeTripleBand = 0.01; // K above the triple point

    // One state as a system reports it (SI, NaN for "not available")
    internal sealed record Snapshot(bool Failed, string Error, double T, double P, double D, double H, double S, double U,
        double Cp, double Cv, double W, double Mu, double K, double Pr, double Sigma, double Z, double Q, int Phase,
        double Tsat, double GasD, double LiqD)
    {
        public static Snapshot Failure(string error) => new(true, error, double.NaN, double.NaN, double.NaN, double.NaN,
            double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
            double.NaN, double.NaN, -1, double.NaN, double.NaN, double.NaN);

        public override string ToString() => Failed ? "failed: " + Error
            : string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, P={P:G9} Pa, D={D:G9} kg/m3, h={H:G9} J/kg, s={S:G9} J/kg/K, q={Q:G3}, {(Phases)Phase}");
    }

    // A reference state from SharpFluids (CoolProp), from which each update's inputs are taken
    internal sealed record State(double T, double P, double D, double H, double S, double Q, string Region)
    {
        public bool OnSaturationLine => Q == 0 || Q == 1;
        public bool TwoPhase => Q >= 0 && Q <= 1;
        public bool LiquidLike => Q == 0 || (Q < 0 && D > 322.0);
        public override string ToString() => string.Create(CultureInfo.InvariantCulture, $"{Region} T={T:G9} K, P={P:G9} Pa, D={D:G9} kg/m3, q={Q}");
    }

    private static double V(double? x) => x ?? double.NaN;

    internal static Snapshot FromSharpFluids(Fluid f) => new(
        f.FailState, "", V(f.Temperature?.Kelvins), V(f.Pressure?.Pascal), V(f.Density?.KilogramPerCubicMeter),
        V(f.Enthalpy?.JoulePerKilogram), V(f.Entropy?.JoulePerKilogramKelvin), V(f.InternalEnergy?.JoulePerKilogram),
        V(f.Cp?.JoulePerKilogramKelvin), V(f.Cv?.JoulePerKilogramKelvin), V(f.SoundSpeed?.MeterPerSecond),
        V(f.DynamicViscosity?.NewtonSecondPerMeterSquared), V(f.Conductivity?.WattPerMeterKelvin), f.Prandtl,
        V(f.SurfaceTension?.NewtonPerMeter), f.Compressibility, f.Quality, (int)(f.Phase ?? SharpFluids.Phases.Unknown),
        V(f.Tsat?.Kelvins), V(f.GasDensity?.KilogramPerCubicMeter), V(f.LiquidDensity?.KilogramPerCubicMeter));

    internal static Snapshot FromWater(Water w) => new(
        false, "", w.Temperature.Kelvin, w.Pressure.Pascal, w.Density.KilogramPerCubicMeter, w.Enthalpy.JoulePerKilogram,
        w.Entropy.JoulePerKilogramKelvin, w.InternalEnergy.JoulePerKilogram, w.Cp.JoulePerKilogramKelvin, w.Cv.JoulePerKilogramKelvin,
        w.SoundSpeed.MeterPerSecond, w.DynamicViscosity.PascalSecond, w.Conductivity.WattPerMeterKelvin, w.Prandtl,
        w.SurfaceTension.NewtonPerMeter, w.Compressibility, w.Quality, (int)w.Phase, w.Tsat.Kelvin,
        w.GasDensity.KilogramPerCubicMeter, w.LiquidDensity.KilogramPerCubicMeter);

    internal static Snapshot RunSharpFluids(Action<Fluid> update)
    {
        var f = new Fluid(FluidList.Water);
        update(f);
        return FromSharpFluids(f);
    }

    // The exceptions Water throws for inputs it has no state for. Anything else - NotImplementedException included -
    // is a bug and fails the test.
    internal static Snapshot RunWater(Action<Water> update)
    {
        var w = new Water();
        try
        {
            update(w);
            return FromWater(w);
        }
        catch (Exception e) when (e is InvalidOperationException or ArgumentOutOfRangeException)
        {
            return Snapshot.Failure(e.Message);
        }
    }

    // ------------------------------------------------------------------
    // Reference states
    // ------------------------------------------------------------------
    // Single phase: every temperature at every pressure. The first nine temperatures are the density-maximum band
    // (277.13 K is the maximum at 1 atm); the pressures run from 611.7 Pa, just above the triple point (CoolProp's PT
    // flash fails between it and 611.657 Pa, see the Known tests), to the EOS's 1 GPa.
    internal static readonly double[] GridTemperatures =
    {
        273.16, 274.15, 275.15, 276.15, 277.13, 278.15, 279.15, 281.15, 283.15,
        293.15, 313.15, 343.15, 373.15, 423.15, 473.15, 523.15, 573.15, 623.15, 645.0, 650.0,
        673.15, 773.15, 873.15, 1073.15, 1273.15, 1573.15, 2000.0,
    };

    internal static readonly double[] GridPressures =
    {
        611.7, 1e3, 2e3, 5e3, 1e4, 3e4, 1e5, 101325, 3e5, 1e6, 3e6, 1e7, 2e7, 2.5e7, 5e7, 1e8, 3e8, 1e9,
    };

    // Two-phase: from just above the triple point to 3.7 mK below Tc, at q = 0, 0.5 and 1, by pressure (PX) and by
    // temperature (QT, from the triple point itself)
    internal static readonly double[] SaturationPressures =
        Enumerable.Range(0, 18).Select(i => Math.Exp(Math.Log(611.7) + i * (Math.Log(2e7) - Math.Log(611.7)) / 17))
            .Concat(new[] { 2.1e7, 2.2e7, 2.205e7, 2.206e7, 2.2063e7 }).ToArray();

    internal static readonly double[] SaturationTemperatures = { 273.16, 283.15, 300, 373.15, 450, 550, 620, 640, 646, 647.09 };

    // A single-phase grid state this close to the saturation pressure is left to the saturation-line states: the exact
    // flashes put a density within 1e-9 of a saturated one ON the line (their DomeEdgeBand), and for a liquid near the
    // triple point that band is 2 Pa wide - 273.16 K at 611.7 Pa is a liquid 0.045 Pa above psat to CoolProp's DT flash,
    // and saturated liquid to Water's.
    private const double NearSaturationBand = 1e-4;

    internal static readonly Lazy<List<State>> States = new(BuildStates);

    private static List<State> BuildStates()
    {
        var states = new List<State>();
        var saturation = new Fluid(FluidList.Water);

        foreach (double p in GridPressures)
        {
            foreach (double t in GridTemperatures)
            {
                if (t < Tc && Math.Abs(p / saturation.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal - 1) < NearSaturationBand)
                    continue;
                var f = new Fluid(FluidList.Water);
                f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t));
                if (f.FailState || f.Temperature is null)
                    continue;
                double d = f.Density!.KilogramPerCubicMeter;
                bool liquid = t < Tc && (p >= Pc || d > 322.0);
                string region = IsRangeEdge(t, p) ? Regions.RangeEdge
                    : !liquid ? (p >= Pc ? Regions.Supercritical : Regions.Steam)
                    : t <= ColdLiquidTmax ? Regions.ColdLiquid
                    : p >= Pc ? Regions.CompressedLiquid : Regions.Liquid;
                states.Add(new State(t, p, d, f.Enthalpy!.JoulePerKilogram, f.Entropy!.JoulePerKilogramKelvin, -1, region));
            }
        }

        foreach (double p in SaturationPressures)
        {
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
            {
                var f = new Fluid(FluidList.Water);
                f.UpdatePX(EngineeringUnits.Pressure.FromPascal(p), q);
                if (f.FailState || f.Temperature is null)
                    continue;
                // The requested pressure (CoolProp 6.4 reported the liquid's own pressure on the liquid side, up to 4e-8
                // off the input; CoolProp 8 reports the input)
                double t = f.Temperature.Kelvins;
                states.Add(new State(t, p, f.Density!.KilogramPerCubicMeter, f.Enthalpy!.JoulePerKilogram,
                    f.Entropy!.JoulePerKilogramKelvin, q, TwoPhaseRegion(t, p, q)));
            }
        }

        foreach (double t in SaturationTemperatures)
        {
            foreach (double q in new[] { 0.0, 0.5, 1.0 })
            {
                var f = new Fluid(FluidList.Water);
                f.UpdateXT(q, EngineeringUnits.Temperature.FromKelvins(t));
                if (f.FailState || f.Temperature is null)
                    continue;
                // SharpFluids rounds through decimal, which puts the triple-point pressure a hair below the EOS's own
                double p = Math.Max(f.Pressure!.Pascal, Ptriple);
                states.Add(new State(t, p, f.Density!.KilogramPerCubicMeter, f.Enthalpy!.JoulePerKilogram,
                    f.Entropy!.JoulePerKilogramKelvin, q, TwoPhaseRegion(t, p, q)));
            }
        }

        return states;
    }

    private static bool IsRangeEdge(double t, double p) => t < 273.16 + RangeEdgeTripleBand || t >= 2000.0 || p >= PmaxEos;

    private static string TwoPhaseRegion(double t, double p, double q)
        => IsRangeEdge(t, p) ? Regions.RangeEdge
            : Tc - t < NearCriticalBand ? Regions.NearCritical
            : q == 0 ? Regions.SaturatedLiquid : q == 1 ? Regions.SaturatedVapor : Regions.TwoPhase;

    // ------------------------------------------------------------------
    // The updates, each as (SharpFluids call, Water call, which inputs it takes, which states it applies to)
    // ------------------------------------------------------------------
    internal enum Input { T, P, D, H, S, Q }

    internal sealed record Flash(string Name, Action<Fluid, State> SharpFluids, Action<Water, State> Water, Input A, Input B, Func<State, bool> Applies);

    private static EngineeringUnits.Pressure P(State s) => EngineeringUnits.Pressure.FromPascal(s.P);
    private static EngineeringUnits.Temperature T(State s) => EngineeringUnits.Temperature.FromKelvins(s.T)!;
    private static EngineeringUnits.Density D(State s) => EngineeringUnits.Density.FromKilogramPerCubicMeter(s.D);
    private static EngineeringUnits.SpecificEnergy H(State s) => EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(s.H);
    private static EngineeringUnits.SpecificEntropy S(State s) => EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(s.S);

    internal static readonly Dictionary<string, Flash> Flashes = new[]
    {
        new Flash("PT", (f, s) => f.UpdatePT(P(s), T(s)), (w, s) => w.UpdatePT(Pressure.FromPascal(s.P), Temperature.FromKelvin(s.T)),
            Input.P, Input.T, s => !s.TwoPhase),
        new Flash("PX", (f, s) => f.UpdatePX(P(s), s.Q), (w, s) => w.UpdatePXExact(Pressure.FromPascal(s.P), s.Q),
            Input.P, Input.Q, s => s.TwoPhase),
        new Flash("XT", (f, s) => f.UpdateXT(s.Q, T(s)), (w, s) => w.UpdateXTExact(s.Q, Temperature.FromKelvin(s.T)),
            Input.T, Input.Q, s => s.TwoPhase),
        new Flash("PH", (f, s) => f.UpdatePH(P(s), H(s)), (w, s) => w.UpdatePHExact(Pressure.FromPascal(s.P), Enthalpy.FromJoulePerKilogram(s.H)),
            Input.P, Input.H, _ => true),
        new Flash("PS", (f, s) => f.UpdatePS(P(s), S(s)), (w, s) => w.UpdatePSExact(Pressure.FromPascal(s.P), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.P, Input.S, _ => true),
        new Flash("DT", (f, s) => f.UpdateDT(D(s), T(s)), (w, s) => w.UpdateDT(Density.FromKilogramPerCubicMeter(s.D), Temperature.FromKelvin(s.T)),
            Input.D, Input.T, _ => true),
        // The density-maximum band has two DP roots; WaterDensityMaximumTests covers it
        new Flash("DP", (f, s) => f.UpdateDP(D(s), P(s)), (w, s) => w.UpdateDP(Density.FromKilogramPerCubicMeter(s.D), Pressure.FromPascal(s.P)),
            Input.D, Input.P, s => !(s.Q < 0 && s.LiquidLike && s.T <= ColdLiquidTmax)),
        new Flash("DH", (f, s) => f.UpdateDH(D(s), H(s)), (w, s) => w.UpdateDH(Density.FromKilogramPerCubicMeter(s.D), Enthalpy.FromJoulePerKilogram(s.H)),
            Input.D, Input.H, _ => true),
        new Flash("DS", (f, s) => f.UpdateDS(D(s), S(s)), (w, s) => w.UpdateDS(Density.FromKilogramPerCubicMeter(s.D), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.D, Input.S, _ => true),
        new Flash("TS", (f, s) => f.UpdateTS(T(s), S(s)), (w, s) => w.UpdateTS(Temperature.FromKelvin(s.T), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.T, Input.S, _ => true),
        new Flash("HS", (f, s) => f.UpdateHS(H(s), S(s)), (w, s) => w.UpdateHS(Enthalpy.FromJoulePerKilogram(s.H), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.H, Input.S, _ => true),
    }.ToDictionary(f => f.Name);

    // Every (update, region) pair with at least one state
    public static IEnumerable<object[]> Cases()
    {
        string[] regions = { Regions.ColdLiquid, Regions.Liquid, Regions.CompressedLiquid, Regions.Steam, Regions.Supercritical,
            Regions.SaturatedLiquid, Regions.TwoPhase, Regions.SaturatedVapor, Regions.NearCritical, Regions.RangeEdge };
        foreach (Flash flash in Flashes.Values)
            foreach (string region in regions)
                if (States.Value.Any(s => s.Region == region && flash.Applies(s)))
                    yield return new object[] { flash.Name, region };
    }

    // ------------------------------------------------------------------
    // Tolerances (relative, against max(|SharpFluids value|, floor))
    // ------------------------------------------------------------------
    private sealed record Check(string Name, Func<Snapshot, double> Get, double Tol, double Floor, Func<Snapshot, bool>? When = null);

    // Two implementations of the same EOS agree to ~1e-9 in the state variables; inverse flashes amplify that (as for
    // Ammonia at 500 MPa). Near the triple point the saturation pressure itself is only resolved to ~5e-8: the liquid's
    // p = rho R T (1 + delta alphaR_delta) is a 5e-6 remainder of terms of order 1, which leaves ~1.5e-8 psat of
    // floating-point noise in it (CoolProp's own QT and TS flashes give psat(273.16 K) 4.9e-8 apart).
    internal const double StateTol = 5e-7;

    // Properties evaluated at the state (derivatives of the EOS, transport) - Ammonia's tolerance
    internal const double PropertyTol = 1e-6;

    // Near the density maximum the entropy barely depends on pressure ((ds/dp)_T = -v*alpha, alpha ~ 0 at 4 C; (dp/ds)_T
    // is 3e7 - 6e7 Pa per J/kg/K at 5 - 6 C), so a TS flash converged in s fixes p only loosely: CoolProp 8's TS leaves it
    // up to 2.1e-5 off the reference state there (279.15 K, 1 kPa: 1.3e-5 from Water's; 278.15 K, 1 MPa: 1.3e-5, where it
    // misses s by 2.4e-7 J/kg/K) - CoolProp 6.4's up to 4.1e-6 - while Water's, which meets s to rounding, is up to 1.1e-5
    // off it, the 2e-10 J/kg/K by which the two EOS implementations' s of the reference state differ. Used for the
    // pressure of TS states at or below 10 C, and for what follows from it: the enthalpy (dh = v dp at constant T) and Tsat.
    private const double IllConditionedPressureTol = 5e-5;

    private const double QualityTol = 1e-7;

    // A liquid's pressure is the stiffest thing in the EOS: (dp/drho) rho ~ 2 GPa, so the last bits of a converged
    // density are ~1e-3 Pa of pressure, and at 1 kPa CoolProp's PT flash already reports p 5.2e-7 off its own input.
    // Liquid pressures are compared against at least this much.
    private const double LiquidPressureFloor = 1e4; // Pa

    private static readonly Check[] Checks =
    {
        new("Temperature", s => s.T, StateTol, 1),
        new("Pressure", s => s.P, StateTol, 1),
        new("Density", s => s.D, StateTol, 1e-3),
        new("Enthalpy", s => s.H, StateTol, 1e3),
        new("Entropy", s => s.S, StateTol, 10),
        new("InternalEnergy", s => s.U, StateTol, 1e3),
        new("Cp", s => s.Cp, PropertyTol, 1),
        new("Cv", s => s.Cv, PropertyTol, 1),
        new("DynamicViscosity", s => s.Mu, PropertyTol, 1e-9),
        new("Conductivity", s => s.K, PropertyTol, 1e-6),
        new("Prandtl", s => s.Pr, PropertyTol, 1e-6),
        new("Compressibility", s => s.Z, PropertyTol, 1),
        new("GasDensity", s => s.GasD, StateTol, 1e-3),
        new("LiquidDensity", s => s.LiqD, StateTol, 1e-3),
        // SharpFluids: 0 whenever quality is in [0, 1]
        new("SoundSpeed", s => s.W, PropertyTol, 1, s => !(s.Q is >= 0 and <= 1)),
        // SharpFluids: 0 on the saturation lines, stale in single phase. It is a function of T only, but one that falls
        // to 0 as (1 - T/Tc)^1.233, so near Tc a 1e-13 difference in T is 1e-7 in sigma.
        new("SurfaceTension", s => s.Sigma, PropertyTol, 1e-9, s => s.Q is > 0 and < 1),
        // SharpFluids: the state's own temperature below the triple-point pressure
        new("Tsat", s => s.Tsat, StateTol, 1, s => s.P >= Ptriple),
    };

    // A two-phase density is v = vL + q (vV - vL), and at low pressure vV/vL is up to 2e5: a quality that differs by
    // 1e-9 - the difference between two saturation solves' hL, divided by the latent heat - moves the density of a
    // state near q = 0 by up to 2e-4. So in two-phase the density is compared in specific volume, allowing this much
    // quality difference on top of StateTol (seen: 1.8e-10 at 5 kPa).
    private const double TwoPhaseQualityTol = 2e-9;

    // In two-phase both evaluate these at the bulk state (Tsat, mixture density), as CoolProp does - the compressibility
    // too (1 + delta alphaR_delta there, not p/(rho R T)), and inside the dome that can be anything, negative included
    private static readonly HashSet<string> BulkProperties = new() { "Cp", "Cv", "DynamicViscosity", "Conductivity", "Prandtl", "Compressibility" };

    // A liquid's (h, s) fix its pressure only through dh = v dp along the isentrope, so an HS flash's pressure is as good
    // as the enthalpy it meets: CoolProp 8's lands up to 1.1e-8 off h on the saturated-liquid line (13 kPa: 2.4 Pa off p),
    // Water's within 1e-9 of max(|h|, 0.01 R Tc / M). The pressure, and Tsat, are compared allowing rho times both misses.
    private const double HsEnthalpyTol = 1e-9;

    // The pressure difference an ill-conditioned flash of a liquid leaves (TS near the density maximum, HS), or null
    private static double? LoosePressure(string flash, State state, Snapshot sf, Snapshot ef)
    {
        if (flash == "TS" && state.LiquidLike && state.T <= ColdLiquidTmax)
            return IllConditionedPressureTol * Math.Abs(sf.P);
        if (flash == "HS" && state.LiquidLike)
        {
            double hFloor = 0.01 * WaterModel.GasConstant.JoulePerMoleKelvin / WaterModel.MolarMass.KilogramPerMole * Tc;
            double dh = Math.Abs(sf.H - state.H) + Math.Abs(ef.H - state.H) + HsEnthalpyTol * Math.Max(Math.Abs(state.H), hFloor);
            return sf.D * dh;
        }
        return null;
    }

    // The relative tolerance of check c, or null to skip it
    private static double? Tolerance(Check c, string flash, State state, Snapshot sf, Snapshot ef)
    {
        bool isState = c.Tol == StateTol;
        if (state.Region == Regions.NearCritical)
            return isState ? NearCriticalStateTol : NearCriticalPropertyTol;

        if (LoosePressure(flash, state, sf, ef) is double dp)
        {
            switch (c.Name)
            {
                case "Pressure":
                    return c.Tol + dp / Math.Abs(sf.P);
                case "Enthalpy" or "InternalEnergy":
                    return c.Tol + dp / sf.D / Math.Max(Math.Abs(c.Get(sf)), c.Floor);
                case "Tsat" when sf.P >= Ptriple:
                    var w = new Water();
                    double t0 = w.GetSatTemperature(Pressure.FromPascal(Math.Max(sf.P - dp, Ptriple))).Kelvin;
                    double t1 = w.GetSatTemperature(Pressure.FromPascal(sf.P + dp)).Kelvin;
                    return c.Tol + Math.Abs(t1 - t0) / sf.Tsat;
            }
        }

        if (c.Name is "Pressure" && sf.D > 322.0 && Math.Abs(sf.P) < LiquidPressureFloor)
            return c.Tol * LiquidPressureFloor / Math.Max(Math.Abs(sf.P), c.Floor);

        // Whichever system calls the state two-phase: in HS a saturated liquid near the triple point can be a liquid to
        // CoolProp and a two-phase state of quality 1.3e-9 to Water, 0.8 microK colder (611.7 Pa) - along the dome there the
        // isotherms and the saturated-liquid line are all but parallel in (h, s)
        Snapshot? twoPhase = sf.Q is >= 0 and <= 1 ? sf : ef.Q is >= 0 and <= 1 ? ef : null;
        if (twoPhase is not null)
        {
            double qualityTerm = TwoPhaseQualityTol * sf.D * Math.Abs(1 / twoPhase.GasD - 1 / twoPhase.LiqD);
            if (c.Name is "Density")
                return c.Tol + qualityTerm;
            // Where the mixture density itself is that loosely determined, the bulk properties are left to
            // WaterPropertyTests, which compares them at one and the same bulk state
            if (BulkProperties.Contains(c.Name) && qualityTerm > c.Tol)
                return null;
        }
        return c.Tol;
    }

    // ------------------------------------------------------------------
    // The comparison
    // ------------------------------------------------------------------
    // A share of each case's states must be compared, so a case cannot pass by both systems failing everywhere
    private const double MinComparedFraction = 0.5;

    [DataTestMethod]
    [DynamicData(nameof(Cases), DynamicDataSourceType.Method)]
    public void Update_GivesTheSameResultAsSharpFluids(string flashName, string region)
    {
        Flash flash = Flashes[flashName];
        List<State> states = States.Value.Where(s => s.Region == region && flash.Applies(s)).ToList();

        // The oracle for every state first, then Water
        List<Snapshot> sharp = states.Select(s => RunSharpFluids(f => flash.SharpFluids(f, s))).ToList();
        List<Snapshot> water = states.Select(s => RunWater(w => flash.Water(w, s))).ToList();

        var problems = new List<string>();
        var worst = Checks.ToDictionary(c => c.Name, _ => (err: 0.0, at: ""));
        int compared = 0, bothFailed = 0, onlyWaterSolved = 0;
        var sharpFluidsInvalid = new List<string>();

        for (int i = 0; i < states.Count; i++)
        {
            State state = states[i];
            Snapshot sf = sharp[i], ef = water[i];

            if (sf.Failed || ef.Failed)
            {
                if (sf.Failed && ef.Failed)
                    bothFailed++;
                else if (sf.Failed && ReproducesReferenceState(ef, state))
                    onlyWaterSolved++; // CoolProp gave up on an input whose state Water found correctly
                else
                    problems.Add($"{state}: SharpFluids {(sf.Failed ? "failed" : "succeeded")}, Water {(ef.Failed ? "failed: " + ef.Error : "succeeded with " + ef)}");
                continue;
            }

            // SharpFluids answered with a state that does not satisfy the inputs or cannot exist: Water must not copy it
            if (!IsValidAnswer(sf, state, flash))
            {
                if (IsValidAnswer(ef, state, flash))
                    sharpFluidsInvalid.Add($"{state}: SharpFluids gave {sf}");
                else
                    problems.Add($"{state}: neither system gave a valid state. SharpFluids {sf}; Water {ef}");
                continue;
            }

            compared++;

            // Quality: SharpFluids' sentinels mean single phase. A state on a saturation line may be called saturated
            // (q = 0/1, or within 1e-9 of it) by one system and single-phase by the other - the same physical state,
            // whose T, p, rho, h and s are still compared below.
            double sfQ = sf.Q is >= 0 and <= 1 ? sf.Q : -1;
            double twoPhaseQ = sfQ == -1 ? ef.Q : sfQ;
            bool boundaryAmbiguity = (sfQ == -1) != (ef.Q == -1) && (state.OnSaturationLine || twoPhaseQ <= 1e-9 || twoPhaseQ >= 1 - 1e-9);
            if (!boundaryAmbiguity)
            {
                if (!(Math.Abs(sfQ - ef.Q) <= (state.Region == Regions.NearCritical ? NearCriticalQualityTol : QualityTol)))
                    problems.Add($"{state}: Quality SharpFluids {sfQ} vs Water {ef.Q}");
                if (sf.Phase != ef.Phase)
                    problems.Add($"{state}: Phase SharpFluids {(Phases)sf.Phase} vs Water {(Phases)ef.Phase}");
            }

            foreach (Check c in Checks)
            {
                if (c.When is not null && !(c.When(sf) && c.When(ef)))
                    continue;
                if (boundaryAmbiguity && c.Name is "SoundSpeed" or "SurfaceTension" or "GasDensity" or "LiquidDensity" or "Cp" or "Cv" or "DynamicViscosity" or "Conductivity" or "Prandtl" or "Compressibility")
                    continue; // saturated vs single-phase conventions differ for these; the state itself is compared above
                if (Tolerance(c, flashName, state, sf, ef) is not double tol)
                    continue;
                double a = c.Get(sf), b = c.Get(ef);
                double err = Math.Abs(a - b) / Math.Max(Math.Abs(a), c.Floor);
                if (!(err <= tol))
                    problems.Add(string.Create(CultureInfo.InvariantCulture, $"{state}: {c.Name} SharpFluids {a:G10} vs Water {b:G10} (rel {err:E1})"));
                if (err > worst[c.Name].err)
                    worst[c.Name] = (err, state.ToString());
            }
        }

        var report = new StringBuilder($"{flashName}/{region}: {states.Count} states, {compared} compared, {bothFailed} failed in both, " +
            $"{onlyWaterSolved} solved only by Water (checked against the reference state) and {sharpFluidsInvalid.Count} answered invalidly by SharpFluids.\n");
        foreach (string invalid in sharpFluidsInvalid.Take(5))
            report.AppendLine("  SharpFluids invalid: " + invalid);
        foreach (var (name, (err, at)) in worst.Where(w => w.Value.err > 0))
            report.AppendLine(string.Create(CultureInfo.InvariantCulture, $"  {name,-17} worst rel {err:E1}  at {at}"));
        Console.WriteLine(report);

        Assert.AreEqual(0, problems.Count, $"{problems.Count} differences for {flashName}/{region}:\n  " + string.Join("\n  ", problems.Take(25)) + "\n" + report);
        Assert.IsTrue(compared >= MinComparedFraction * states.Count, $"Only {compared} of {states.Count} states compared for {flashName}/{region}.\n{report}");
    }

    private static bool Close(double a, double b, double floor) => Math.Abs(a - b) <= 1e-6 * Math.Max(Math.Abs(b), floor);

    // The inputs of every update come from a reference state, so when SharpFluids gives up but Water does not, Water
    // must have found that very state.
    internal static bool ReproducesReferenceState(Snapshot s, State state)
        => !s.Failed && Close(s.T, state.T, 1) && Close(s.P, state.P, 1) && Close(s.D, state.D, 1e-3)
            && Close(s.H, state.H, 1e3) && Close(s.S, state.S, 10);

    private static bool Satisfies(Snapshot s, State state, Input input) => input switch
    {
        Input.T => Close(s.T, state.T, 1),
        Input.P => Close(s.P, state.P, 1),
        Input.D => Close(s.D, state.D, 1e-3),
        Input.H => Close(s.H, state.H, 1e3),
        Input.S => Close(s.S, state.S, 10),
        _ => Math.Abs(s.Q - state.Q) <= 1e-9,
    };

    // A state that satisfies the update's inputs and can exist: positive pressure within twice the EOS's range, and a
    // quality in [0, 1] (give or take rounding) when it says two-phase
    internal static bool IsValidAnswer(Snapshot s, State state, Flash flash)
        => !s.Failed && Satisfies(s, state, flash.A) && Satisfies(s, state, flash.B)
            && s.P > 0 && s.P <= 2 * PmaxEos
            && ((Phases)s.Phase != Phases.Twophase || s.Q is >= -1e-12 and <= 1 + 1e-12);

    // ------------------------------------------------------------------
    // Constants, limits and saturation helpers
    // ------------------------------------------------------------------
    [TestMethod]
    public void LimitsAndConstants_MatchSharpFluids()
    {
        var f = new Fluid(FluidList.Water);
        f.UpdatePT(EngineeringUnits.Pressure.FromBar(1), EngineeringUnits.Temperature.FromKelvins(300)); // MolarMass is only set by an update
        var w = new Water();

        // CoolProp: Tmin 273.16 K (the triple point), Tmax 2000 K, p_triple 611.6548008968684 Pa, pmax 1 GPa
        Assert.AreEqual(f.LimitTemperatureMin!.Kelvins, w.LimitTemperatureMin.Kelvin, 1e-12);
        Assert.AreEqual(f.LimitTemperatureMax!.Kelvins, w.LimitTemperatureMax.Kelvin, 1e-12);
        Assert.AreEqual(f.LimitPressureMin!.Pascal, w.LimitPressureMin.Pascal, 1e-9);
        Assert.AreEqual(f.LimitPressureMax!.Pascal, w.LimitPressureMax.Pascal, 1e-3);
        Assert.AreEqual(f.CriticalTemperature!.Kelvins, w.CriticalTemperature.Kelvin, 1e-12);
        Assert.AreEqual(f.CriticalPressure!.Pascal, w.CriticalPressure.Pascal, 1e-6);
        Assert.AreEqual(f.T_freeze!.Kelvins, w.T_freeze.Kelvin, 1e-12);
        Assert.AreEqual(f.MolarMass!.KilogramPerMole, w.MolarMass.KilogramPerMole, 1e-15);
    }

    // The exact saturation solvers of both agree to ~1e-9 (SolveAtT/SolveAtP converge the pressure to 1e-9) - except
    // that below ~300 K the EOS's liquid pressure carries floating-point noise of up to 1.5e-8 psat (see StateTol), so
    // psat itself is only resolved to ~5e-8 there by either (and Tsat to 2.5e-9)
    internal const double SaturationTol = 1e-8;
    internal const double NearTripleSaturationPressureTol = 2e-7;
    internal static double SaturationPressureTol(double t) => t < 300 ? NearTripleSaturationPressureTol : SaturationTol;

    [TestMethod]
    public void GetSatTemperatureAndPressure_MatchSharpFluids()
    {
        var f = new Fluid(FluidList.Water);

        // From the triple-point pressure to 0.9999 Pc (7 mK below Tc), and from the triple point to 5 mK below Tc
        // (SharpFluids keeps 15 significant digits: its triple-point pressure rounds a hair above the model's, and below it
        // its GetSatTemperature returns null)
        double pLow = Ptriple * (1 + 1e-14);
        double[] pressures = Enumerable.Range(0, 30).Select(i => i == 0 ? pLow : Math.Exp(Math.Log(pLow) + i * (Math.Log(0.9999 * Pc) - Math.Log(pLow)) / 29)).ToArray();
        double[] temperatures = Enumerable.Range(0, 30).Select(i => 273.16 + i * (Tc - 5e-3 - 273.16) / 29).ToArray();
        double[] tsat = pressures.Select(p => f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(p))!.Kelvins).ToArray();
        double[] psat = temperatures.Select(t => f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal).ToArray();
        double tAbove = f.GetSatTemperature(EngineeringUnits.Pressure.FromBar(300))!.Kelvins;
        double pAbove = f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(700))!.Pascal;

        var w = new Water();
        for (int i = 0; i < pressures.Length; i++)
            Assert.AreEqual(tsat[i], w.GetSatTemperature(Pressure.FromPascal(pressures[i])).Kelvin, SaturationTol * tsat[i], $"Tsat at {pressures[i]} Pa");
        for (int i = 0; i < temperatures.Length; i++)
            Assert.AreEqual(psat[i], w.GetSatPressure(Temperature.FromKelvin(temperatures[i])).Pascal, SaturationPressureTol(temperatures[i]) * psat[i], $"psat at {temperatures[i]} K");

        // Both: above the critical point the critical values
        Assert.AreEqual(tAbove, w.GetSatTemperature(Pressure.FromBar(300)).Kelvin, 1e-14 * Tc); // (SharpFluids' to 15 digits)
        Assert.AreEqual(pAbove, w.GetSatPressure(Temperature.FromKelvin(700)).Pascal, 1e-14 * Pc);
    }

    // PlantSolver reads Tsat of the brine state (the boiling limit of a wall), and GetSatPressure for the static pressure
    // that keeps the coolant from boiling
    [TestMethod]
    public void Tsat_OfLiquidAndSteamStates_MatchesSharpFluids()
    {
        (double p, double t)[] states = { (101325, 293.15), (3e5, 280.15), (5e5, 353.15), (1e6, 473.15), (2e5, 600.0), (3e7, 500.0) };
        double[] expected = states.Select(s =>
        {
            var f = new Fluid(FluidList.Water);
            f.UpdatePT(EngineeringUnits.Pressure.FromPascal(s.p), EngineeringUnits.Temperature.FromKelvins(s.t));
            return f.Tsat!.Kelvins;
        }).ToArray();

        for (int i = 0; i < states.Length; i++)
        {
            var w = new Water();
            w.UpdatePT(Pressure.FromPascal(states[i].p), Temperature.FromKelvin(states[i].t));
            Assert.AreEqual(expected[i], w.Tsat.Kelvin, SaturationTol * expected[i], $"Tsat at {states[i]}");
        }
    }

    // At Pc both give the critical point for every quality. SharpFluids' Pc is the model's to 15 significant digits (with
    // all of them, rounded through EngineeringUnits, it lands above CoolProp 8's pmax_num, and its PQ flash fails).
    // CoolProp 8 labels that state two-phase, with the quality asked for; 6.4 said critical point, as Water still does.
    [TestMethod]
    public void UpdatePXExact_AtTheCriticalPressure_GivesSharpFluidsCriticalPoint()
    {
        double pc = new Fluid(FluidList.Water).CriticalPressure!.Pascal;
        Assert.AreEqual(Pc, pc, 1e-14 * Pc);
        Snapshot sf = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(pc), 0.3));
        // CoolProp: T = 647.096 K, D = 322 kg/m3, h = 2084256.26 J/kg, s = 4406.96 J/kg/K
        Assert.AreEqual((int)Phases.Twophase, sf.Phase);
        Assert.AreEqual(0.3, sf.Q);

        Snapshot ef = RunWater(w => w.UpdatePXExact(Pressure.FromPascal(pc), 0.3));
        Assert.AreEqual((int)Phases.CriticalPoint, ef.Phase);
        Assert.AreEqual(Tc, ef.T);
        Assert.AreEqual(sf.T, ef.T, 1e-14 * sf.T);
        Assert.AreEqual(sf.P, ef.P, 1e-6);
        Assert.AreEqual(sf.D, ef.D, StateTol * sf.D);
        Assert.AreEqual(sf.H, ef.H, StateTol * sf.H);
        Assert.AreEqual(sf.S, ef.S, StateTol * sf.S);
        Assert.AreEqual(0.3, ef.Q);
    }

    // ------------------------------------------------------------------
    // The SharpFluids behaviour the comparison works around for water. If one of these starts failing, SharpFluids
    // has changed: remove the matching workaround above.
    // ------------------------------------------------------------------

    // CoolProp 6.4's PT flash consulted the melting line from 0.9999 p_triple on, and the line's first segment starts at
    // 611.657 Pa - above the EOS's p_triple (611.6548 Pa) - so between those two pressures every PT update failed. CoolProp
    // 8 checks the line only above its own start: a gas at 300 K is a gas, as it is to Water.
    [TestMethod]
    public void UpdatePT_JustAboveTheTriplePointPressure_MatchesCoolProp()
    {
        foreach (double p in new[] { 611.6, 611.65, 611.656, 611.657 })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(300)));
            Snapshot ef = RunWater(w => w.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(300)));
            Assert.IsFalse(sf.Failed, $"{p} Pa");
            Assert.AreEqual((int)Phases.Gas, ef.Phase, $"{p} Pa");
            Assert.AreEqual(sf.D, ef.D, 1e-12 * sf.D, $"{p} Pa");
            Assert.AreEqual(p, ef.P, 1e-9 * p, $"{p} Pa");
        }
    }

    // Below the triple-point pressure CoolProp's PT flash rejects the triple-point temperature itself (T below Tmin by
    // its phase logic), though the state is plain vapor
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdatePT_FailsAtTheTriplePointTemperatureBelowTheTriplePointPressure()
    {
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(611), EngineeringUnits.Temperature.FromKelvins(273.16))).Failed);
        Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(611), EngineeringUnits.Temperature.FromKelvins(300))).Failed);

        var w = new Water();
        w.UpdatePT(Pressure.FromPascal(611), Temperature.FromKelvin(273.16));
        Assert.AreEqual(Phases.Gas, w.Phase);
        Assert.AreEqual(611.0, w.Pressure.Pascal, 1e-9 * 611);
    }

    // CoolProp 6.4's PQ flash reported p = (1-q) pL + q pV of its saturation solve, whose liquid pressure was up to ~1e-8
    // off the input at low pressure; CoolProp 8's reports the input, on both lines
    [TestMethod]
    public void UpdatePX_ReportsTheInputPressure_LikeCoolProp()
    {
        Snapshot liquid = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 0.0));
        Snapshot vapor = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 1.0));
        Snapshot ef = RunWater(w => w.UpdatePXExact(Pressure.FromPascal(611.7), 0.0));
        Assert.AreEqual(611.7, liquid.P, 1e-12);
        Assert.AreEqual(611.7, vapor.P, 1e-12);
        Assert.AreEqual(611.7, ef.P);
    }

    // PH/PS on the saturated-liquid line at low pressure: CoolProp 6.4 inverted h (or s) to a quality of about -1e-9 and
    // reported that as two-phase, with the lever-rule density of the negative quality - 1.8e-4 too dense, because vV/vL is
    // 2e5 at 611.7 Pa. CoolProp 8 lands on the line (q = 6e-22), as Water does (it snaps a target within 1e-9 of the dome
    // width onto the line, q = 0).
    [TestMethod]
    public void UpdatePH_OnTheLowPressureSaturatedLiquidLine_MatchesCoolProp()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 0.0));
        Snapshot ph = RunSharpFluids(f => f.UpdatePH(EngineeringUnits.Pressure.FromPascal(sat.P), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(sat.H)));
        Assert.AreEqual((int)Phases.Twophase, ph.Phase);
        Assert.AreEqual(0.0, ph.Q, 1e-15);
        Assert.AreEqual(sat.D, ph.D, 1e-12 * sat.D);

        var w = new Water();
        w.UpdatePHExact(Pressure.FromPascal(sat.P), Enthalpy.FromJoulePerKilogram(sat.H));
        Assert.AreEqual(0.0, w.Quality);
        Assert.AreEqual(sat.D, w.Density.KilogramPerCubicMeter, StateTol * sat.D);
    }

    // DS on a saturation line: at some pressures (6 of the 13 tried, both lines) CoolProp 6.4 landed on the right T, p and
    // density but reported h and s of a different state (h = 8.35 MJ/kg and s = 11807 J/kg/K instead of 2.64 MJ/kg and
    // 7664 J/kg/K); CoolProp 8 reports the saturated vapor, as Water does
    [TestMethod]
    public void UpdateDS_OnTheSaturatedVaporLine_MatchesCoolProp()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(40634.2418022999), 1.0));
        Snapshot ds = RunSharpFluids(f => f.UpdateDS(EngineeringUnits.Density.FromKilogramPerCubicMeter(sat.D), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.IsFalse(ds.Failed);
        Assert.AreEqual(sat.T, ds.T, 1e-9);
        Assert.AreEqual(sat.S, ds.S, 1e-12 * sat.S);
        Assert.AreEqual(sat.H, ds.H, 1e-12 * sat.H);

        var w = new Water();
        w.UpdateDS(Density.FromKilogramPerCubicMeter(sat.D), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S));
        Assert.AreEqual(sat.S, w.Entropy.JoulePerKilogramKelvin, StateTol * sat.S);
        Assert.AreEqual(sat.H, w.Enthalpy.JoulePerKilogram, StateTol * sat.H);
    }

    // DH (and DS) of liquid at the triple-point temperature: CoolProp 6.4 failed at some pressures (its search started at
    // Tmin, where the root is); CoolProp 8 finds the state, as Water does
    [TestMethod]
    public void UpdateDH_ForLiquidAtTheTriplePointTemperature_MatchesCoolProp()
    {
        Snapshot at5kPa = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(5000), EngineeringUnits.Temperature.FromKelvins(273.16)));
        Snapshot at10kPa = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e4), EngineeringUnits.Temperature.FromKelvins(273.16)));
        Snapshot dh = RunSharpFluids(f => f.UpdateDH(EngineeringUnits.Density.FromKilogramPerCubicMeter(at5kPa.D), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(at5kPa.H)));
        Snapshot ds = RunSharpFluids(f => f.UpdateDS(EngineeringUnits.Density.FromKilogramPerCubicMeter(at10kPa.D), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(at10kPa.S)));
        Snapshot efDh = RunWater(w => w.UpdateDH(Density.FromKilogramPerCubicMeter(at5kPa.D), Enthalpy.FromJoulePerKilogram(at5kPa.H)));
        Snapshot efDs = RunWater(w => w.UpdateDS(Density.FromKilogramPerCubicMeter(at10kPa.D), SpecificEntropy.FromJoulePerKilogramKelvin(at10kPa.S)));
        foreach (var (sf, ef) in new[] { (dh, efDh), (ds, efDs) })
        {
            Assert.IsFalse(sf.Failed);
            Assert.AreEqual(273.16, sf.T, 1e-9);
            Assert.AreEqual(sf.T, ef.T, 1e-9);
            // (a liquid's pressure at 5 - 10 kPa: compared against at least LiquidPressureFloor)
            Assert.AreEqual(sf.P, ef.P, StateTol * LiquidPressureFloor);
        }
    }

    // PH (and PS) of cold liquid at 1 GPa: CoolProp 6.4 failed below ~285 K. CoolProp 8's PT flash rejects liquid there -
    // ice VI melts at 301.1 K at 1 GPa - and above the melting line its PH and PS flashes find the state, as Water's do.
    [TestMethod]
    public void UpdatePH_ForColdLiquidAt1GPa_MatchesCoolProp()
    {
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.Temperature.FromKelvins(283.15))).Failed);
        Assert.IsTrue(RunWater(w => w.UpdatePT(Pressure.FromPascal(1e9), Temperature.FromKelvin(283.15))).Failed);

        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.Temperature.FromKelvins(305)));
        Snapshot ph = RunSharpFluids(f => f.UpdatePH(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(pt.H)));
        Snapshot ps = RunSharpFluids(f => f.UpdatePS(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Snapshot efPh = RunWater(w => w.UpdatePHExact(Pressure.FromPascal(1e9), Enthalpy.FromJoulePerKilogram(pt.H)));
        Snapshot efPs = RunWater(w => w.UpdatePSExact(Pressure.FromPascal(1e9), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        foreach (Snapshot s in new[] { ph, ps, efPh, efPs })
        {
            Assert.IsFalse(s.Failed);
            // (PH converges h to ~1e-9 of itself: 1.5e-7 K at cp = 3.8 kJ/kg/K)
            Assert.AreEqual(305, s.T, 1e-6);
            Assert.AreEqual(pt.D, s.D, 1e-9 * pt.D);
        }
    }

    // TS near the density maximum: below 4 C the entropy of liquid water RISES with pressure, so an isotherm reaches the
    // same entropy twice - in the compressed liquid and in the stretched (negative-pressure) liquid. At 277.13 K and an
    // entropy taken from 3 bar, CoolProp returns the stretched root, at -1.15 bar. Water returns the stable liquid.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdateTS_NearTheDensityMaximum_ReturnsANegativePressure()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(3e5), EngineeringUnits.Temperature.FromKelvins(277.13)));
        Snapshot ts = RunSharpFluids(f => f.UpdateTS(EngineeringUnits.Temperature.FromKelvins(277.13), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsFalse(ts.Failed);
        Assert.IsTrue(ts.P < 0, $"p={ts.P}");                  // -115239 Pa

        var w = new Water();
        w.UpdateTS(Temperature.FromKelvin(277.13), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S));
        Assert.AreEqual(3e5, w.Pressure.Pascal, IllConditionedPressureTol * 3e5);
        Assert.AreEqual(pt.D, w.Density.KilogramPerCubicMeter, StateTol * pt.D);
    }

    // HS of liquid near the density maximum: CoolProp 6.4 took ~2 s and returned a stretched-liquid state at -898 bar whose
    // enthalpy was not the input. CoolProp 8 takes a millisecond and finds the state - every liquid grid state
    // from 0 to 10 C - to 1.6e-9 in pressure here. So does Water: below ~4 C a TS flash at the right T finds the
    // two-phase state with the same entropy, and its search over T fails, so it solves (h, s) of the liquid directly (see
    // WaterDensityMaximumTests.UpdateHS_ColdLiquid_ReproducesTheReferenceState).
    [TestMethod]
    public void UpdateHS_ColdLiquid_MatchesCoolProp()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e5), EngineeringUnits.Temperature.FromKelvins(275.15)));
        Snapshot hs = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(pt.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsFalse(hs.Failed);
        Assert.AreEqual(275.15, hs.T, 1e-9);
        Assert.AreEqual(1e5, hs.P, 1e-8 * 1e5);
        Assert.AreEqual(pt.D, hs.D, 1e-12 * pt.D);

        Snapshot w = RunWater(w => w.UpdateHS(Enthalpy.FromJoulePerKilogram(pt.H), SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsFalse(w.Failed, w.Error);
        Assert.AreEqual(hs.T, w.T, 1e-9);
        Assert.AreEqual(hs.P, w.P, 1e-8 * hs.P);
        Assert.AreEqual(hs.D, w.D, 1e-10 * hs.D);
        Assert.AreEqual(Phases.Liquid, (Phases)w.Phase);
        Assert.AreEqual(-1, w.Q);
    }

    // Within 0.6 mK of Tc (above 647.0954167 K) CoolProp 6.4's QT flash read the densities off linear "critical splines"
    // from Water.json (the "saturated liquid" inside the spinodal, with a negative cp). CoolProp 8's superancillary solves
    // the dome there, and agrees with Water's exact flash to 1e-7 0.1 mK below Tc.
    [TestMethod]
    public void UpdateXT_WithinSixTenthsOfAMillikelvinOfTc_MatchesCoolProp()
    {
        foreach (double t in new[] { 647.0959, 647.095 })
        {
            Snapshot sf = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(t)));
            Snapshot ef = RunWater(w => w.UpdateXTExact(0, Temperature.FromKelvin(t)));
            Assert.IsTrue(sf.Cp > 0, $"cp={sf.Cp}");
            Assert.AreEqual(sf.D, ef.D, 1e-7 * sf.D, $"{t} K");
            Assert.AreEqual(sf.P, ef.P, 1e-12 * sf.P, $"{t} K");
        }
    }

    // The behaviour SharpFluidsParityTests pins for Ammonia holds for water too, and the comparison relies on it
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_SoundSpeedAndSurfaceTensionAreZeroOnTheSaturationLines()
    {
        var f = new Fluid(FluidList.Water);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(1), 0.0);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.AreEqual(0, f.SurfaceTension!.NewtonPerMeter);
        f.UpdatePX(EngineeringUnits.Pressure.FromBar(1), 0.5);
        Assert.AreEqual(0, f.SoundSpeed!.MeterPerSecond);
        Assert.IsTrue(f.SurfaceTension!.NewtonPerMeter > 0.05);
        Assert.AreEqual(0, f.Tau);
        Assert.AreEqual(0, f.AlphaR);
    }
}
