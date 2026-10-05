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

// Water against SharpFluids (CoolProp 6.4.2dev, IAPWS-95), update by update and region by region: the same inputs go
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
// Water's own oracle quirks, each pinned by a KnownSharpFluidsBehaviour_Water_* test below (so a fix in SharpFluids
// shows up as a failing test there):
//  - SharpFluids answers some inputs with a state that does not satisfy them, or with an unphysical one (negative
//    pressure, "two-phase" with a negative quality): PH/PS on the low-pressure saturated-liquid line, DS on the
//    saturated-vapor line, TS and HS near the density maximum. Such an answer is set aside, and Water must give a valid
//    state for the inputs instead.
//  - Where SharpFluids fails outright (PT just above the triple-point pressure, PH/PS of cold liquid at 1 GPa, DH/DS of
//    liquid at the triple-point temperature, ...), Water must reproduce the reference state the inputs came from.
//  - Near the density maximum (0-10 C) the entropy hardly depends on pressure, so CoolProp's TS flash, converged in s,
//    leaves the pressure up to ~4e-6 off: there the pressure is compared with IllConditionedPressureTol.
//  - CoolProp's HS flash takes 1-3 s per call for liquid below ~450 K and fails or misses the input for most of them, so
//    HS is compared against SharpFluids above HsLiquidTmin only (below it, see WaterDensityMaximumTests).
//  - DP of liquid colder than the temperature of maximum density has two roots and CoolProp takes the warm one: that
//    band has its own test (WaterDensityMaximumTests.UpdateDP_NearTheDensityMaximum_GivesTheSameRootAsCoolProp).
//  - Within 0.6 mK of Tc CoolProp's QT flash reads linear "critical splines" instead of solving the dome, so the two-phase
//    reference states stop 3.7 mK below Tc (22.063 MPa).
[TestClass]
public class WaterParityTests
{
    internal const double Tc = 647.096;
    internal const double Pc = 22064000.0;
    internal const double Ptriple = 611.6548008968684;
    private const double PmaxEos = 1e9;

    // The density-maximum band: liquid from the triple point to 10 C
    internal const double ColdLiquidTmax = 283.15;

    // CoolProp's HS flash needs 1-3 s per call for liquid below this (measured), and mostly fails there
    private const double HsLiquidTmin = 450.0;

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
                // The requested pressure, not the reported one: on the liquid side CoolProp reports the liquid's own
                // pressure, up to 4e-8 off the input (see the Known tests)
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
            Input.H, Input.S, s => !(s.LiquidLike && s.T < HsLiquidTmin)),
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

    // Near the density maximum the entropy barely depends on pressure ((ds/dp)_T = -v*alpha, alpha ~ 0 at 4 C), so a
    // TS flash converged in s fixes p only loosely: CoolProp's TS leaves it up to 4.1e-6 off there (279.15 K, 1 kPa;
    // 2.1e-6 on the saturated-liquid line at 281.9 K). Used for the pressure of TS states at or below 10 C only.
    private const double IllConditionedPressureTol = 1e-5;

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

    // The relative tolerance of check c, or null to skip it
    private static double? Tolerance(Check c, string flash, State state, Snapshot sf)
    {
        bool isState = c.Tol == StateTol;
        if (state.Region == Regions.NearCritical)
            return isState ? NearCriticalStateTol : NearCriticalPropertyTol;

        if (flash == "TS" && state.LiquidLike && state.T <= ColdLiquidTmax && c.Name is "Pressure")
            return IllConditionedPressureTol;

        if (c.Name is "Pressure" && sf.D > 322.0 && Math.Abs(sf.P) < LiquidPressureFloor)
            return c.Tol * LiquidPressureFloor / Math.Max(Math.Abs(sf.P), c.Floor);

        if (sf.Q is >= 0 and <= 1)
        {
            double qualityTerm = TwoPhaseQualityTol * sf.D * Math.Abs(1 / sf.GasD - 1 / sf.LiqD);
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
                if (Tolerance(c, flashName, state, sf) is not double tol)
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
        double[] pressures = Enumerable.Range(0, 30).Select(i => i == 0 ? Ptriple : Math.Exp(Math.Log(Ptriple) + i * (Math.Log(0.9999 * Pc) - Math.Log(Ptriple)) / 29)).ToArray();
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
        Assert.AreEqual(tAbove, w.GetSatTemperature(Pressure.FromBar(300)).Kelvin);
        Assert.AreEqual(pAbove, w.GetSatPressure(Temperature.FromKelvin(700)).Pascal);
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

    // At exactly Pc both give the critical point for every quality
    [TestMethod]
    public void UpdatePXExact_AtTheCriticalPressure_GivesSharpFluidsCriticalPoint()
    {
        Snapshot sf = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(Pc), 0.3));
        // CoolProp: T = 647.096 K, D = 322 kg/m3, h = 2084256.25590794 J/kg, s = 4406.96189236336 J/kg/K
        Assert.AreEqual((int)Phases.CriticalPoint, sf.Phase);

        Snapshot ef = RunWater(w => w.UpdatePXExact(Pressure.FromPascal(Pc), 0.3));
        Assert.AreEqual((int)Phases.CriticalPoint, ef.Phase);
        Assert.AreEqual(sf.T, ef.T, 1e-12);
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

    // CoolProp's PT flash consults the melting line between 0.9999 p_triple and Pc, and its first segment starts at
    // 611.657 Pa - above the EOS's p_triple (611.6548 Pa). So between those two pressures every PT update fails, at any
    // temperature. Water has no melting line: a gas at 300 K is a gas.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdatePT_FailsJustAboveTheTriplePointPressure()
    {
        foreach (double p in new[] { 611.6, 611.65, 611.656 })
            Assert.IsTrue(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(300))).Failed, $"{p} Pa");
        Assert.IsFalse(RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(611.657), EngineeringUnits.Temperature.FromKelvins(300))).Failed);

        var w = new Water();
        w.UpdatePT(Pressure.FromPascal(611.65), Temperature.FromKelvin(300));
        Assert.AreEqual(Phases.Gas, w.Phase);
        Assert.AreEqual(611.65, w.Pressure.Pascal, 1e-9 * 611.65);
        Assert.AreEqual(611.65 * 0.018015268 / (8.314371357587 * 300), w.Density.KilogramPerCubicMeter, 1e-3 * w.Density.KilogramPerCubicMeter, "nearly ideal gas");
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

    // CoolProp's PQ flash reports p = (1-q) pL + q pV of its saturation solve, whose liquid pressure is up to ~1e-8 off
    // the input at low pressure. Harmless at that size; the reference states keep the requested pressure.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdatePX_ReportsTheLiquidSidePressure()
    {
        Snapshot liquid = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 0.0));
        Snapshot vapor = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 1.0));
        Assert.AreNotEqual(611.7, liquid.P);                   // 611.700022844284
        Assert.AreEqual(611.7, liquid.P, 1e-7 * 611.7);
        Assert.AreEqual(611.7, vapor.P, 1e-12);
    }

    // PH/PS on the saturated-liquid line at low pressure: CoolProp inverts h (or s) to a quality of about -1e-9 and
    // reports that as two-phase, with the lever-rule density of the negative quality - here 1.8e-4 too dense, because
    // vV/vL is 2e5 at 611.7 Pa. Water snaps a target within 1e-9 of the dome width onto the line (q = 0).
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdatePH_OnTheLowPressureSaturatedLiquidLine_GivesANegativeQuality()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(611.7), 0.0));
        Snapshot ph = RunSharpFluids(f => f.UpdatePH(EngineeringUnits.Pressure.FromPascal(sat.P), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(sat.H)));
        Assert.AreEqual((int)Phases.Twophase, ph.Phase);
        Assert.IsTrue(ph.Q is < 0 and > -1e-8, $"q={ph.Q}");                     // -8.7e-10
        Assert.IsTrue(Math.Abs(ph.D / sat.D - 1) > 1e-5, $"D={ph.D} vs {sat.D}"); // 999.971 vs 999.793

        var w = new Water();
        w.UpdatePHExact(Pressure.FromPascal(sat.P), Enthalpy.FromJoulePerKilogram(sat.H));
        Assert.AreEqual(0.0, w.Quality);
        Assert.AreEqual(sat.D, w.Density.KilogramPerCubicMeter, StateTol * sat.D);
    }

    // DS on a saturation line: at some pressures (6 of the 13 tried, both lines) CoolProp lands on the right T, p and
    // density but reports h and s of a different state - here h = 8.35 MJ/kg and s = 11807 J/kg/K instead of
    // 2.64 MJ/kg and 7664 J/kg/K - with a single-phase quality sentinel
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdateDS_OnTheSaturatedVaporLine_ReportsAnotherEntropy()
    {
        Snapshot sat = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(40634.2418022999), 1.0));
        Snapshot ds = RunSharpFluids(f => f.UpdateDS(EngineeringUnits.Density.FromKilogramPerCubicMeter(sat.D), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(sat.S)));
        Assert.IsFalse(ds.Failed);
        Assert.AreEqual(sat.T, ds.T, 1e-6);
        Assert.IsTrue(Math.Abs(ds.S / sat.S - 1) > 0.1, $"s={ds.S} vs {sat.S}");

        var w = new Water();
        w.UpdateDS(Density.FromKilogramPerCubicMeter(sat.D), SpecificEntropy.FromJoulePerKilogramKelvin(sat.S));
        Assert.AreEqual(sat.S, w.Entropy.JoulePerKilogramKelvin, StateTol * sat.S);
        Assert.AreEqual(sat.H, w.Enthalpy.JoulePerKilogram, StateTol * sat.H);
    }

    // DH (and DS) of liquid at the triple-point temperature: CoolProp fails at some pressures (its search starts at Tmin,
    // where the root is). The RangeEdge parity cases hold Water to these states.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdateDH_FailsForLiquidAtTheTriplePointTemperature()
    {
        // which pressures fail differs between the two flashes: 5 kPa for DH, 10 kPa for DS
        Snapshot at5kPa = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(5000), EngineeringUnits.Temperature.FromKelvins(273.16)));
        Snapshot at10kPa = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e4), EngineeringUnits.Temperature.FromKelvins(273.16)));
        Assert.IsTrue(RunSharpFluids(f => f.UpdateDH(EngineeringUnits.Density.FromKilogramPerCubicMeter(at5kPa.D), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(at5kPa.H))).Failed);
        Assert.IsTrue(RunSharpFluids(f => f.UpdateDS(EngineeringUnits.Density.FromKilogramPerCubicMeter(at10kPa.D), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(at10kPa.S))).Failed);
    }

    // PH (and PS) of liquid at 1 GPa below ~285 K: CoolProp fails. The RangeEdge parity cases hold Water to these states.
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdatePH_FailsForColdLiquidAt1GPa()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.Temperature.FromKelvins(283.15)));
        Assert.IsFalse(pt.Failed);
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePH(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(pt.H))).Failed);
        Assert.IsTrue(RunSharpFluids(f => f.UpdatePS(EngineeringUnits.Pressure.FromPascal(1e9), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S))).Failed);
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

    // HS of liquid near the density maximum: CoolProp takes ~2 s and returns a stretched-liquid state at -898 bar whose
    // enthalpy is not the input (the one call here is the slowest test step of this class)
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdateHS_ColdLiquid_MissesTheInput()
    {
        Snapshot pt = RunSharpFluids(f => f.UpdatePT(EngineeringUnits.Pressure.FromPascal(1e5), EngineeringUnits.Temperature.FromKelvins(275.15)));
        Snapshot hs = RunSharpFluids(f => f.UpdateHS(EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(pt.H), EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(pt.S)));
        Assert.IsFalse(hs.Failed);
        Assert.IsTrue(hs.P < 0, $"p={hs.P}");                  // -89834870 Pa
        Assert.IsTrue(Math.Abs(hs.H - pt.H) > 1e3, $"h={hs.H} vs {pt.H}");
    }

    // Within 0.6 mK of Tc (above 647.0954167 K) CoolProp's QT flash does not solve the dome: it reads the densities off
    // linear "critical splines" from Water.json. The "saturated liquid" there sits inside the spinodal (negative cp).
    [TestMethod]
    public void KnownSharpFluidsBehaviour_Water_UpdateXT_WithinSixTenthsOfAMillikelvinOfTc_UsesCriticalSplines()
    {
        Snapshot spline = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(647.0959)));
        Snapshot solved = RunSharpFluids(f => f.UpdateXT(0, EngineeringUnits.Temperature.FromKelvins(647.095)));
        Assert.IsTrue(spline.Cp < 0, $"cp={spline.Cp}");       // -2.9e10
        Assert.IsTrue(solved.Cp > 0, $"cp={solved.Cp}");       // 7.3e8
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
