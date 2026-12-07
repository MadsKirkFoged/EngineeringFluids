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

// A fluid against SharpFluids (3.0.518, CoolProp 8.0.0), update by update and region by region - WaterParityTests made
// generic, so that a new fluid's parity tests are a FluidParityDefinition (what the fluid is, its range and the states to
// compare at) and the fluid's own Known* pins:
//
//   [TestClass]
//   public sealed class NButaneParityTests : FluidParityTests<NButaneParityTests>, IFluidParity
//   {
//       public static FluidParityDefinition Definition { get; } = new() { Name = "n-Butane", SharpFluids = FluidList.nButane, ... };
//   }
//
// The same inputs go into SharpFluids' Fluid and into the EngineeringFluids fluid (through IEngineeringFluid), and every
// property both expose must agree. SharpFluids' UpdatePX/XT/PH/PS are the Exact variants (CoolProp solves the dome);
// the fast variants (ancillary tables) are compared against them too, as "PX(fast)", "XT(fast)", "PH(fast)" and
// "PS(fast)", wherever they are defined to agree (not within 1 mK of Tc, which they reject, and not within UpdatePH's
// 50 J/kg - UpdatePS's 1e-3 J/kg/K - of the dome, which they put on it). Everything else maps to the method of the same
// name. Each case runs all its SharpFluids flashes first and only then the fluid's, so a broken oracle call shows up as
// such.
//
// The cases are (update, region). Regions: the phase regions; NearCritical (two-phase within NearCriticalBand of Tc,
// where the dome is so flat that two converged saturation solves differ by ~1e-6); RangeEdge (the triple point, Tmax
// and pmax, where every flash's search interval ends); and the definition's own named regions (CO2: its gas cooler and
// evaporator/condenser states).
//
// What SharpFluids does that the comparison works around, for every fluid (see SharpFluidsParityTests and
// WaterParityTests for the pins):
//  - Tau, Delta, AlphaR, ..., fugacity, gibbsmolar and umolar are hard-coded to 0: not compared.
//  - SoundSpeed is 0 whenever its quality is in [0, 1]: compared in single phase only.
//  - SurfaceTension is 0 exactly on the saturation lines and stale in single phase: compared for 0 < q < 1 only.
//  - Quality in single phase is an update-dependent sentinel: any value outside [0, 1] is "single phase".
//  - Where SharpFluids answers with a state that does not satisfy the inputs (or cannot exist), the fluid must give a
//    valid state instead; where it fails, the fluid must reproduce the reference state the inputs came from.
public interface IFluidParity
{
    static abstract FluidParityDefinition Definition { get; }
}

/// <summary>One fluid's parity setup: the two systems, its range, the states to compare at, and its known exceptions</summary>
public sealed class FluidParityDefinition
{
    /// <summary>For messages, e.g. "CarbonDioxide"</summary>
    public required string Name { get; init; }

    public required FluidList SharpFluids { get; init; }

    public required Func<IEngineeringFluid> Create { get; init; }

    /// <summary>The names EngineeringFluid.TryCreate must know the fluid by</summary>
    public required string[] Names { get; init; }

    // CoolProp's constants for the fluid (its triple point is its Tmin and p_triple; RhoCrit in kg/m3)
    public required double Ttriple { get; init; }
    public required double Ptriple { get; init; }
    public required double Tc { get; init; }
    public required double Pc { get; init; }
    public required double RhoCrit { get; init; }
    public required double Tmax { get; init; }
    public required double Pmax { get; init; }
    public required double MolarMass { get; init; }

    /// <summary>Single phase: every temperature at every pressure (states CoolProp's PT flash rejects are left out)</summary>
    public required double[] GridTemperatures { get; init; }
    public required double[] GridPressures { get; init; }

    /// <summary>Two-phase: SaturationQualities at each of these pressures (PX) ...</summary>
    public required double[] SaturationPressures { get; init; }

    /// <summary>... and at each of these temperatures (XT)</summary>
    public required double[] SaturationTemperatures { get; init; }

    public double[] SaturationQualities { get; init; } = [0.0, 0.5, 1.0];

    /// <summary>States of the fluid's own named regions</summary>
    public IReadOnlyList<ExtraState> ExtraStates { get; init; } = [];

    /// <summary>Two-phase states this close below Tc are NearCritical (K)</summary>
    public double NearCriticalBand { get; init; } = 0.25;

    /// <summary>States this close above the triple point are RangeEdge (K)</summary>
    public double RangeEdgeTripleBand { get; init; } = 0.01;

    /// <summary>The relative agreement of GetSatPressure (both solve the dome against the same EOS)</summary>
    public double SaturationPressureTol { get; init; } = 1e-8;

    /// <summary>
    /// The resolution (Pa) of CoolProp's saturation pressure where it is coarser than the tolerances: its two-phase
    /// pressure is its liquid's, which near n-butane's triple point (0.67 Pa) it resolves to ~2e-6 Pa only. GetSatPressure,
    /// GetSatTemperature (through dpsat/dT) and the pressure of two-phase states are compared to at least this.
    /// </summary>
    public double SaturationPressureNoise { get; init; }

    /// <summary>
    /// Where CoolProp's own saturation state is a reference: GetSatTemperature/GetSatPressure are compared over this range
    /// (defaults: the triple point to 5 mK below Tc, the triple-point pressure to 0.9999 Pc), and Tsat from SaturationCheckPmin
    /// on. Narrower for a fluid whose CoolProp saturation is off the EOS's dome at an end: its QT pressure carrying the
    /// liquid's rounding near the triple point (propane, isobutane), critical-region splines below Tc (R134a, isobutane).
    /// The fluid's Known* tests pin what CoolProp does outside.
    /// </summary>
    public double? SaturationCheckTmin { get; init; }
    public double? SaturationCheckTmax { get; init; }
    public double? SaturationCheckPmin { get; init; }
    public double? SaturationCheckPmax { get; init; }

    /// <summary>A flash that does not apply to a state (e.g. a CoolProp gap the fluid's Known* tests pin)</summary>
    public Func<string, FluidParityState, bool>? Excluded { get; init; }

    /// <summary>A fluid-specific tolerance: (flash, state, check) to a tolerance, or null for the default</summary>
    public Func<string, FluidParityState, string, double?>? Tolerance { get; init; }

    /// <summary>
    /// False for a fluid CoolProp has no viscosity or conductivity for (ethylene: no TRANSPORT block in its fluid file),
    /// where SharpFluids reports 0 and the fluid NaN: viscosity, conductivity and Prandtl number are not compared.
    /// </summary>
    public bool HasTransport { get; init; } = true;
}

/// <summary>A named state of a fluid's own: single phase from (P, T), or two-phase from (Q, T)</summary>
public sealed record ExtraState(string Region, double P, double T, double Q)
{
    public static ExtraState PT(string region, double p, double t) => new(region, p, t, -1);
    public static ExtraState QT(string region, double q, double t) => new(region, double.NaN, t, q);
}

/// <summary>A reference state from SharpFluids (CoolProp), from which each update's inputs are taken</summary>
public sealed record FluidParityState(double T, double P, double D, double H, double S, double Q, string Region, bool LiquidLike)
{
    // The distance of h and s from the nearest saturated h and s at P (infinite at or above Pc, and in two-phase)
    public double DomeDistanceH { get; init; } = double.PositiveInfinity;
    public double DomeDistanceS { get; init; } = double.PositiveInfinity;

    public bool OnSaturationLine => Q == 0 || Q == 1;
    public bool TwoPhase => Q >= 0 && Q <= 1;
    public override string ToString() => string.Create(CultureInfo.InvariantCulture, $"{Region} T={T:G9} K, P={P:G9} Pa, D={D:G9} kg/m3, q={Q}");
}

public abstract class FluidParityTests<TSelf> where TSelf : IFluidParity
{
    private static FluidParityDefinition Setup => TSelf.Definition;

    public static class Regions
    {
        public const string Liquid = "Liquid";                     // subcooled liquid below Pc
        public const string CompressedLiquid = "CompressedLiquid"; // T < Tc, p >= Pc
        public const string Gas = "Gas";                           // vapor below Pc (superheated, or above Tc)
        public const string Supercritical = "Supercritical";       // T > Tc, p >= Pc
        public const string SaturatedLiquid = "SaturatedLiquid";   // q = 0
        public const string TwoPhase = "TwoPhase";                 // 0 < q < 1
        public const string SaturatedVapor = "SaturatedVapor";     // q = 1
        public const string NearCritical = "NearCritical";         // two-phase within NearCriticalBand of Tc
        public const string RangeEdge = "RangeEdge";               // at the EOS's limits: the triple point, Tmax, pmax
    }

    // One state as a system reports it (SI, NaN for "not available")
    public sealed record Snapshot(bool Failed, string Error, double T, double P, double D, double H, double S, double U,
        double Cp, double Cv, double W, double Mu, double K, double Pr, double Sigma, double Z, double Q, int Phase,
        double Tsat, double GasD, double LiqD)
    {
        public static Snapshot Failure(string error) => new(true, error, double.NaN, double.NaN, double.NaN, double.NaN,
            double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
            double.NaN, double.NaN, -1, double.NaN, double.NaN, double.NaN);

        public override string ToString() => Failed ? "failed: " + Error
            : string.Create(CultureInfo.InvariantCulture, $"T={T:G9} K, P={P:G9} Pa, D={D:G9} kg/m3, h={H:G9} J/kg, s={S:G9} J/kg/K, q={Q:G3}, {(Phases)Phase}");
    }

    private static double V(double? x) => x ?? double.NaN;

    public static Snapshot FromSharpFluids(Fluid f) => new(
        f.FailState, "", V(f.Temperature?.Kelvins), V(f.Pressure?.Pascal), V(f.Density?.KilogramPerCubicMeter),
        V(f.Enthalpy?.JoulePerKilogram), V(f.Entropy?.JoulePerKilogramKelvin), V(f.InternalEnergy?.JoulePerKilogram),
        V(f.Cp?.JoulePerKilogramKelvin), V(f.Cv?.JoulePerKilogramKelvin), V(f.SoundSpeed?.MeterPerSecond),
        V(f.DynamicViscosity?.NewtonSecondPerMeterSquared), V(f.Conductivity?.WattPerMeterKelvin), f.Prandtl,
        V(f.SurfaceTension?.NewtonPerMeter), f.Compressibility, f.Quality, (int)(f.Phase ?? SharpFluids.Phases.Unknown),
        V(f.Tsat?.Kelvins), V(f.GasDensity?.KilogramPerCubicMeter), V(f.LiquidDensity?.KilogramPerCubicMeter));

    public static Snapshot FromEngineeringFluids(IEngineeringFluid e) => new(
        false, "", e.Temperature.Kelvin, e.Pressure.Pascal, e.Density.KilogramPerCubicMeter, e.Enthalpy.JoulePerKilogram,
        e.Entropy.JoulePerKilogramKelvin, e.InternalEnergy.JoulePerKilogram, e.Cp.JoulePerKilogramKelvin, e.Cv.JoulePerKilogramKelvin,
        e.SoundSpeed.MeterPerSecond, e.DynamicViscosity.PascalSecond, e.Conductivity.WattPerMeterKelvin, e.Prandtl,
        e.SurfaceTension.NewtonPerMeter, e.Compressibility, e.Quality, (int)e.Phase, e.Tsat.Kelvin,
        e.GasDensity.KilogramPerCubicMeter, e.LiquidDensity.KilogramPerCubicMeter);

    public static Snapshot RunSharpFluids(Action<Fluid> update)
    {
        var f = new Fluid(Setup.SharpFluids);
        update(f);
        return FromSharpFluids(f);
    }

    // The exceptions EngineeringFluids throws for inputs it has no state for. Anything else - NotImplementedException
    // included - is a bug and fails the test.
    public static Snapshot RunEngineeringFluids(Action<IEngineeringFluid> update)
    {
        IEngineeringFluid e = Setup.Create();
        try
        {
            update(e);
            return FromEngineeringFluids(e);
        }
        catch (Exception ex) when (ex is InvalidOperationException or ArgumentOutOfRangeException)
        {
            return Snapshot.Failure(ex.Message);
        }
    }

    // ------------------------------------------------------------------
    // Reference states
    // ------------------------------------------------------------------
    // A single-phase grid state this close to the saturation pressure is left to the saturation-line states: the exact
    // flashes put a density within 1e-9 of a saturated one ON the line
    private const double NearSaturationBand = 1e-4;

    // How far the fast PH/PS flashes reach around the dome (Update.UpdatePY's buffer), with a margin
    private const double FastBufferH = 2 * 50.0, FastBufferS = 2 * 1e-3;

    // The fast flashes reject the last millikelvin below Tc (Update.CriticalMargin), with a margin
    private const double FastCriticalMargin = 2e-3;

    private static readonly Lazy<List<FluidParityState>> LazyStates = new(BuildStates);

    public static List<FluidParityState> States => LazyStates.Value;

    private static List<FluidParityState> BuildStates()
    {
        FluidParityDefinition d = Setup;
        var states = new List<FluidParityState>();
        var saturation = new Fluid(d.SharpFluids);

        FluidParityState? SinglePhase(double p, double t, string? region)
        {
            if (t < d.Tc && Math.Abs(p / saturation.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal - 1) < NearSaturationBand)
                return null;
            var f = new Fluid(d.SharpFluids);
            f.UpdatePT(EngineeringUnits.Pressure.FromPascal(p), EngineeringUnits.Temperature.FromKelvins(t));
            if (f.FailState || f.Temperature is null)
                return null;
            double rho = f.Density!.KilogramPerCubicMeter, h = f.Enthalpy!.JoulePerKilogram, s = f.Entropy!.JoulePerKilogramKelvin;
            bool liquid = t < d.Tc && (p >= d.Pc || rho > d.RhoCrit);
            region ??= IsRangeEdge(t, p) ? Regions.RangeEdge
                : !liquid ? (p >= d.Pc ? Regions.Supercritical : Regions.Gas)
                : p >= d.Pc ? Regions.CompressedLiquid : Regions.Liquid;
            var state = new FluidParityState(t, p, rho, h, s, -1, region, liquid);

            // Where the dome is at this pressure, for the fast PH and PS flashes
            if (p >= d.Ptriple && p < d.Pc)
            {
                var l = new Fluid(d.SharpFluids);
                var v = new Fluid(d.SharpFluids);
                l.UpdatePX(EngineeringUnits.Pressure.FromPascal(p), 0.0);
                v.UpdatePX(EngineeringUnits.Pressure.FromPascal(p), 1.0);
                if (!l.FailState && !v.FailState && l.Enthalpy is not null && v.Enthalpy is not null)
                {
                    state = state with
                    {
                        DomeDistanceH = Math.Min(Math.Abs(h - l.Enthalpy.JoulePerKilogram), Math.Abs(h - v.Enthalpy.JoulePerKilogram)),
                        DomeDistanceS = Math.Min(Math.Abs(s - l.Entropy!.JoulePerKilogramKelvin), Math.Abs(s - v.Entropy!.JoulePerKilogramKelvin)),
                    };
                }
            }
            return state;
        }

        FluidParityState? Saturated(Action<Fluid> update, double q, double? pRequested, string? region)
        {
            var f = new Fluid(d.SharpFluids);
            update(f);
            if (f.FailState || f.Temperature is null)
                return null;
            double t = f.Temperature.Kelvins;
            // The requested pressure, not the reported one (on the liquid side CoolProp reports the liquid's own pressure);
            // SharpFluids rounds through decimal, which can put the triple-point pressure a hair below the EOS's own
            double p = pRequested ?? Math.Max(f.Pressure!.Pascal, d.Ptriple);
            region ??= TwoPhaseRegion(t, p, q);
            return new FluidParityState(t, p, f.Density!.KilogramPerCubicMeter, f.Enthalpy!.JoulePerKilogram,
                f.Entropy!.JoulePerKilogramKelvin, q, region, q == 0);
        }

        foreach (double p in d.GridPressures)
            foreach (double t in d.GridTemperatures)
                if (SinglePhase(p, t, null) is { } s)
                    states.Add(s);

        foreach (double p in d.SaturationPressures)
            foreach (double q in d.SaturationQualities)
                if (Saturated(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(p), q), q, p, null) is { } s)
                    states.Add(s);

        foreach (double t in d.SaturationTemperatures)
            foreach (double q in d.SaturationQualities)
                if (Saturated(f => f.UpdateXT(q, EngineeringUnits.Temperature.FromKelvins(t)), q, null, null) is { } s)
                    states.Add(s);

        foreach (ExtraState x in d.ExtraStates)
        {
            FluidParityState? s = x.Q < 0
                ? SinglePhase(x.P, x.T, x.Region)
                : Saturated(f => f.UpdateXT(x.Q, EngineeringUnits.Temperature.FromKelvins(x.T)), x.Q, null, x.Region);
            if (s is not null)
                states.Add(s);
        }

        return states;
    }

    private static bool IsRangeEdge(double t, double p) => t < Setup.Ttriple + Setup.RangeEdgeTripleBand || t >= Setup.Tmax || p >= Setup.Pmax;

    private static string TwoPhaseRegion(double t, double p, double q)
        => IsRangeEdge(t, p) ? Regions.RangeEdge
            : Setup.Tc - t < Setup.NearCriticalBand ? Regions.NearCritical
            : q == 0 ? Regions.SaturatedLiquid : q == 1 ? Regions.SaturatedVapor : Regions.TwoPhase;

    // ------------------------------------------------------------------
    // The updates, each as (SharpFluids call, EngineeringFluids call, which inputs it takes, which states it applies to)
    // ------------------------------------------------------------------
    public enum Input { T, P, D, H, S, Q }

    public sealed record Flash(string Name, Action<Fluid, FluidParityState> SharpFluids, Action<IEngineeringFluid, FluidParityState> EngineeringFluids,
        Input A, Input B, Func<FluidParityState, bool> Applies);

    private static EngineeringUnits.Pressure P(FluidParityState s) => EngineeringUnits.Pressure.FromPascal(s.P);
    private static EngineeringUnits.Temperature T(FluidParityState s) => EngineeringUnits.Temperature.FromKelvins(s.T)!;
    private static EngineeringUnits.Density D(FluidParityState s) => EngineeringUnits.Density.FromKilogramPerCubicMeter(s.D);
    private static EngineeringUnits.SpecificEnergy H(FluidParityState s) => EngineeringUnits.SpecificEnergy.FromJoulePerKilogram(s.H);
    private static EngineeringUnits.SpecificEntropy S(FluidParityState s) => EngineeringUnits.SpecificEntropy.FromJoulePerKilogramKelvin(s.S);

    private static bool FastTwoPhase(FluidParityState s) => s.TwoPhase && Setup.Tc - s.T > FastCriticalMargin;

    public static readonly Dictionary<string, Flash> Flashes = new[]
    {
        new Flash("PT", (f, s) => f.UpdatePT(P(s), T(s)), (e, s) => e.UpdatePT(Pressure.FromPascal(s.P), Temperature.FromKelvin(s.T)),
            Input.P, Input.T, s => !s.TwoPhase),
        new Flash("PX", (f, s) => f.UpdatePX(P(s), s.Q), (e, s) => e.UpdatePXExact(Pressure.FromPascal(s.P), s.Q),
            Input.P, Input.Q, s => s.TwoPhase),
        new Flash("PX(fast)", (f, s) => f.UpdatePX(P(s), s.Q), (e, s) => e.UpdatePX(Pressure.FromPascal(s.P), s.Q),
            Input.P, Input.Q, FastTwoPhase),
        new Flash("XT", (f, s) => f.UpdateXT(s.Q, T(s)), (e, s) => e.UpdateXTExact(s.Q, Temperature.FromKelvin(s.T)),
            Input.T, Input.Q, s => s.TwoPhase),
        new Flash("XT(fast)", (f, s) => f.UpdateXT(s.Q, T(s)), (e, s) => e.UpdateXT(s.Q, Temperature.FromKelvin(s.T)),
            Input.T, Input.Q, FastTwoPhase),
        new Flash("PH", (f, s) => f.UpdatePH(P(s), H(s)), (e, s) => e.UpdatePHExact(Pressure.FromPascal(s.P), Enthalpy.FromJoulePerKilogram(s.H)),
            Input.P, Input.H, _ => true),
        new Flash("PH(fast)", (f, s) => f.UpdatePH(P(s), H(s)), (e, s) => e.UpdatePH(Pressure.FromPascal(s.P), Enthalpy.FromJoulePerKilogram(s.H)),
            Input.P, Input.H, s => s.TwoPhase ? FastTwoPhase(s) : s.DomeDistanceH > FastBufferH),
        new Flash("PS", (f, s) => f.UpdatePS(P(s), S(s)), (e, s) => e.UpdatePSExact(Pressure.FromPascal(s.P), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.P, Input.S, _ => true),
        new Flash("PS(fast)", (f, s) => f.UpdatePS(P(s), S(s)), (e, s) => e.UpdatePS(Pressure.FromPascal(s.P), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.P, Input.S, s => s.TwoPhase ? FastTwoPhase(s) : s.DomeDistanceS > FastBufferS),
        new Flash("DT", (f, s) => f.UpdateDT(D(s), T(s)), (e, s) => e.UpdateDT(Density.FromKilogramPerCubicMeter(s.D), Temperature.FromKelvin(s.T)),
            Input.D, Input.T, _ => true),
        new Flash("DP", (f, s) => f.UpdateDP(D(s), P(s)), (e, s) => e.UpdateDP(Density.FromKilogramPerCubicMeter(s.D), Pressure.FromPascal(s.P)),
            Input.D, Input.P, _ => true),
        new Flash("DH", (f, s) => f.UpdateDH(D(s), H(s)), (e, s) => e.UpdateDH(Density.FromKilogramPerCubicMeter(s.D), Enthalpy.FromJoulePerKilogram(s.H)),
            Input.D, Input.H, _ => true),
        new Flash("DS", (f, s) => f.UpdateDS(D(s), S(s)), (e, s) => e.UpdateDS(Density.FromKilogramPerCubicMeter(s.D), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.D, Input.S, _ => true),
        new Flash("TS", (f, s) => f.UpdateTS(T(s), S(s)), (e, s) => e.UpdateTS(Temperature.FromKelvin(s.T), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.T, Input.S, _ => true),
        new Flash("HS", (f, s) => f.UpdateHS(H(s), S(s)), (e, s) => e.UpdateHS(Enthalpy.FromJoulePerKilogram(s.H), SpecificEntropy.FromJoulePerKilogramKelvin(s.S)),
            Input.H, Input.S, _ => true),
    }.ToDictionary(f => f.Name);

    private static bool Applies(Flash flash, FluidParityState s) => flash.Applies(s) && !(Setup.Excluded?.Invoke(flash.Name, s) ?? false);

    // Every (update, region) pair with at least one state
    public static IEnumerable<object[]> Cases()
    {
        var regions = new List<string> { Regions.Liquid, Regions.CompressedLiquid, Regions.Gas, Regions.Supercritical,
            Regions.SaturatedLiquid, Regions.TwoPhase, Regions.SaturatedVapor, Regions.NearCritical, Regions.RangeEdge };
        regions.AddRange(Setup.ExtraStates.Select(x => x.Region).Distinct());
        foreach (Flash flash in Flashes.Values)
            foreach (string region in regions)
                if (States.Any(s => s.Region == region && Applies(flash, s)))
                    yield return new object[] { flash.Name, region };
    }

    // ------------------------------------------------------------------
    // Tolerances (relative, against max(|SharpFluids value|, floor))
    // ------------------------------------------------------------------
    private sealed record Check(string Name, Func<Snapshot, double> Get, double Tol, double Floor, Func<Snapshot, bool>? When = null);

    // Two implementations of the same EOS agree to ~1e-9 in the state variables; inverse flashes amplify that
    public const double StateTol = 5e-7;

    // Properties evaluated at the state (derivatives of the EOS, transport)
    public const double PropertyTol = 1e-6;

    private const double QualityTol = 1e-7;

    // The saturation dome is flat near the critical point, so the saturated densities both systems converge to (each to
    // its own pressure tolerance) differ by up to ~1e-6 there, and cp, cv and the conductivity of the saturated states -
    // which diverge at Tc - by up to ~1e-4
    private const double NearCriticalStateTol = 1e-5;
    private const double NearCriticalPropertyTol = 1e-3;
    private const double NearCriticalQualityTol = 1e-4;

    // A liquid's pressure is the stiffest thing in the EOS: (dp/drho) rho is GPa, so the last bits of a converged density
    // are ~1e-3 Pa of pressure; liquid pressures are compared against at least this much
    private const double LiquidPressureFloor = 1e4; // Pa

    // How closely CoolProp 8's HS flash converges h (relative), with a margin: it meets s to ~1e-12 but leaves h up to 7.1e-9
    // off (n-butane's saturated liquid at 225 K, 6.6e-4 J/kg; isobutane's at 238 and 263 K: 1.7e-9, 3.8e-9). In a liquid at
    // constant s that is p off by rho dh: 4e-5 at n-butane's 10.6 kPa, 3.2e-3 at propane's 77 Pa.
    private const double HsEnthalpyResolution = 2e-8;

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
        // SharpFluids: 0 on the saturation lines, stale in single phase. A function of T only, but one that falls to 0 as
        // (1 - T/Tc)^n, so near Tc a 1e-13 difference in T is 1e-7 in sigma.
        new("SurfaceTension", s => s.Sigma, PropertyTol, 1e-9, s => s.Q is > 0 and < 1),
        // SharpFluids: the state's own temperature below the triple-point pressure (and compared only where CoolProp's
        // saturation is a reference, see FluidParityDefinition.SaturationCheckPmin)
        new("Tsat", s => s.Tsat, StateTol, 1, s => s.P >= (Setup.SaturationCheckPmin ?? Setup.Ptriple)),
    };

    // A two-phase density is v = vL + q (vV - vL): a quality that differs by 1e-9 moves the density of a state near q = 0
    // by up to 1e-9 vV/vL, so in two-phase the density is compared allowing this much quality difference on top
    private const double TwoPhaseQualityTol = 2e-9;

    // In two-phase both evaluate these at the bulk state (Tsat, mixture density), as CoolProp does
    private static readonly HashSet<string> BulkProperties = new() { "Cp", "Cv", "DynamicViscosity", "Conductivity", "Prandtl", "Compressibility" };

    // The relative tolerance of check c, or null to skip it
    private static double? Tolerance(Check c, string flash, FluidParityState state, Snapshot sf)
    {
        double? tol = BaseTolerance(c, flash, state, sf);
        // CoolProp's two-phase pressure is its liquid's, resolved to SaturationPressureNoise only
        if (tol is double t && c.Name is "Pressure" && state.TwoPhase && Setup.SaturationPressureNoise > 0)
            return Math.Max(t, Setup.SaturationPressureNoise / Math.Max(Math.Abs(sf.P), c.Floor));
        return tol;
    }

    private static double? BaseTolerance(Check c, string flash, FluidParityState state, Snapshot sf)
    {
        if (Setup.Tolerance?.Invoke(flash, state, c.Name) is double own)
            return own;

        bool isState = c.Tol == StateTol;
        if (state.Region == Regions.NearCritical)
            return isState ? NearCriticalStateTol : NearCriticalPropertyTol;

        // Tsat is a function of the pressure: where that is not an input of the flash, a liquid's below LiquidPressureFloor is not
        // determined well enough for Tsat to be comparable (an HS flash of isobutane's liquid at 30 Pa: p 3e-5 apart)
        if (c.Name is "Tsat" && sf.D > Setup.RhoCrit && Math.Abs(sf.P) < LiquidPressureFloor && Flashes[flash] is { } f && f.A != Input.P && f.B != Input.P)
            return null;

        // HS of a liquid fixes its pressure only through h - at constant s, dh = v dp - and CoolProp's HS flash converges h
        // to HsEnthalpyResolution only: its pressure is up to HsEnthalpyResolution |h| rho off, and Tsat(p) with it
        if (flash == "HS" && state.LiquidLike && c.Name is "Pressure" or "Tsat")
        {
            double dp = HsEnthalpyResolution * Math.Abs(state.H) * state.D;
            if (c.Name is "Pressure")
                return Math.Max(c.Tol * LiquidPressureFloor / Math.Max(Math.Abs(sf.P), LiquidPressureFloor), c.Tol + dp / Math.Max(Math.Abs(sf.P), c.Floor));
            IEngineeringFluid e = Setup.Create();
            double t0 = e.GetSatTemperature(Pressure.FromPascal(Math.Max(sf.P - dp, Setup.Ptriple))).Kelvin;
            double t1 = e.GetSatTemperature(Pressure.FromPascal(sf.P + dp)).Kelvin;
            return c.Tol + Math.Abs(t1 - t0) / sf.Tsat;
        }

        if (c.Name is "Pressure" && sf.D > Setup.RhoCrit && Math.Abs(sf.P) < LiquidPressureFloor)
            return c.Tol * LiquidPressureFloor / Math.Max(Math.Abs(sf.P), c.Floor);

        if (SharpFluidsQuality(sf) >= 0)
        {
            double qualityTerm = TwoPhaseQualityTol * sf.D * Math.Abs(1 / sf.GasD - 1 / sf.LiqD);
            if (c.Name is "Density")
                return c.Tol + qualityTerm;
            // Where the mixture density itself is that loosely determined, the bulk properties are not comparable
            if (BulkProperties.Contains(c.Name) && qualityTerm > c.Tol)
                return null;
        }
        return c.Tol;
    }

    // SharpFluids' quality as a two-phase quality in [0, 1], or -1 for single phase, the same for the comparison and the
    // tolerances: its "two-phase" quality can be a rounding error outside [0, 1] (-3e-13 is the saturated liquid; its PH
    // and PS give -8e-17 for n-butane's saturated liquid at 11 Pa, where vV/vL is 1.5e6), and a quality in [0, 1] with a
    // single-phase label is a sentinel too: CoolProp's phase determination after a DT, DH or DS flash labels vapour just
    // outside the dome (q > 1) gas and sets q = 1 (R134a and propane on the saturation line; n-butane's saturated vapour
    // 1 K below Tc)
    private static double SharpFluidsQuality(Snapshot sf)
        => sf.Q is >= -1e-12 and <= 1 + 1e-12 && (Phases)sf.Phase is not (Phases.Liquid or Phases.Gas or Phases.Supercritical
            or Phases.SupercriticalGas or Phases.SupercriticalLiquid) ? Math.Clamp(sf.Q, 0, 1) : -1;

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
        List<FluidParityState> states = States.Where(s => s.Region == region && Applies(flash, s)).ToList();

        // The oracle for every state first, then EngineeringFluids
        List<Snapshot> sharp = states.Select(s => RunSharpFluids(f => flash.SharpFluids(f, s))).ToList();
        List<Snapshot> ours = states.Select(s => RunEngineeringFluids(e => flash.EngineeringFluids(e, s))).ToList();

        var problems = new List<string>();
        var worst = Checks.ToDictionary(c => c.Name, _ => (err: 0.0, at: ""));
        int compared = 0, bothFailed = 0, onlyOursSolved = 0, oursWhereSharpInvalid = 0;
        var sharpFluidsInvalid = new List<string>();

        for (int i = 0; i < states.Count; i++)
        {
            FluidParityState state = states[i];
            Snapshot sf = sharp[i], ef = ours[i];

            if (sf.Failed || ef.Failed)
            {
                if (sf.Failed && ef.Failed)
                    bothFailed++;
                else if (sf.Failed && ReproducesReferenceState(ef, state))
                    onlyOursSolved++; // CoolProp gave up on an input whose state EngineeringFluids found correctly
                else
                    problems.Add($"{state}: SharpFluids {(sf.Failed ? "failed" : "succeeded with " + sf)}, {Setup.Name} {(ef.Failed ? "failed: " + ef.Error : "succeeded with " + ef)}");
                continue;
            }

            // SharpFluids answered with a state that does not satisfy the inputs or cannot exist: ours must not copy it
            if (!IsValidAnswer(sf, state, flash))
            {
                if (IsValidAnswer(ef, state, flash))
                {
                    sharpFluidsInvalid.Add($"{state}: SharpFluids gave {sf}");
                    if (ReproducesReferenceState(ef, state))
                        oursWhereSharpInvalid++; // and EngineeringFluids found the very state the inputs came from
                }
                else
                    problems.Add($"{state}: neither system gave a valid state. SharpFluids {sf}; {Setup.Name} {ef}");
                continue;
            }

            compared++;

            // Quality: SharpFluids' sentinels mean single phase. A state on a saturation line may be called saturated
            // (q = 0/1, or within 1e-9 of it) by one system and single-phase by the other - the same physical state,
            // whose T, p, rho, h and s are still compared below.
            double sfQ = SharpFluidsQuality(sf);
            double twoPhaseQ = sfQ == -1 ? ef.Q : sfQ;
            bool boundaryAmbiguity = (sfQ == -1) != (ef.Q == -1) && (state.OnSaturationLine || twoPhaseQ <= 1e-9 || twoPhaseQ >= 1 - 1e-9);
            // Both two-phase, one exactly on a saturation line and the other a rounding inside it (CoolProp 8's HS flash
            // lands isobutane's saturated liquid at 283 K at q = 1.1e-9): the same state again, but the mixture densities
            // differ by that quality times vV - vL, and so do the bulk properties evaluated at them - the compressibility
            // of a mixture just inside the liquid line, the EOS's at a density 1e-7 below the liquid's, by 1.5e-6
            static bool OnALine(double q) => q <= TwoPhaseQualityTol || q >= 1 - TwoPhaseQualityTol;
            bool lineAmbiguity = boundaryAmbiguity || (sfQ != -1 && ef.Q != -1 && sfQ != ef.Q && OnALine(sfQ) && OnALine(ef.Q));
            if (!boundaryAmbiguity)
            {
                if (!(Math.Abs(sfQ - ef.Q) <= (state.Region == Regions.NearCritical ? NearCriticalQualityTol : QualityTol)))
                    problems.Add($"{state}: Quality SharpFluids {sfQ} vs {Setup.Name} {ef.Q}");
                if (sf.Phase != ef.Phase)
                    problems.Add($"{state}: Phase SharpFluids {(Phases)sf.Phase} vs {Setup.Name} {(Phases)ef.Phase}");
            }

            foreach (Check c in Checks)
            {
                if (c.When is not null && !(c.When(sf) && c.When(ef)))
                    continue;
                if (!Setup.HasTransport && c.Name is "DynamicViscosity" or "Conductivity" or "Prandtl")
                    continue;
                if (boundaryAmbiguity && c.Name is "SoundSpeed" or "SurfaceTension" or "GasDensity" or "LiquidDensity")
                    continue; // saturated vs single-phase conventions differ for these; the state itself is compared above
                if (lineAmbiguity && BulkProperties.Contains(c.Name))
                    continue;
                if (Tolerance(c, flashName, state, sf) is not double tol)
                    continue;
                // The density of a state one system puts on the line and the other a rounding inside it, in single phase
                // by SharpFluids' account: within the quality difference too (propane's HS flash at 18 Pa: q = 1.3e-9 is a
                // 1.2e-3 lower mixture density, where vV/vL is 1e6)
                if (boundaryAmbiguity && sfQ == -1 && c.Name is "Density")
                    tol += TwoPhaseQualityTol * ef.D * Math.Abs(1 / ef.GasD - 1 / ef.LiqD);
                double a = c.Get(sf), b = c.Get(ef);
                double err = Math.Abs(a - b) / Math.Max(Math.Abs(a), c.Floor);
                if (!(err <= tol))
                    problems.Add(string.Create(CultureInfo.InvariantCulture, $"{state}: {c.Name} SharpFluids {a:G10} vs {Setup.Name} {b:G10} (rel {err:E1})"));
                if (err > worst[c.Name].err)
                    worst[c.Name] = (err, state.ToString());
            }
        }

        var report = new StringBuilder($"{Setup.Name} {flashName}/{region}: {states.Count} states, {compared} compared, {bothFailed} failed in both, " +
            $"{onlyOursSolved} solved only by EngineeringFluids (checked against the reference state) and {sharpFluidsInvalid.Count} answered invalidly by SharpFluids.\n");
        foreach (string invalid in sharpFluidsInvalid.Take(5))
            report.AppendLine("  SharpFluids invalid: " + invalid);
        foreach (var (name, (err, at)) in worst.Where(w => w.Value.err > 0))
            report.AppendLine(string.Create(CultureInfo.InvariantCulture, $"  {name,-17} worst rel {err:E1}  at {at}"));
        Console.WriteLine(report);

        Assert.AreEqual(0, problems.Count, $"{problems.Count} differences for {flashName}/{region}:\n  " + string.Join("\n  ", problems.Take(25)) + "\n" + report);
        // Where SharpFluids' answer is invalid (on CoolProp 6.4: CO2's DS on the saturation lines, mostly), EngineeringFluids
        // finding the reference state counts as verified too
        int verified = compared + onlyOursSolved + oursWhereSharpInvalid;
        Assert.IsTrue(verified >= MinComparedFraction * states.Count, $"Only {verified} of {states.Count} states verified for {flashName}/{region}.\n{report}");
    }

    // Within 1e-6 - or, for a near-critical reference state, which CoolProp itself only resolves to ~1e-6, within the
    // near-critical state tolerance
    private static bool Close(double a, double b, double floor, FluidParityState state)
        => Math.Abs(a - b) <= (state.Region == Regions.NearCritical ? NearCriticalStateTol : 1e-6) * Math.Max(Math.Abs(b), floor);

    // The inputs of every update come from a reference state, so when SharpFluids gives up but EngineeringFluids does
    // not, EngineeringFluids must have found that very state
    public static bool ReproducesReferenceState(Snapshot s, FluidParityState state)
        => !s.Failed && Close(s.T, state.T, 1, state) && Close(s.P, state.P, 1, state) && Close(s.D, state.D, 1e-3, state)
            && Close(s.H, state.H, 1e3, state) && Close(s.S, state.S, 10, state);

    private static bool Satisfies(Snapshot s, FluidParityState state, Input input) => input switch
    {
        Input.T => Close(s.T, state.T, 1, state),
        Input.P => Close(s.P, state.P, 1, state),
        Input.D => Close(s.D, state.D, 1e-3, state),
        Input.H => Close(s.H, state.H, 1e3, state),
        Input.S => Close(s.S, state.S, 10, state),
        _ => Math.Abs(s.Q - state.Q) <= 1e-9,
    };

    // A state that satisfies the update's inputs and can exist: positive pressure within twice the EOS's range, and a
    // quality in [0, 1] (give or take rounding) when it says two-phase
    public static bool IsValidAnswer(Snapshot s, FluidParityState state, Flash flash)
        => !s.Failed && Satisfies(s, state, flash.A) && Satisfies(s, state, flash.B)
            && s.P > 0 && s.P <= 2 * Setup.Pmax
            && ((Phases)s.Phase != Phases.Twophase || s.Q is >= -1e-12 and <= 1 + 1e-12);

    // ------------------------------------------------------------------
    // Constants, limits, names and saturation helpers
    // ------------------------------------------------------------------
    [TestMethod]
    public void LimitsAndConstants_MatchSharpFluids()
    {
        var f = new Fluid(Setup.SharpFluids);
        f.UpdatePT(EngineeringUnits.Pressure.FromBar(1), EngineeringUnits.Temperature.FromKelvins(Setup.Tc + 20)); // MolarMass is only set by an update
        IEngineeringFluid e = Setup.Create();

        Assert.AreEqual(f.LimitTemperatureMin!.Kelvins, e.LimitTemperatureMin.Kelvin, 1e-12);
        Assert.AreEqual(f.LimitTemperatureMax!.Kelvins, e.LimitTemperatureMax.Kelvin, 1e-12);
        Assert.AreEqual(f.LimitPressureMin!.Pascal, e.LimitPressureMin.Pascal, 1e-9 * f.LimitPressureMin.Pascal);
        Assert.AreEqual(f.LimitPressureMax!.Pascal, e.LimitPressureMax.Pascal, 1e-3);
        Assert.AreEqual(f.CriticalTemperature!.Kelvins, e.CriticalTemperature.Kelvin, 1e-12);
        Assert.AreEqual(f.CriticalPressure!.Pascal, e.CriticalPressure.Pascal, 1e-6);
        Assert.AreEqual(f.T_freeze!.Kelvins, e.T_freeze.Kelvin, 1e-12);
        Assert.AreEqual(f.MolarMass!.KilogramPerMole, e.MolarMass.KilogramPerMole, 1e-15);

        // The definition's own copies, which the reference states are classified with
        Assert.AreEqual(Setup.Ttriple, e.LimitTemperatureMin.Kelvin, 1e-12);
        Assert.AreEqual(Setup.Ptriple, e.LimitPressureMin.Pascal, 1e-9 * Setup.Ptriple);
        Assert.AreEqual(Setup.Tc, e.CriticalTemperature.Kelvin, 1e-12);
        Assert.AreEqual(Setup.Pc, e.CriticalPressure.Pascal, 1e-6);
        Assert.AreEqual(Setup.Tmax, e.LimitTemperatureMax.Kelvin, 1e-12);
        Assert.AreEqual(Setup.Pmax, e.LimitPressureMax.Pascal, 1e-3);
        Assert.AreEqual(Setup.MolarMass, e.MolarMass.KilogramPerMole, 1e-15);
    }

    [TestMethod]
    public void EngineeringFluid_KnowsItByEveryName()
    {
        Type type = Setup.Create().GetType();
        foreach (string name in Setup.Names)
        {
            foreach (string spelling in new[] { name, name.ToLowerInvariant(), name.ToUpperInvariant(), $" {name} " })
            {
                Assert.IsTrue(EngineeringFluid.TryCreate(spelling, out IEngineeringFluid? e), spelling);
                Assert.IsInstanceOfType(e, type, spelling);
            }
            Assert.IsTrue(EngineeringFluid.Names.Contains(name), $"EngineeringFluid.Names lacks {name}");
        }
    }

    [TestMethod]
    public void GetSatTemperatureAndPressure_MatchSharpFluids()
    {
        FluidParityDefinition d = Setup;
        var f = new Fluid(d.SharpFluids);

        // From the triple-point pressure to 0.9999 Pc, and from the triple point to 5 mK below Tc (or the definition's
        // SaturationCheck* range)
        // (SharpFluids keeps 15 significant digits: its triple-point pressure can round a hair above the model's, and below
        // it its GetSatTemperature returns null)
        double pLow = d.SaturationCheckPmin ?? d.Ptriple * (1 + 1e-14), tLow = d.SaturationCheckTmin ?? d.Ttriple;
        double pMax = d.SaturationCheckPmax ?? 0.9999 * d.Pc, tMax = d.SaturationCheckTmax ?? d.Tc - 5e-3;
        double[] pressures = Enumerable.Range(0, 30).Select(i => i == 0 ? pLow : Math.Exp(Math.Log(pLow) + i * (Math.Log(pMax) - Math.Log(pLow)) / 29)).ToArray();
        double[] temperatures = Enumerable.Range(0, 30).Select(i => tLow + i * (tMax - tLow) / 29).ToArray();
        double[] tsat = pressures.Select(p => f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(p))!.Kelvins).ToArray();
        double[] psat = temperatures.Select(t => f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(t))!.Pascal).ToArray();
        double tAbove = f.GetSatTemperature(EngineeringUnits.Pressure.FromPascal(1.5 * d.Pc))!.Kelvins;
        double pAbove = f.GetSatPressure(EngineeringUnits.Temperature.FromKelvins(d.Tc + 10))!.Pascal;

        IEngineeringFluid e = d.Create();
        for (int i = 0; i < pressures.Length; i++)
        {
            // CoolProp's pressure noise as a temperature: over dpsat/dT
            double tol = 1e-8 * tsat[i];
            if (d.SaturationPressureNoise > 0)
            {
                double t = Math.Max(tsat[i], d.Ttriple);
                double dpdT = (e.GetSatPressure(Temperature.FromKelvin(t + 1e-3)).Pascal - e.GetSatPressure(Temperature.FromKelvin(t)).Pascal) / 1e-3;
                tol = Math.Max(tol, d.SaturationPressureNoise / dpdT);
            }
            Assert.AreEqual(tsat[i], e.GetSatTemperature(Pressure.FromPascal(pressures[i])).Kelvin, tol, $"Tsat at {pressures[i]} Pa");
        }
        for (int i = 0; i < temperatures.Length; i++)
            Assert.AreEqual(psat[i], e.GetSatPressure(Temperature.FromKelvin(temperatures[i])).Pascal, Math.Max(d.SaturationPressureTol * psat[i], d.SaturationPressureNoise), $"psat at {temperatures[i]} K");

        // Both: above the critical point the critical values (SharpFluids' to its 15 significant digits)
        Assert.AreEqual(tAbove, e.GetSatTemperature(Pressure.FromPascal(1.5 * d.Pc)).Kelvin, 1e-14 * tAbove);
        Assert.AreEqual(pAbove, e.GetSatPressure(Temperature.FromKelvin(d.Tc + 10)).Pascal, 1e-14 * pAbove);
    }

    // Tsat of single-phase states (the boiling limit a model reads off a liquid or gas state). SharpFluids' is the
    // saturation temperature of the state's own pressure - for a liquid the EOS's pressure at the converged density, which
    // carries the liquid's rounding (n-pentane's liquid at 180 K and 100 Pa: 1e-3 Pa, 1e-4 K in Tsat) - so it is compared
    // within the Tsat difference that pressure makes too.
    [TestMethod]
    public void Tsat_OfSinglePhaseStates_MatchesSharpFluids()
    {
        List<FluidParityState> states = States.Where(s => !s.TwoPhase && s.P >= (Setup.SaturationCheckPmin ?? Setup.Ptriple) && s.P < 0.999 * Setup.Pc && s.Region != Regions.RangeEdge).Take(40).ToList();
        Assert.IsTrue(states.Count > 10, $"only {states.Count} states");
        (double Tsat, double P)[] expected = states.Select(s =>
        {
            var f = new Fluid(Setup.SharpFluids);
            f.UpdatePT(EngineeringUnits.Pressure.FromPascal(s.P), EngineeringUnits.Temperature.FromKelvins(s.T));
            return (f.Tsat!.Kelvins, f.Pressure!.Pascal);
        }).ToArray();

        for (int i = 0; i < states.Count; i++)
        {
            IEngineeringFluid e = Setup.Create();
            e.UpdatePT(Pressure.FromPascal(states[i].P), Temperature.FromKelvin(states[i].T));
            double tsat = e.Tsat.Kelvin;
            double rounding = Math.Abs(Setup.Create().GetSatTemperature(Pressure.FromPascal(Math.Max(expected[i].P, Setup.Ptriple))).Kelvin - tsat);
            Assert.AreEqual(expected[i].Tsat, tsat, 1e-8 * expected[i].Tsat + rounding, $"Tsat at {states[i]}");
        }
    }

    // At Pc both give the critical point for every quality. SharpFluids' Pc is the model's to 15 significant digits (with
    // all of them, rounded through EngineeringUnits, it can land above CoolProp 8's pmax_num, and its PQ flash fails). CoolProp
    // 8 labels that state two-phase, with the quality asked for; 6.4 said critical point, as EngineeringFluids still does.
    [TestMethod]
    public void UpdatePXExact_AtTheCriticalPressure_GivesSharpFluidsCriticalPoint()
    {
        double pc = new Fluid(Setup.SharpFluids).CriticalPressure!.Pascal;
        Assert.AreEqual(Setup.Pc, pc, 1e-14 * Setup.Pc);
        Snapshot sf = RunSharpFluids(f => f.UpdatePX(EngineeringUnits.Pressure.FromPascal(pc), 0.3));
        Assert.AreEqual((int)Phases.Twophase, sf.Phase);
        Assert.AreEqual(0.3, sf.Q);

        Snapshot ef = RunEngineeringFluids(e => e.UpdatePXExact(Pressure.FromPascal(pc), 0.3));
        Assert.AreEqual((int)Phases.CriticalPoint, ef.Phase);
        Assert.AreEqual(Setup.Tc, ef.T);
        Assert.AreEqual(sf.T, ef.T, 1e-14 * sf.T);
        Assert.AreEqual(sf.P, ef.P, 1e-6);
        Assert.AreEqual(sf.D, ef.D, StateTol * sf.D);
        Assert.AreEqual(sf.H, ef.H, StateTol * Math.Abs(sf.H));
        Assert.AreEqual(sf.S, ef.S, StateTol * Math.Abs(sf.S));
        Assert.AreEqual(0.3, ef.Q);
    }
}
