using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using SharpFluids;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Runtime.InteropServices;
using System.Text;
using Phases = EngineeringFluids.Helmholtz.Phase.Phases;
using SU = EngineeringUnits;

namespace TestProject;

// The brines (CoolProp's INCOMP::MPG, INCOMP::MEG and INCOMP::MPG2) against SharpFluids 3.0.518 / CoolProp 8.0.0.
//
// SharpFluids: new Fluid(FluidList.MixPropyleneGlycolAQ) + SetFraction(percent), the way COMP2.PlantSolver uses it, over
// PlantSolver's range: 10 to 60 % by mass, from 1 K above the freezing point to 100 °C, 1 to 10 bar. Every value
// SharpFluids returns has passed through EngineeringUnits, which keeps 15 significant digits - so the grid's inputs
// have at most that many (temperatures in 0.01 K), and the comparison is to 1e-12, not to the bit.
//
// CoolProp itself (its AbstractState through SharpFluids, its values read as doubles from the library's exports):
// the properties are CoolProp's polynomials evaluated with CoolProp's operations in CoolProp's order, so on the
// machine this was written on every UpdatePT property is bit-identical, except the entropy of a few states in 10^4
// (one ulp of ln T, CoolProp's statically linked C runtime against .NET's); the tolerance there is 1e-14.
//
// Tolerances: relative 1e-12, except h, u and s, which CoolProp sets to zero at 20 °C and 101325 Pa (its reference
// state for incompressibles) and so cross zero inside the range: h and u to 1e-12 cp T, s to 1e-12 cp - the change a
// relative 1e-12 in T makes. The flashes (PH, PS) agree in T to about 5e-15: CoolProp brackets with Brent to 2e-13 K,
// EngineeringFluids iterates Newton to rounding.
//
// Known CoolProp behaviour these tests pin (a fix in SharpFluids shows up as a failing test here):
//  - CoolProp's PS flash gives up after 10 Brent steps: a few states in the grid fail.
//  - SharpFluids' Quality for a brine is 0 (never set); EngineeringFluids says -1, its single-phase value.
[TestClass]
public class IncompressibleBrineTests
{
    private const double Tol = 1e-12;

    // A brine and the mass fractions (in %) the tests use: PlantSolver's range in 5 % steps (Percents), a spread over the
    // whole data for CoolProp's PT (CoolPropPercents), and its ends and middle (FewPercents)
    public sealed record Brine(string Name, FluidList SharpFluids, Func<double, IncompressibleBrine> Create, double Tbase, double Tmax,
        int[] Percents, int[] CoolPropPercents, int[] FewPercents);

    private static readonly Brine MPG = new("MPG", FluidList.MixPropyleneGlycolAQ, x => new PropyleneGlycolAqueous(x), 305.8583, 373.15,
        [10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60], [0, 5, 10, 20, 30, 40, 50, 60], [0, 10, 30, 60]);
    private static readonly Brine MEG = new("MEG", FluidList.MixEthyleneGlycolAQ, x => new EthyleneGlycolAqueous(x), 304.878, 373.15,
        [10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60], [0, 5, 10, 20, 30, 40, 50, 60], [0, 10, 30, 60]);
    // MPG2's data covers 15 to 57 % and 228.15 to 313.15 K (SharpFluids refuses 57 %: KnownSharpFluids_MPG2At57Percent_IsRefused)
    private static readonly Brine MPG2 = new("MPG2", FluidList.MixMelinderPropyleneGlycol, x => new MelinderPropyleneGlycolAqueous(x), 270.65, 313.15,
        [15, 20, 25, 30, 35, 40, 45, 50, 55], [15, 20, 25, 30, 40, 50, 57], [15, 30, 57]);

    private static Brine Get(string name) => name switch { "MPG" => MPG, "MEG" => MEG, "MPG2" => MPG2, _ => throw new ArgumentException(name) };

    private static readonly double[] Pressures = [1e5, 2.5e5, 5e5, 10e5];

    // From 1 K above the lowest valid temperature (the freezing point, or Tmin) to Tmax in 0.01 K (40 steps), always
    // including 20 °C, the reference state
    private static IEnumerable<double> Temperatures(IncompressibleBrine e)
    {
        double first = Math.Ceiling((LowestTemperature(e) + 1) * 100) / 100, last = e.LimitTemperatureMax.Kelvin;
        int n = 40;
        for (int i = 0; i <= n; i++)
            yield return Math.Round(first + (last - first) * i / n, 2);
        yield return 293.15;
    }

    private static double LowestTemperature(IncompressibleBrine e) => Math.Max(e.T_freeze.Kelvin, e.LimitTemperatureMin.Kelvin);

    // One state as a system reports it (SI)
    private sealed record Snapshot(double T, double P, double D, double H, double S, double U, double Cp, double Cv, double Mu, double K, double Pr, double Tf);

    private static Snapshot From(Fluid f) => new(
        f.Temperature!.Kelvins, f.Pressure!.Pascal, f.Density!.KilogramPerCubicMeter, f.Enthalpy!.JoulePerKilogram,
        f.Entropy!.JoulePerKilogramKelvin, f.InternalEnergy!.JoulePerKilogram, f.Cp!.JoulePerKilogramKelvin, f.Cv!.JoulePerKilogramKelvin,
        f.DynamicViscosity!.PascalSecond, f.Conductivity!.WattPerMeterKelvin, f.Prandtl, f.T_freeze!.Kelvins);

    private static Snapshot From(IEngineeringFluid e) => new(
        e.Temperature.Kelvin, e.Pressure.Pascal, e.Density.KilogramPerCubicMeter, e.Enthalpy.JoulePerKilogram,
        e.Entropy.JoulePerKilogramKelvin, e.InternalEnergy.JoulePerKilogram, e.Cp.JoulePerKilogramKelvin, e.Cv.JoulePerKilogramKelvin,
        e.DynamicViscosity.PascalSecond, e.Conductivity.WattPerMeterKelvin, e.Prandtl, e.T_freeze.Kelvin);

    private static Snapshot From(CoolPropBrine c) => new(c.T, c.P, c.Rhomass, c.Hmass, c.Smass, c.Umass, c.Cpmass, c.Cvmass, c.Viscosity, c.Conductivity, c.Prandtl, c.Tfreeze);

    private static bool Close(double expected, double actual, double tol) => Math.Abs(expected - actual) <= tol;

    // Every property against the reference; the differences beyond tolerance, as messages
    private static IEnumerable<string> Differences(Snapshot r, Snapshot e, double rel, double relS)
    {
        double scaleH = r.Cp * r.T;
        var checks = new (string Name, double R, double E, double Tol)[]
        {
            ("T", r.T, e.T, rel * Math.Abs(r.T)),
            ("P", r.P, e.P, rel * Math.Abs(r.P)),
            ("D", r.D, e.D, rel * Math.Abs(r.D)),
            ("H", r.H, e.H, rel * scaleH),
            ("S", r.S, e.S, relS * r.Cp),
            ("U", r.U, e.U, rel * scaleH),
            ("Cp", r.Cp, e.Cp, rel * Math.Abs(r.Cp)),
            ("Cv", r.Cv, e.Cv, rel * Math.Abs(r.Cv)),
            ("Mu", r.Mu, e.Mu, rel * Math.Abs(r.Mu)),
            ("K", r.K, e.K, rel * Math.Abs(r.K)),
            ("Pr", r.Pr, e.Pr, rel * Math.Abs(r.Pr)),
            ("Tf", r.Tf, e.Tf, rel * Math.Abs(r.Tf)),
        };
        foreach (var (name, expected, actual, tol) in checks)
            if (!Close(expected, actual, tol))
                yield return string.Create(CultureInfo.InvariantCulture, $"{name}: {expected:R} vs {actual:R} (diff {actual - expected:E2}, tol {tol:E2})");
    }

    private static void AssertNoFailures(List<string> failures, int compared, string what)
    {
        Assert.IsTrue(compared > 0, $"{what}: nothing compared");
        if (failures.Count > 0)
            Assert.Fail($"{what}: {failures.Count} of {compared} states differ:\n" + string.Join("\n", failures.Take(25)));
    }

    // ----------------------------------------------------------------------------------------
    // Parity with SharpFluids, update by update
    // ----------------------------------------------------------------------------------------

    [DataTestMethod]
    [DataRow("MPG", "PT")]
    [DataRow("MPG", "PH")]
    [DataRow("MPG", "PS")]
    [DataRow("MEG", "PT")]
    [DataRow("MEG", "PH")]
    [DataRow("MEG", "PS")]
    [DataRow("MPG2", "PT")]
    [DataRow("MPG2", "PH")]
    [DataRow("MPG2", "PS")]
    public void SharpFluidsParity(string brineName, string update)
    {
        Brine brine = Get(brineName);
        var failures = new List<string>();
        int compared = 0, sharpFluidsFailed = 0;
        foreach (int percent in brine.Percents)
        {
            var f = new Fluid(brine.SharpFluids);
            f.SetFraction(percent);
            IncompressibleBrine e = brine.Create(percent / 100.0);

            // The brine and its limits
            Assert.AreEqual(f.T_freeze!.Kelvins, e.T_freeze.Kelvin, Tol * 300, $"{brine.Name} {percent} %: T_freeze");
            Assert.AreEqual(f.LimitTemperatureMin!.Kelvins, e.LimitTemperatureMin.Kelvin, $"{brine.Name}: LimitTemperatureMin");
            Assert.AreEqual(f.LimitTemperatureMax!.Kelvins, e.LimitTemperatureMax.Kelvin, $"{brine.Name}: LimitTemperatureMax");
            Assert.AreEqual(f.FractionMin, e.MassFractionMin, $"{brine.Name}: FractionMin");
            Assert.AreEqual(f.FractionMax, e.MassFractionMax, $"{brine.Name}: FractionMax");

            foreach (double T in Temperatures(e))
                foreach (double p in Pressures)
                {
                    string state = string.Create(CultureInfo.InvariantCulture, $"{brine.Name} {percent} % {update} from T={T} K, P={p} Pa");

                    // The reference state, and the update's inputs from it
                    f.UpdatePT(SU.Pressure.FromPascal(p), SU.Temperature.FromKelvins(T));
                    Assert.IsFalse(f.FailState, $"SharpFluids UpdatePT failed: {state}");
                    double h = f.Enthalpy!.JoulePerKilogram, s = f.Entropy!.JoulePerKilogramKelvin;

                    switch (update)
                    {
                        case "PT": e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T)); break;
                        case "PH": f.UpdatePH(SU.Pressure.FromPascal(p), SU.SpecificEnergy.FromJoulePerKilogram(h)); e.UpdatePH(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(h)); break;
                        case "PS": f.UpdatePS(SU.Pressure.FromPascal(p), SU.SpecificEntropy.FromJoulePerKilogramKelvin(s)); e.UpdatePS(Pressure.FromPascal(p), SpecificEntropy.FromJoulePerKilogramKelvin(s)); break;
                    }

                    if (f.FailState)
                    {
                        // CoolProp's flash gave up - PS: after 10 Brent steps; PH and PS at Tmax itself: its bracket
                        // check fails by an ulp of h (s). The brine must give the state the inputs came from.
                        sharpFluidsFailed++;
                        if (update == "PH")
                            Assert.AreEqual(brine.Tmax, T, $"SharpFluids failed: {state}");
                        if (!Close(T, e.Temperature.Kelvin, Tol * T))
                            failures.Add($"{state} (SharpFluids failed): T={e.Temperature.Kelvin:R}");
                        continue;
                    }

                    compared++;
                    Assert.AreEqual(SharpFluids.Phases.Liquid, f.Phase, state);
                    Assert.AreEqual(Phases.Liquid, e.Phase, state);
                    foreach (string d in Differences(From(f), From(e), Tol, Tol))
                        failures.Add($"{state}: {d}");
                }
        }

        AssertNoFailures(failures, compared, $"{brine.Name} {update}");
        if (update == "PT")
            Assert.AreEqual(0, sharpFluidsFailed, $"{brine.Name} PT: SharpFluids failed");
        else
            Assert.IsTrue(sharpFluidsFailed < compared / 50, $"{brine.Name} {update}: SharpFluids failed {sharpFluidsFailed} of {compared + sharpFluidsFailed}");
    }

    // ----------------------------------------------------------------------------------------
    // Parity with CoolProp itself (no EngineeringUnits in between), the whole mass-fraction range
    // ----------------------------------------------------------------------------------------

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void CoolPropParity_UpdatePT_ToTheLastBits(string brineName)
    {
        Brine brine = Get(brineName);
        var failures = new List<string>();
        int compared = 0, bitIdentical = 0;
        foreach (int percent in brine.CoolPropPercents)
        {
            double x = percent / 100.0;
            using var c = new CoolPropBrine(brine.Name, x);
            IncompressibleBrine e = brine.Create(x);
            foreach (double T in Temperatures(e).Append(LowestTemperature(e)).Append(brine.Tmax))
                foreach (double p in new[] { 0, 101325, 3e5, 50e5 })
                {
                    Assert.IsTrue(c.Update(CoolPropBrine.PT, p, T), $"CoolProp failed at {T} K, {p} Pa");
                    e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
                    Snapshot r = From(c), a = From(e);
                    compared++;
                    if (r == a)
                        bitIdentical++;
                    foreach (string d in Differences(r, a, 1e-15, 1e-14))
                        failures.Add(string.Create(CultureInfo.InvariantCulture, $"{brine.Name} {percent} % T={T:R} K, P={p} Pa: {d}"));
                }
        }
        AssertNoFailures(failures, compared, $"{brine.Name} PT against CoolProp");
        Assert.IsTrue(bitIdentical > 0.99 * compared, $"{brine.Name}: only {bitIdentical} of {compared} states bit-identical to CoolProp");
    }

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void CoolPropParity_UpdatePH_And_UpdateDP(string brineName)
    {
        Brine brine = Get(brineName);
        var failures = new List<string>();
        int compared = 0, comparedDP = 0;
        foreach (int percent in brine.FewPercents)
        {
            double x = percent / 100.0;
            using var c = new CoolPropBrine(brine.Name, x);
            IncompressibleBrine e = brine.Create(x);
            foreach (double T in Temperatures(e))
                foreach (double p in new[] { 0, 101325, 50e5 })
                {
                    Assert.IsTrue(c.Update(CoolPropBrine.PT, p, T));
                    double h = c.Hmass, rho = c.Rhomass;

                    e.UpdatePH(Pressure.FromPascal(p), Enthalpy.FromJoulePerKilogram(h));
                    if (c.Update(CoolPropBrine.HmassP, h, p))
                    {
                        compared++;
                        foreach (string d in Differences(From(c), From(e), Tol, Tol))
                            failures.Add(string.Create(CultureInfo.InvariantCulture, $"{brine.Name} {percent} % PH from T={T} K, P={p} Pa: {d}"));
                    }
                    else
                    {
                        // CoolProp's Brent needs the root strictly inside [Tmin, Tmax]: at Tmax itself its bracket check
                        // can fail by an ulp of h. The brine must give the state the inputs came from.
                        Assert.AreEqual(brine.Tmax, T, $"CoolProp PH failed at {T} K, {p} Pa");
                        Assert.AreEqual(T, e.Temperature.Kelvin, Tol * T);
                        Assert.IsTrue(c.Update(CoolPropBrine.PT, p, T));
                    }

                    // DP where the density falls with temperature at T (CoolProp's Brent over [Tmin, Tmax] then has one root)
                    e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
                    if (e.DensityTemperatureDerivative < -1e-3 && c.Update(CoolPropBrine.DmassP, rho, p))
                    {
                        comparedDP++;
                        e.UpdateDP(Density.FromKilogramPerCubicMeter(rho), Pressure.FromPascal(p));
                        foreach (string d in Differences(From(c), From(e), Tol, Tol))
                            failures.Add(string.Create(CultureInfo.InvariantCulture, $"{brine.Name} {percent} % DP from T={T} K, P={p} Pa: {d}"));
                    }
                }
        }
        AssertNoFailures(failures, compared, $"{brine.Name} PH/DP against CoolProp");
        // CoolProp's DmassP flash brackets [Tmin, Tmax] = [173.15, 373.15] K with Brent, but the density fit, extrapolated
        // far below the freezing point, falls again there (MPG 30 %: 1009 kg/m3 at 173 K, 1035 at freezing, 973 at 373 K):
        // for most densities both ends of the bracket are below it, and CoolProp fails (about 60 % of these states)
        Assert.IsTrue(comparedDP > compared / 4, $"{brine.Name}: DP compared at only {comparedDP} of {compared} states");
    }

    // ----------------------------------------------------------------------------------------
    // Known CoolProp / SharpFluids behaviour
    // ----------------------------------------------------------------------------------------

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    // CoolProp 6.4's dρ/dT threw at exactly T = Tbase (a zero denominator) and SharpFluids reported h = s = 0 there;
    // CoolProp 8 evaluates the state, and SharpFluids' h and s at Tbase are the continuous values EngineeringFluids gives
    public void AtExactlyTbase_EnthalpyAndEntropyMatchCoolProp(string brineName)
    {
        Brine brine = Get(brineName);
        var f = new Fluid(brine.SharpFluids);
        f.SetFraction(30);
        f.UpdatePT(SU.Pressure.FromBar(2), SU.Temperature.FromKelvins(brine.Tbase));
        Assert.IsFalse(f.FailState);

        using var c = new CoolPropBrine(brine.Name, 0.3);
        Assert.IsTrue(c.Update(CoolPropBrine.PT, 2e5, brine.Tbase));
        IncompressibleBrine e = brine.Create(0.3);
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(brine.Tbase));
        Assert.IsTrue(Math.Abs(c.Hmass) > 1e4, "a real enthalpy");
        foreach (var (who, h, s) in new[] { ("SharpFluids", f.Enthalpy!.JoulePerKilogram, f.Entropy!.JoulePerKilogramKelvin), ("EngineeringFluids", e.Enthalpy.JoulePerKilogram, e.Entropy.JoulePerKilogramKelvin) })
        {
            Assert.AreEqual(c.Hmass, h, 1e-12 * c.Cpmass * brine.Tbase, $"{who}' h at Tbase");
            Assert.AreEqual(c.Smass, s, 1e-12 * c.Cpmass, $"{who}' s at Tbase");
        }
    }

    [TestMethod]
    public void KnownSharpFluids_BrineQualityIsZero_EngineeringFluidsSaysSinglePhase()
    {
        var f = new Fluid(FluidList.MixPropyleneGlycolAQ);
        f.SetFraction(30);
        f.UpdatePT(SU.Pressure.FromBar(2), SU.Temperature.FromDegreesCelsius(10));
        Assert.AreEqual(0.0, f.Quality);
        Assert.AreEqual(-1.0, new PropyleneGlycolAqueous(0.3).Quality);
    }

    // SharpFluids checks SetFraction(percent) against CoolProp's fraction_max * 100, and 0.57 * 100 is 56.99999999999999:
    // it refuses MPG2 at 57 %, the top of the data, which CoolProp itself (and EngineeringFluids) accepts
    [TestMethod]
    public void KnownSharpFluids_MPG2At57Percent_IsRefused()
    {
        var f = new Fluid(FluidList.MixMelinderPropyleneGlycol);
        Assert.ThrowsException<ArgumentException>(() => f.SetFraction(57));
        f.SetFraction(56.99999999999999);
        f.UpdatePT(SU.Pressure.FromBar(2), SU.Temperature.FromDegreesCelsius(0));
        Assert.IsFalse(f.FailState);

        using var c = new CoolPropBrine("MPG2", 0.57);
        Assert.IsTrue(c.Update(CoolPropBrine.PT, 2e5, 273.15));
        var e = new MelinderPropyleneGlycolAqueous(0.57);
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(273.15));
        Assert.AreEqual(c.Rhomass, e.Density.KilogramPerCubicMeter, 1e-12 * c.Rhomass);
    }

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void BelowFreezingOrAboveTmax_BothRefuse(string brineName)
    {
        Brine brine = Get(brineName);
        var f = new Fluid(brine.SharpFluids);
        f.SetFraction(30);
        IncompressibleBrine e = brine.Create(0.3);
        double tFreeze = e.T_freeze.Kelvin;

        foreach (double T in new[] { tFreeze - 0.01, brine.Tmax + 0.01, 150 })
        {
            f.UpdatePT(SU.Pressure.FromBar(2), SU.Temperature.FromKelvins(T));
            Assert.IsTrue(f.FailState, $"SharpFluids at {T} K");
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(T)), $"{T} K");
        }

        // Exactly at the freezing point is valid (CoolProp: T < T_freeze fails)
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(tFreeze));
        double hFreeze = e.Enthalpy.JoulePerKilogram;
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(brine.Tmax));
        double hMax = e.Enthalpy.JoulePerKilogram;

        // PH outside [h(T_freeze), h(Tmax)]
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePH(Pressure.FromBar(2), Enthalpy.FromJoulePerKilogram(hFreeze - 100)));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePH(Pressure.FromBar(2), Enthalpy.FromJoulePerKilogram(hMax + 100)));
        f.UpdatePH(SU.Pressure.FromBar(2), SU.SpecificEnergy.FromJoulePerKilogram(hFreeze - 100));
        Assert.IsTrue(f.FailState, "SharpFluids below freezing by PH");

        // ... and just inside
        e.UpdatePH(Pressure.FromBar(2), Enthalpy.FromJoulePerKilogram(hFreeze + 1e-6));
        Assert.AreEqual(tFreeze, e.Temperature.Kelvin, 1e-6);

        // Pressure: 0 Pa is fine, below is not
        e.UpdatePT(Pressure.FromPascal(0), Temperature.FromDegreeCelsius(20));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePT(Pressure.FromPascal(-1), Temperature.FromDegreeCelsius(20)));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePT(Pressure.FromPascal(double.NaN), Temperature.FromDegreeCelsius(20)));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => e.UpdatePH(Pressure.FromBar(2), Enthalpy.FromJoulePerKilogram(double.NaN)));
    }

    // ----------------------------------------------------------------------------------------
    // The brine's own behaviour
    // ----------------------------------------------------------------------------------------

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void ReferenceState_HAndSAreZeroAt20CAnd101325Pa(string brineName)
    {
        foreach (int percent in Get(brineName).FewPercents)
        {
            double x = percent / 100.0;
            IncompressibleBrine e = Get(brineName).Create(x);
            e.UpdatePT(Pressure.FromPascal(101325), Temperature.FromKelvin(293.15));
            Assert.AreEqual(0.0, e.Enthalpy.JoulePerKilogram, $"h at {x}");
            Assert.AreEqual(0.0, e.Entropy.JoulePerKilogramKelvin, $"s at {x}");
        }
    }

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void Properties_AreConsistent(string brineName)
    {
        IncompressibleBrine e = Get(brineName).Create(0.35);
        e.UpdatePT(Pressure.FromBar(3), Temperature.FromDegreeCelsius(-5));

        Assert.AreEqual(Phases.Liquid, e.Phase);
        Assert.AreEqual(-1.0, e.Quality);
        Assert.AreEqual(e.Cp.JoulePerKilogramKelvin, e.Cv.JoulePerKilogramKelvin);
        Assert.AreEqual(e.Density.KilogramPerCubicMeter, e.LiquidDensity.KilogramPerCubicMeter);
        Assert.AreEqual(e.Enthalpy.JoulePerKilogram - 3e5 / e.Density.KilogramPerCubicMeter, e.InternalEnergy.JoulePerKilogram, 1e-9);
        Assert.AreEqual(e.Cp.JoulePerKilogramKelvin * e.DynamicViscosity.PascalSecond / e.Conductivity.WattPerMeterKelvin, e.Prandtl, 1e-12 * e.Prandtl);
        Assert.AreEqual(0.35, e.MassFraction);
        Assert.AreEqual(brineName, e.Name);
        Assert.AreEqual(0.0, e.LimitPressureMin.Pascal);
        Assert.IsTrue(double.IsPositiveInfinity(e.LimitPressureMax.Pascal));

        // dh/dT = cp and ds/dT = cp/T, up to the p·v terms
        double T = e.Temperature.Kelvin, h = e.Enthalpy.JoulePerKilogram, s = e.Entropy.JoulePerKilogramKelvin, cp = e.Cp.JoulePerKilogramKelvin;
        e.UpdatePT(Pressure.FromBar(3), Temperature.FromKelvin(T + 1e-3));
        Assert.AreEqual(cp, (e.Enthalpy.JoulePerKilogram - h) / 1e-3, 1e-3 * cp);
        Assert.AreEqual(cp / T, (e.Entropy.JoulePerKilogramKelvin - s) / 1e-3, 1e-3 * cp / T);
    }

    [DataTestMethod]
    [DataRow("MPG")]
    [DataRow("MEG")]
    [DataRow("MPG2")]
    public void Flashes_RoundTrip(string brineName)
    {
        foreach (int percent in Get(brineName).FewPercents)
        {
            double x = percent / 100.0;
            IncompressibleBrine e = Get(brineName).Create(x);
            IncompressibleBrine back = Get(brineName).Create(x);
            foreach (double T in Temperatures(e))
                foreach (double p in new[] { 0, 1e5, 50e5 })
                {
                    e.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(T));
                    back.UpdatePH(e.Pressure, e.Enthalpy);
                    Assert.AreEqual(T, back.Temperature.Kelvin, 1e-12 * T, $"PH {x} {T} {p}");
                    back.UpdatePS(e.Pressure, e.Entropy);
                    Assert.AreEqual(T, back.Temperature.Kelvin, 1e-12 * T, $"PS {x} {T} {p}");
                    back.UpdateDP(e.Density, e.Pressure);
                    Assert.AreEqual(e.Density.KilogramPerCubicMeter, back.Density.KilogramPerCubicMeter, 1e-12 * e.Density.KilogramPerCubicMeter, $"DP {x} {T} {p}");
                    if (e.DensityTemperatureDerivative < -1e-2)
                        Assert.AreEqual(T, back.Temperature.Kelvin, 1e-9 * T, $"DP {x} {T} {p}");
                    else
                        Assert.IsTrue(back.DensityTemperatureDerivative <= 0, $"DP {x} {T} {p}: the state above the density maximum");
                }
        }
    }

    [TestMethod]
    public void Setters_KeepThePressure()
    {
        var e = new PropyleneGlycolAqueous(0.3);
        Assert.ThrowsException<InvalidOperationException>(() => e.Temperature = Temperature.FromDegreeCelsius(10), "no pressure yet");

        e.UpdatePT(Pressure.FromBar(4), Temperature.FromDegreeCelsius(10));
        e.Temperature = Temperature.FromDegreeCelsius(30);
        Assert.AreEqual(4e5, e.Pressure.Pascal);
        Assert.AreEqual(303.15, e.Temperature.Kelvin, 1e-12);

        double rho = e.Density.KilogramPerCubicMeter;
        e.Temperature = Temperature.FromDegreeCelsius(50);
        e.Density = Density.FromKilogramPerCubicMeter(rho);
        Assert.AreEqual(303.15, e.Temperature.Kelvin, 1e-9);
        Assert.AreEqual(4e5, e.Pressure.Pascal);
    }

    [TestMethod]
    public void BeforeAnyUpdate_TheStateIsNaN()
    {
        var e = new EthyleneGlycolAqueous(0.3);
        Assert.IsTrue(double.IsNaN(e.Temperature.Kelvin));
        Assert.IsTrue(double.IsNaN(e.Density.KilogramPerCubicMeter));
        Assert.IsTrue(double.IsNaN(e.Enthalpy.JoulePerKilogram));
        Assert.IsFalse(double.IsNaN(e.T_freeze.Kelvin));
    }

    [TestMethod]
    public void MassFraction_OutsideTheData_Throws()
    {
        foreach (double x in new[] { -0.01, 0.6000001, 1, double.NaN })
        {
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => new PropyleneGlycolAqueous(x), $"{x}");
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => new EthyleneGlycolAqueous(x), $"{x}");
        }
        foreach (double x in new[] { 0.1499999, 0.5700001, 0, 1, double.NaN })
            Assert.ThrowsException<ArgumentOutOfRangeException>(() => new MelinderPropyleneGlycolAqueous(x), $"MPG2 {x}");
        Assert.AreEqual(0.15, new MelinderPropyleneGlycolAqueous(0.15).MassFraction);
        Assert.AreEqual(0.57, new MelinderPropyleneGlycolAqueous(Ratio.FromPercent(57)).MassFraction, 1e-16);
        Assert.AreEqual(0.6, new PropyleneGlycolAqueous(0.6).MassFraction);
        Assert.AreEqual(0.3, new PropyleneGlycolAqueous(Ratio.FromPercent(30)).MassFraction, 1e-16);
        Assert.AreEqual(0.0, new EthyleneGlycolAqueous(0).MassFraction);
    }

    [TestMethod]
    public void WhatABrineDoesNotHave_ThrowsNotSupported()
    {
        IEngineeringFluid e = new PropyleneGlycolAqueous(0.3);
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(20));

        var members = new (string Name, Action Call)[]
        {
            ("SoundSpeed", () => _ = e.SoundSpeed), ("SurfaceTension", () => _ = e.SurfaceTension),
            ("Compressibility", () => _ = e.Compressibility), ("Rhomolar", () => _ = e.Rhomolar),
            ("MolarInternalEnergy", () => _ = e.MolarInternalEnergy), ("Gibbsmolar", () => _ = e.Gibbsmolar),
            ("FugacityCoefficient", () => _ = e.FugacityCoefficient), ("Fugacity", () => _ = e.Fugacity),
            ("MolarMass", () => _ = e.MolarMass), ("Tau", () => _ = e.Tau), ("Delta", () => _ = e.Delta),
            ("Alpha0", () => _ = e.Alpha0), ("AlphaR", () => _ = e.AlphaR), ("Alpha0_dTau", () => _ = e.Alpha0_dTau),
            ("AlphaR_dDelta", () => _ = e.AlphaR_dDelta), ("AlphaR_dTau", () => _ = e.AlphaR_dTau),
            ("Tsat", () => _ = e.Tsat), ("GasDensity", () => _ = e.GasDensity),
            ("GetSatTemperature", () => e.GetSatTemperature(Pressure.FromBar(1))), ("GetSatPressure", () => e.GetSatPressure(Temperature.FromDegreeCelsius(20))),
            ("CriticalTemperature", () => _ = e.CriticalTemperature), ("CriticalPressure", () => _ = e.CriticalPressure),
            ("UpdatePX", () => e.UpdatePX(Pressure.FromBar(1), 0.5)), ("UpdatePXExact", () => e.UpdatePXExact(Pressure.FromBar(1), 0.5)),
            ("UpdateTX", () => e.UpdateTX(Temperature.FromDegreeCelsius(20), 0)), ("UpdateXT", () => e.UpdateXT(0, Temperature.FromDegreeCelsius(20))),
            ("UpdateTXExact", () => e.UpdateTXExact(Temperature.FromDegreeCelsius(20), 0)), ("UpdateXTExact", () => e.UpdateXTExact(0, Temperature.FromDegreeCelsius(20))),
            ("UpdateTS", () => e.UpdateTS(Temperature.FromDegreeCelsius(20), SpecificEntropy.FromJoulePerKilogramKelvin(0))),
            ("UpdateHS", () => e.UpdateHS(Enthalpy.FromJoulePerKilogram(0), SpecificEntropy.FromJoulePerKilogramKelvin(0))),
            ("UpdateDT", () => e.UpdateDT(Density.FromKilogramPerCubicMeter(1030), Temperature.FromDegreeCelsius(20))),
            ("UpdateDH", () => e.UpdateDH(Density.FromKilogramPerCubicMeter(1030), Enthalpy.FromJoulePerKilogram(0))),
            ("UpdateDS", () => e.UpdateDS(Density.FromKilogramPerCubicMeter(1030), SpecificEntropy.FromJoulePerKilogramKelvin(0))),
        };
        foreach (var (name, call) in members)
        {
            var ex = Assert.ThrowsException<NotSupportedException>(call, name);
            StringAssert.Contains(ex.Message, "MPG", name);
        }

        Assert.ThrowsException<ArgumentException>(() => e.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(20), Phases.Gas));
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(25), Phases.Liquid);
        Assert.AreEqual(298.15, e.Temperature.Kelvin, 1e-12);

        // The state is unchanged by the refused calls
        Assert.AreEqual(2e5, e.Pressure.Pascal);
    }

    // ----------------------------------------------------------------------------------------
    // By name
    // ----------------------------------------------------------------------------------------

    [DataTestMethod]
    [DataRow("MPG", typeof(PropyleneGlycolAqueous))]
    [DataRow("mpg", typeof(PropyleneGlycolAqueous))]
    [DataRow(" INCOMP::MPG ", typeof(PropyleneGlycolAqueous))]
    [DataRow("MEG", typeof(EthyleneGlycolAqueous))]
    [DataRow("incomp::meg", typeof(EthyleneGlycolAqueous))]
    [DataRow("MPG2", typeof(MelinderPropyleneGlycolAqueous))]
    [DataRow("Incomp::Mpg2", typeof(MelinderPropyleneGlycolAqueous))]
    public void CreateBrine_ByName(string name, Type type)
    {
        IEngineeringFluid fluid = EngineeringFluid.CreateBrine(name, 0.3);
        Assert.IsInstanceOfType(fluid, type);
        Assert.AreEqual(0.3, ((IncompressibleBrine)fluid).MassFraction);
        Assert.IsTrue(EngineeringFluid.TryCreateBrine(name, 0.25, out IEngineeringFluid? tried));
        Assert.AreEqual(0.25, ((IncompressibleBrine)tried).MassFraction);
        Assert.AreNotSame(fluid, EngineeringFluid.CreateBrine(name, 0.3), "every call gives a new state");
    }

    [DataTestMethod]
    [DataRow("INCOMP::MPG[0.3]", typeof(PropyleneGlycolAqueous), 0.3)]
    [DataRow("MPG[0.3]", typeof(PropyleneGlycolAqueous), 0.3)]
    [DataRow("INCOMP::MPG-30%", typeof(PropyleneGlycolAqueous), 0.3)]
    [DataRow("mpg-35%", typeof(PropyleneGlycolAqueous), 0.35)]
    [DataRow("INCOMP::MEG[0.45]", typeof(EthyleneGlycolAqueous), 0.45)]
    [DataRow("MEG-20%", typeof(EthyleneGlycolAqueous), 0.2)]
    [DataRow("INCOMP::MPG2[0.35]", typeof(MelinderPropyleneGlycolAqueous), 0.35)]
    [DataRow("MPG2-40%", typeof(MelinderPropyleneGlycolAqueous), 0.4)]
    public void Create_BrineWithItsFractionInTheName(string name, Type type, double massFraction)
    {
        IEngineeringFluid fluid = EngineeringFluid.Create(name);
        Assert.IsInstanceOfType(fluid, type);
        Assert.AreEqual(massFraction, ((IncompressibleBrine)fluid).MassFraction);
        Assert.IsTrue(EngineeringFluid.IsSupported(name));
    }

    [TestMethod]
    public void Create_BrineWithoutFraction_IsNotAFluid()
    {
        Assert.IsFalse(EngineeringFluid.TryCreate("MPG", out _));
        Assert.IsFalse(EngineeringFluid.TryCreate("INCOMP::MEG", out _));
        Assert.IsFalse(EngineeringFluid.TryCreate("MPG[x]", out _));
        Assert.IsFalse(EngineeringFluid.TryCreate("Water[0.3]", out _));
        var ex = Assert.ThrowsException<ArgumentException>(() => EngineeringFluid.Create("MPG"));
        StringAssert.Contains(ex.Message, "MPG[0.3]");
        Assert.IsFalse(EngineeringFluid.TryCreateBrine("Water", 0.3, out _), "a pure fluid takes no fraction");
        Assert.IsFalse(EngineeringFluid.TryCreateBrine(null, 0.3, out _));
        Assert.ThrowsException<ArgumentException>(() => EngineeringFluid.CreateBrine("MEG2", 0.3));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => EngineeringFluid.CreateBrine("MPG", 0.7));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => EngineeringFluid.Create("MPG-70%"));
        Assert.ThrowsException<ArgumentOutOfRangeException>(() => EngineeringFluid.CreateBrine("MPG2", 0.1));
        CollectionAssert.AreEqual(new[] { "MPG", "MEG", "MPG2" }, EngineeringFluid.BrineNames.ToArray());
        CollectionAssert.DoesNotContain(EngineeringFluid.Names.ToArray(), "MPG");
    }

    [TestMethod]
    public void SetFractionInPercent_IsTheMassFractionTimes100()
    {
        // SharpFluids' SetFraction(30) is CoolProp's set_mass_fractions([30 / 100.0]) - the same double as 0.3
        var f = new Fluid(FluidList.MixEthyleneGlycolAQ);
        f.SetFraction(30);
        f.UpdatePT(SU.Pressure.FromBar(2), SU.Temperature.FromDegreesCelsius(0));
        var e = (IncompressibleBrine)EngineeringFluid.CreateBrine("MEG", 30 / 100.0);
        e.UpdatePT(Pressure.FromBar(2), Temperature.FromKelvin(273.15));
        Assert.AreEqual(f.Density!.KilogramPerCubicMeter, e.Density.KilogramPerCubicMeter, 1e-12 * 1050);
        Assert.AreEqual(f.T_freeze!.Kelvins, e.T_freeze.Kelvin, 1e-12 * 260);
    }

    // ----------------------------------------------------------------------------------------
    // CoolProp's INCOMP AbstractState, its values read as doubles
    // ----------------------------------------------------------------------------------------

    /// <summary>
    /// CoolProp 8.0.0's AbstractState for an INCOMP brine: SharpFluids' wrapper creates it, sets the mass fraction
    /// and updates it (it turns CoolProp errors into exceptions, and serializes the calls that load CoolProp's
    /// libraries), and the values are read through the CoolProp64 library's own exports - no EngineeringUnits rounding.
    /// </summary>
    internal sealed class CoolPropBrine : IDisposable
    {
        private const string Lib = "CoolProp64";

        public static readonly input_pairs PT = input_pairs.PT_INPUTS, HmassP = input_pairs.HmassP_INPUTS, DmassP = input_pairs.DmassP_INPUTS;

        private static class Native
        {
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_T")] public static extern double T(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_p")] public static extern double P(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_rhomass")] public static extern double Rhomass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_hmass")] public static extern double Hmass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_smass")] public static extern double Smass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_umass")] public static extern double Umass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cpmass")] public static extern double Cpmass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cvmass")] public static extern double Cvmass(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_viscosity")] public static extern double Viscosity(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_conductivity")] public static extern double Conductivity(IntPtr s);
            [DllImport(Lib, EntryPoint = "CSharp_AbstractState_Prandtl")] public static extern double Prandtl(IntPtr s);
        }

        private readonly AbstractState _state;
        private IntPtr Handle => _state.swigCPtr.Handle;

        public CoolPropBrine(string brine, double massFraction)
        {
            _state = AbstractState.factory("INCOMP", brine) ?? throw new InvalidOperationException($"CoolProp has no INCOMP::{brine}");
            _state.set_mass_fractions(new DoubleVector(new[] { massFraction }));
        }

        /// <summary>False where CoolProp refuses the inputs</summary>
        public bool Update(input_pairs pair, double value1, double value2)
        {
            try
            {
                _state.update(pair, value1, value2);
                return true;
            }
            catch (Exception)
            {
                return false;
            }
        }

        public double T => Native.T(Handle);
        public double P => Native.P(Handle);
        public double Rhomass => Native.Rhomass(Handle);
        public double Hmass => Native.Hmass(Handle);
        public double Smass => Native.Smass(Handle);
        public double Umass => Native.Umass(Handle);
        public double Cpmass => Native.Cpmass(Handle);
        public double Cvmass => Native.Cvmass(Handle);
        public double Viscosity => Native.Viscosity(Handle);
        public double Conductivity => Native.Conductivity(Handle);
        public double Prandtl => Native.Prandtl(Handle);
        public double Tfreeze => _state.keyed_output(Parameters.iT_freeze);

        public void Dispose() => _state.Dispose();
    }
}
