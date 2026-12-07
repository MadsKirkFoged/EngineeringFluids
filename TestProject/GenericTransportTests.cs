using EngineeringFluids.Fluids;
using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Runtime.InteropServices;
using System.Text;

namespace TestProject;

// The generic (data-driven) transport framework - ViscosityModel, ConductivityModel, SurfaceTensionCorrelation and
// their contribution classes - against
//  (a) the hand-written Ammonia correlations, with Ammonia's TRANSPORT block expressed through the generic classes, and
//  (b) CoolProp 8.0.0 itself (the CoolProp64 library SharpFluids 3.0.518 ships), contribution by contribution, for
//      the fluids whose transport data EngineeringFluids now carries but whose EOS it does not have yet. CoolProp is
//      set to a (T, rho) state, and the few EOS quantities a correlation needs (pressure, dp/dT, cp, cv, viscosity,
//      alphar derivatives, also on the Olchowy-Sengers reference isotherm) are taken from CoolProp too - so these
//      check the correlations themselves, and the critical enhancement exactly as it will run once the EOS exists.
[TestClass]
public class GenericTransportTests
{
    public TestContext TestContext { get; set; } = null!;

    // ---------------------------------------------------------------------------------------------------------------
    // Ammonia's TRANSPORT block (CoolProp 8.0.0 Ammonia.json) through the generic classes. This is a test fixture
    // only: AmmoniaModel keeps its hand-written correlations.
    // ---------------------------------------------------------------------------------------------------------------
    internal static class AmmoniaGeneric
    {
        public static readonly ViscosityModel Viscosity = new(
            ViscosityDilute.CollisionIntegral(
                a: [4.9931822, -0.61122364, 0.0, 0.18535124, -0.11160946],
                t: [0, 1, 2, 3, 4],
                C: 0.0000021357, molarMass: MolarMass.FromKilogramPerMole(0.01703026),
                sigmaEta: Length.FromMeter(2.957e-10), epsilonOverK: Temperature.FromKelvin(386)),
            ViscosityInitialDensity.RainwaterFriend(
                b: [-1.7999496, 46.692621, -534.60794, 3360.4074, -13019.164, 33414.23, -58711.743, 71426.686, -59834.012, 33652.741, -12027.35, 2434.8205, -208.07957],
                t: [-0.0, -0.5, -1.0, -1.5, -2.0, -2.5, -3.0, -3.5, -4.0, -4.5, -5.0, -5.5, -6.0],
                sigmaEta: Length.FromMeter(2.957e-10), epsilonOverK: Temperature.FromKelvin(386)),
            ViscosityHigherOrder.ModifiedBatschinskiHildebrand(
                T_reduce: Temperature.FromKelvin(405.4), rhomolar_reduce: Molarity.FromMolesPerCubicMeter(13211.8),
                a: [0.000004005040600989671, -0.000014107915123955129, 3.4760743039321816e-05, 0.000004631310990138071, -0.000003937374461785061, -0.00001200075068367531, 0.0000019284977991745305],
                d1: [3, 3, 2, 4, 4, 2, 4],
                t1: [0, 1, 2, 2, 3, 4, 4],
                gamma: [0, 0, 0, 0, 0, 0, 0],
                l: [1, 1, 1, 1, 1, 1, 1],
                f: [0.0], d2: [1], t2: [0],
                g: [1], h: [0],
                p: [1], q: [0]));

        public static readonly ConductivityModel Conductivity = new(
            ConductivityDilute.RatioOfPolynomials(
                A: [0.03589, -0.000175, 4.551e-7, 1.685e-10, -4.828e-13],
                n: [0, 1, 2, 3, 4],
                B: [1.0],
                m: [0],
                T_reducing: Temperature.FromKelvin(1)),
            ConductivityResidual.Polynomial(
                B: [0.03808645, 0.06647986, -0.0300295, 0.00998779],
                t: [0, 0, 0, 0],
                d: [1, 2, 3, 4],
                T_reducing: Temperature.FromKelvin(1), rhomass_reducing: Density.FromKilogramPerCubicMeter(235)),
            ConductivityCritical.Ammonia);

        public static readonly SurfaceTensionCorrelation SurfaceTension = new(
            a: [0.1028, -0.09453],
            n: [1.211, 5.585],
            Tc: Temperature.FromKelvin(405.4));
    }

    // (T, rho) states over the whole range of the hand-written correlations (and beyond): 196..725 K, 0.001..760 kg/m3,
    // set directly (no flash), single- and two-phase alike - the correlations only see (T, rho)
    private static IEnumerable<Ammonia> AmmoniaGrid()
    {
        for (int i = 0; i < 60; i++)
        {
            double t = 196.0 + i * (725.0 - 196.0) / 59 + 0.0137; // never exactly 405.4 K, where Tufeu's enhancement diverges
            for (int j = 0; j < 60; j++)
            {
                double rho = Math.Exp(Math.Log(1e-3) + j * (Math.Log(760) - Math.Log(1e-3)) / 59);
                yield return new Ammonia { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(rho) };
            }
        }
    }

    private static double Rel(double actual, double expected) => actual == expected ? 0 : Math.Abs(actual - expected) / Math.Abs(expected);

    [TestMethod]
    public void Ammonia_GenericViscosity_MatchesHandWritten()
    {
        int n = 0, identical = 0;
        double worst = 0;
        string worstAt = "";
        foreach (Ammonia a in AmmoniaGrid())
        {
            double generic = AmmoniaGeneric.Viscosity.Evaluate(a).PascalSecond;
            double hand = AmmoniaViscosity.Viscosity(a.Temperature, a.MolarDensity).PascalSecond;
            n++;
            if (generic == hand) identical++;
            double r = Rel(generic, hand);
            if (r > worst) { worst = r; worstAt = $"T={a.Temperature.Kelvin:G6} K, rho={a.Density.KilogramPerCubicMeter:G6} kg/m3"; }
        }
        TestContext.WriteLine($"viscosity: {identical}/{n} bit-identical, worst relative difference {worst:E2} at {worstAt}");
        Assert.IsTrue(worst <= 2e-15, $"viscosity: worst relative difference {worst:E2} at {worstAt}");
    }

    [TestMethod]
    public void Ammonia_GenericConductivity_MatchesHandWritten()
    {
        int n = 0, identical = 0;
        double worst = 0;
        string worstAt = "";
        foreach (Ammonia a in AmmoniaGrid())
        {
            double generic = AmmoniaGeneric.Conductivity.Evaluate(a).WattPerMeterKelvin;
            double hand = AmmoniaThermalConductivity.Conductivity(a.Temperature, a.Density).WattPerMeterKelvin;
            n++;
            if (generic == hand) identical++;
            double r = Rel(generic, hand);
            if (r > worst) { worst = r; worstAt = $"T={a.Temperature.Kelvin:G6} K, rho={a.Density.KilogramPerCubicMeter:G6} kg/m3"; }
        }
        TestContext.WriteLine($"conductivity: {identical}/{n} bit-identical, worst relative difference {worst:E2} at {worstAt}");
        Assert.IsTrue(worst <= 2e-15, $"conductivity: worst relative difference {worst:E2} at {worstAt}");
    }

    [TestMethod]
    public void Ammonia_GenericSurfaceTension_IsBitIdenticalToHandWritten()
    {
        for (int i = 0; i <= 200; i++)
        {
            double t = 195.0 + i * (406.0 - 195.0) / 200;
            double generic = AmmoniaGeneric.SurfaceTension.Evaluate(Temperature.FromKelvin(t)).NewtonPerMeter;
            double hand = AmmoniaSurfaceTension.SurfaceTension(Temperature.FromKelvin(t)).NewtonPerMeter;
            Assert.IsTrue(generic.Equals(hand), $"T={t} K: generic {generic:R}, hand-written {hand:R}"); // NaN above Tc in both
        }
        Assert.AreEqual(0.0, AmmoniaGeneric.SurfaceTension.Evaluate(Temperature.FromKelvin(405.4)).NewtonPerMeter);
    }

    // ---------------------------------------------------------------------------------------------------------------
    // CoolProp 8.0.0, called straight into the CoolProp64 library of the SharpFluids package. SharpFluids'
    // AbstractState wrapper creates and updates the state (it turns CoolProp errors into exceptions); the values its
    // wrapper does not expose (or reports as 0) are read through the library's own exports.
    // ---------------------------------------------------------------------------------------------------------------
    private static class Native
    {
        private const string Lib = "CoolProp64";
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_T")] public static extern double T(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_rhomolar")] public static extern double Rhomolar(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_rhomass")] public static extern double Rhomass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_p")] public static extern double P(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_tau")] public static extern double Tau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_delta")] public static extern double Delta(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_gas_constant")] public static extern double GasConstant(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cpmolar")] public static extern double Cpmolar(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cvmolar")] public static extern double Cvmolar(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_viscosity")] public static extern double Viscosity(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_conductivity")] public static extern double Conductivity(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alpha0_dTau2")] public static extern double D2alpha0_dTau2(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_alphar")] public static extern double Alphar(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_dalphar_dTau")] public static extern double Dalphar_dTau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_dalphar_dDelta")] public static extern double Dalphar_dDelta(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alphar_dDelta2")] public static extern double D2alphar_dDelta2(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alphar_dDelta_dTau")] public static extern double D2alphar_dDelta_dTau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_T_critical")] public static extern double TCritical(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_p_critical")] public static extern double PCritical(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_T_reducing")] public static extern double TReducing(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_Ttriple")] public static extern double TTriple(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_Tmax")] public static extern double TMax(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_pmax")] public static extern double PMax(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_viscosity_contributions")]
        public static extern void ViscosityContributions(IntPtr s, out double dilute, out double initialDensity, out double residual, out double critical);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_conductivity_contributions")]
        public static extern void ConductivityContributions(IntPtr s, out double dilute, out double initialDensity, out double residual, out double critical);
        [DllImport(Lib, EntryPoint = "CSharp_PropsSI")]
        public static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);
        // A string result comes back through SWIG's string callback, which SharpFluids registers (see ClassInitialize)
        [DllImport(Lib, EntryPoint = "CSharp_get_fluid_param_string")]
        public static extern string GetFluidParam(string fluid, string param);
    }

    private sealed class CoolPropState : IDisposable
    {
        private readonly AbstractState _state;

        public CoolPropState(string fluid)
            => _state = AbstractState.factory("HEOS", fluid) ?? throw new InvalidOperationException($"CoolProp has no fluid {fluid}");

        public IntPtr Handle => _state.swigCPtr.Handle;

        public bool TryUpdate(input_pairs pair, double value1, double value2)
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

        public void Dispose() => _state.Dispose();
    }

    // ITransportState from CoolProp: everything CoolProp itself feeds its transport routines at this state
    private readonly struct CoolPropTransportState : ITransportState
    {
        public double Temperature { get; init; }
        public double MolarDensity { get; init; }
        public double MassDensity { get; init; }
        public double Tau { get; init; }
        public double Delta { get; init; }
        public double Pressure { get; init; }
        public double DpDTConstantDensity { get; init; }
        public double GasConstant { get; init; }
        public double MolarCp { get; init; }
        public double MolarCv { get; init; }
        public double Viscosity { get; init; }
        public double Alpha0_dTau2 { get; init; }
        public double AlphaR { get; init; }
        public double AlphaR_dTau { get; init; }
        public double AlphaR_dDelta { get; init; }
        public double AlphaR_dDelta2 { get; init; }

        // alphar derivatives at (TauRef, Delta): CoolProp updated to (rho, T_ref) - the Olchowy-Sengers reference isotherm
        public double TauRef { get; init; }
        public double AlphaR_dDeltaRef { get; init; }
        public double AlphaR_dDelta2Ref { get; init; }

        public void AlphaR_DeltaDerivativesAtTau(double tau, out double dDelta, out double dDelta2)
        {
            if (!(Math.Abs(tau - TauRef) <= 1e-15 * TauRef))
                throw new InvalidOperationException($"The reference isotherm was read at tau = {TauRef:R}, asked for {tau:R}");
            dDelta = AlphaR_dDeltaRef;
            dDelta2 = AlphaR_dDelta2Ref;
        }
    }

    private static CoolPropTransportState Read(CoolPropState s, CoolPropState? reference)
    {
        IntPtr h = s.Handle;
        double rho = Native.Rhomolar(h), delta = Native.Delta(h), tau = Native.Tau(h), R = Native.GasConstant(h);
        return new CoolPropTransportState
        {
            Temperature = Native.T(h),
            MolarDensity = rho,
            MassDensity = Native.Rhomass(h),
            Tau = tau,
            Delta = delta,
            Pressure = Native.P(h),
            DpDTConstantDensity = rho * R * (1 + delta * Native.Dalphar_dDelta(h) - delta * tau * Native.D2alphar_dDelta_dTau(h)),
            GasConstant = R,
            MolarCp = Native.Cpmolar(h),
            MolarCv = Native.Cvmolar(h),
            Viscosity = Native.Viscosity(h),
            Alpha0_dTau2 = Native.D2alpha0_dTau2(h),
            AlphaR = Native.Alphar(h),
            AlphaR_dTau = Native.Dalphar_dTau(h),
            AlphaR_dDelta = Native.Dalphar_dDelta(h),
            AlphaR_dDelta2 = Native.D2alphar_dDelta2(h),
            TauRef = reference is null ? double.NaN : Native.Tau(reference.Handle),
            AlphaR_dDeltaRef = reference is null ? double.NaN : Native.Dalphar_dDelta(reference.Handle),
            AlphaR_dDelta2Ref = reference is null ? double.NaN : Native.D2alphar_dDelta2(reference.Handle),
        };
    }

    // Makes SharpFluids register its handlers for CoolProp errors before any native call here can raise one
    [ClassInitialize]
    public static void RegisterCoolPropErrorHandlers(TestContext _)
    {
        using var s = new CoolPropState("Water");
    }

    // Single-phase (T, p) points over the fluid's range, kept away from the critical point
    private static IEnumerable<(double T, double P)> SinglePhaseGrid(CoolPropState s)
    {
        IntPtr h = s.Handle;
        double tc = Native.TCritical(h), pc = Native.PCritical(h);
        double tMin = Native.TTriple(h) + 2, tMax = Math.Min(Native.TMax(h), 2.5 * tc);
        double pMin = 1e3, pMax = Math.Min(Native.PMax(h), 5 * pc);
        const int nT = 25, nP = 16;
        for (int i = 0; i < nT; i++)
        {
            double t = tMin + (i + 0.5) * (tMax - tMin) / nT;
            for (int j = 0; j < nP; j++)
            {
                double p = Math.Exp(Math.Log(pMin) + j * (Math.Log(pMax) - Math.Log(pMin)) / (nP - 1));
                if (Math.Abs(t - tc) < 0.03 * tc && Math.Abs(p - pc) < 0.3 * pc)
                    continue;
                yield return (t, p);
            }
        }
    }

    private sealed class Worst
    {
        private readonly Dictionary<string, (double err, string at)> _worst = new();

        public void Add(string name, double actual, double expected, double scale, string at)
        {
            double err = actual == expected ? 0 : Math.Abs(actual - expected) / Math.Abs(scale);
            if (!_worst.TryGetValue(name, out var w) || !(err <= w.err))
                _worst[name] = (err, at);
        }

        public double this[string name] => _worst[name].err;

        public string Report() => string.Join(Environment.NewLine,
            _worst.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => $"  {kv.Key,-24} {kv.Value.err:E2}  at {kv.Value.at}"));
    }

    // Every contribution and the totals against CoolProp's own contributions at the same (T, rho), each error relative to
    // the property's total (contributions can cross zero). A null conductivity is not compared (and not asked of CoolProp).
    private static Worst CompareWithCoolProp(string fluid, ViscosityModel viscosity, ConductivityModel? conductivity, double? olchowySengersTref,
                                             out int states)
    {
        var worst = new Worst();
        states = 0;
        using var s = new CoolPropState(fluid);
        using var reference = olchowySengersTref is null ? null : new CoolPropState(fluid);

        foreach (var (t, p) in SinglePhaseGrid(s))
        {
            if (!s.TryUpdate(input_pairs.PT_INPUTS, p, t))
                continue;
            IntPtr h = s.Handle;
            double rho = Native.Rhomolar(h);
            if (!(rho > 0) || Math.Abs(Native.T(h) - t) > 1e-9 * t)
                continue;
            if (reference is not null && !reference.TryUpdate(input_pairs.DmolarT_INPUTS, rho, olchowySengersTref!.Value))
                continue;

            CoolPropTransportState state = Read(s, reference);
            string at = string.Create(CultureInfo.InvariantCulture, $"T={t:G6} K, p={p:G4} Pa, rho={rho:G6} mol/m3");

            Native.ViscosityContributions(h, out double vDilute, out double vInitial, out double vResidual, out double vCritical);
            double vTotal = Native.Viscosity(h);
            viscosity.Contributions(in state, out double eDilute, out double eInitial, out double eHigher, out double eCritical);
            worst.Add("viscosity dilute", eDilute, vDilute, vTotal, at);
            worst.Add("viscosity initial", eInitial, vInitial, vTotal, at);
            worst.Add("viscosity higher order", eHigher, vResidual, vTotal, at);
            worst.Add("viscosity critical", eCritical, vCritical, vTotal, at);
            worst.Add("viscosity", viscosity.Evaluate(in state), vTotal, vTotal, at);
            states++;

            if (conductivity is null)
                continue;
            Native.ConductivityContributions(h, out double cDilute, out double cInitial, out double cResidual, out double cCritical);
            double cTotal = Native.Conductivity(h);
            conductivity.Contributions(in state, out double kDilute, out double kResidual, out double kCritical);
            worst.Add("conductivity dilute", kDilute, cDilute, cTotal, at);
            worst.Add("conductivity initial", 0, cInitial, cTotal, at);
            worst.Add("conductivity residual", kResidual, cResidual, cTotal, at);
            worst.Add("conductivity critical", kCritical, cCritical, cTotal, at);
            worst.Add("conductivity", conductivity.Evaluate(in state), cTotal, cTotal, at);
        }
        return worst;
    }

    private static readonly string[] ViscosityContributions =
        ["viscosity dilute", "viscosity initial", "viscosity higher order", "viscosity critical", "viscosity"];

    private static readonly string[] ConductivityContributions =
        ["conductivity dilute", "conductivity initial", "conductivity residual", "conductivity critical", "conductivity"];

    private static readonly string[] Contributions = [.. ViscosityContributions, .. ConductivityContributions];

    // fluid, T_ref of its Olchowy-Sengers enhancement (1.5 x the EOS's reducing T unless the fluid file gives one; null:
    // another critical form), and the tolerance relative to the property's total.
    //
    // The differences left are rounding: CoolProp calls pow(x, e) for every term, the generic classes multiply out integer
    // powers and take quarter/half powers from sqrt (see PowerPlan) - each term then differs by an ulp or so, and the
    // ill-conditioned sums amplify that. The worst case is the quarter-power Rainwater-Friend sum the Vogel/Huber fluids
    // and CO2 (Laesecke-Muzny) share (terms of +-3000 summing to ~0.5): ~1e-13 of the viscosity. Evaluating those powers
    // with Math.Pow (the same C runtime pow) makes it ~3e-17, at the cost of 7-9 pow calls per viscosity. CO2's hardcoded
    // CoolProp 8 terms (Laesecke-Muzny dilute and higher order, Huber dilute conductivity) use Math.Pow as CoolProp does
    // and come out bit-identical, as do the Olchowy-Sengers enhancements fed CoolProp's own EOS values.
    public static IEnumerable<object[]> CoolPropFluids()
    {
        yield return ["CarbonDioxide", 456.19, 4e-13];
        yield return ["n-Butane", 1.5 * 425.125, 4e-13];
        yield return ["IsoButane", 1.5 * 407.81, 4e-13];
        yield return ["n-Propane", 1.5 * 369.89, 4e-13];
        yield return ["R134a", 1.5 * 374.18, 4e-13];
        yield return ["Ethane", 1.5 * 305.322, 5e-14];
        yield return ["n-Pentane", 1.5 * 469.7, 3e-14];
    }

    private static (ViscosityModel, ConductivityModel) TransportOf(string fluid) => fluid switch
    {
        "CarbonDioxide" => (CarbonDioxideTransport.Viscosity, CarbonDioxideTransport.Conductivity),
        "n-Butane" => (NButaneTransport.Viscosity, NButaneTransport.Conductivity),
        "IsoButane" => (IsoButaneTransport.Viscosity, IsoButaneTransport.Conductivity),
        "n-Propane" => (NPropaneTransport.Viscosity, NPropaneTransport.Conductivity),
        "R134a" => (R134aTransport.Viscosity, R134aTransport.Conductivity),
        "Ethane" => (EthaneTransport.Viscosity, EthaneTransport.Conductivity),
        "n-Pentane" => (NPentaneTransport.Viscosity, NPentaneTransport.Conductivity),
        _ => throw new ArgumentException(fluid),
    };

    [DataTestMethod]
    [DynamicData(nameof(CoolPropFluids), DynamicDataSourceType.Method)]
    [DoNotParallelize]
    public void Contributions_MatchCoolProp(string fluid, double? olchowySengersTref, double relTol)
    {
        var (viscosity, conductivity) = TransportOf(fluid);
        Worst worst = CompareWithCoolProp(fluid, viscosity, conductivity, olchowySengersTref, out int states);

        TestContext.WriteLine($"{fluid}: {states} single-phase states; worst |EF - CoolProp| / CoolProp total:");
        TestContext.WriteLine(worst.Report());

        Assert.IsTrue(states > 200, $"{fluid}: only {states} states - the grid no longer covers the fluid.");
        foreach (string name in Contributions)
            Assert.IsTrue(worst[name] <= relTol, $"{fluid} {name}: {worst[name]:E2} > {relTol:E0}{Environment.NewLine}{worst.Report()}");
    }

    // Every CoolProp fluid whose viscosity uses only forms the generic classes cover, built at test time from CoolProp's
    // own 8.0.0 fluid file (CoolPropTransportJson) - the framework against CoolProp beyond the fluids EngineeringFluids
    // carries declarations for. The conductivity is compared too where its form is covered (R22, R32, R124 and R245fa use
    // ECS, Methane a hardcoded model; CycloHexane, DimethylEther and HydrogenSulfide have no conductivity model).
    // The list is a sweep over CoolProp 8.0.0's whole fluid list; the rest have no TRANSPORT block (e.g. Ethylene, and
    // R1233zd(E), whose rho*sr viscosity CoolProp 8 dropped) or use ECS (e.g. Propylene, R143a), Chung, a hardcoded
    // higher-order term (Hydrogen, n-Hexane, Benzene, ...) or a hardcoded whole-property model (Water, Helium, R23, ...).
    public static IEnumerable<object[]> GenericCoolPropFluids() => GenericFluidList.Select(f => new object[] { f });

    private static readonly string[] GenericFluidList =
    [
        "Air", "Ammonia", "Argon", "CarbonDioxide", "CycloHexane", "DimethylEther", "Ethane", "Ethanol", "HydrogenSulfide",
        "IsoButane", "Methane", "n-Butane", "n-Decane", "n-Dodecane", "n-Nonane", "n-Octane", "n-Pentane", "n-Propane", "Nitrogen",
        "Oxygen", "R123", "R124", "R125", "R1234yf", "R1234ze(E)", "R134a", "R152A", "R22", "R245fa", "R32",
        "R404A", "R407C", "R410A", "R507A", "SulfurHexafluoride",
    ];

    [DataTestMethod]
    [DynamicData(nameof(GenericCoolPropFluids), DynamicDataSourceType.Method)]
    [DoNotParallelize]
    public void Contributions_MatchCoolProp_EveryGenericFluid(string fluid)
    {
        CoolPropTransportJson.Transport t = CoolPropTransportJson.Build(Native.GetFluidParam(fluid, "JSON"));
        Worst worst = CompareWithCoolProp(fluid, t.Viscosity, t.Conductivity, t.OlchowySengersTref, out int states);

        TestContext.WriteLine($"{fluid}: {states} single-phase states; worst |EF - CoolProp| / CoolProp total:");
        TestContext.WriteLine(worst.Report());
        if (t.ConductivityGap is not null)
            TestContext.WriteLine($"  conductivity not compared: {t.ConductivityGap}");

        // Rounding only (see CoolPropFluids): ~1e-15 for most, up to ~2e-12 where an ill-conditioned sum amplifies it
        // (Ammonia's Rainwater-Friend sum - the hand-written AmmoniaViscosity is bit-identical to the generic one)
        const double relTol = 5e-12;
        Assert.IsTrue(states > 100, $"{fluid}: only {states} states");
        foreach (string name in t.Conductivity is null ? ViscosityContributions : Contributions)
            Assert.IsTrue(worst[name] <= relTol, $"{fluid} {name}: {worst[name]:E2} > {relTol:E0}{Environment.NewLine}{worst.Report()}");
    }

    public static IEnumerable<object[]> SurfaceTensionFluids()
    {
        yield return ["CarbonDioxide", CarbonDioxideTransport.SurfaceTension];
        yield return ["n-Butane", NButaneTransport.SurfaceTension];
        yield return ["IsoButane", IsoButaneTransport.SurfaceTension];
        yield return ["n-Propane", NPropaneTransport.SurfaceTension];
        yield return ["R134a", R134aTransport.SurfaceTension];
        yield return ["Ethane", EthaneTransport.SurfaceTension];
        yield return ["n-Pentane", NPentaneTransport.SurfaceTension];
        yield return ["Ethylene", EthyleneTransport.SurfaceTension];
        yield return ["Ammonia", AmmoniaGeneric.SurfaceTension];
    }

    [DataTestMethod]
    [DynamicData(nameof(SurfaceTensionFluids), DynamicDataSourceType.Method)]
    [DoNotParallelize]
    public void SurfaceTension_MatchesCoolProp(string fluid, SurfaceTensionCorrelation correlation)
    {
        double tc = Native.PropsSI("Tcrit", "", 0, "", 0, fluid);
        double tMin = Native.PropsSI("Ttriple", "", 0, "", 0, fluid);
        double top = Math.Min(tc, correlation.CriticalTemperature.Kelvin) - 1.0; // QT flashes stay clear of the critical point
        for (int i = 0; i <= 40; i++)
        {
            double t = tMin + 0.5 + i * (top - tMin - 0.5) / 40;
            double expected = Native.PropsSI("I", "T", t, "Q", 0, fluid);
            double actual = correlation.Evaluate(Temperature.FromKelvin(t)).NewtonPerMeter;
            Assert.AreEqual(expected, actual, 1e-15 * Math.Abs(expected), $"{fluid} at T={t:R} K");
        }
        Assert.IsTrue(double.IsNaN(correlation.Evaluate(Temperature.FromKelvin(correlation.CriticalTemperature.Kelvin + 0.1)).NewtonPerMeter),
            "Above the correlation's Tc CoolProp refuses (throws); the generic correlation returns NaN.");
    }

    // The EngineeringFluids side of the critical enhancement: HelmholtzTransportState supplies cp, cv, viscosity and the
    // alphar derivatives on the reference isotherm from the fluid's own EOS. Ammonia is the only fluid with an EOS here and
    // its fluid file uses a hardcoded enhancement, so an Olchowy-Sengers term with Ammonia's reducing state (and the
    // default parameters) is evaluated both ways at the same (T, rho): from the Ammonia state, and from CoolProp's.
    [TestMethod]
    [DoNotParallelize]
    public void OlchowySengers_FromHelmholtzState_MatchesCoolPropInputs()
    {
        var critical = ConductivityCritical.SimplifiedOlchowySengers(
            AmmoniaModel.ReducingTemperature, AmmoniaModel.ReducingMolarDensity, AmmoniaModel.Critical.Pressure);
        double tRef = 1.5 * AmmoniaModel.ReducingTemperature.Kelvin;

        using var s = new CoolPropState("Ammonia");
        using var reference = new CoolPropState("Ammonia");
        int compared = 0, enhanced = 0;
        double worst = 0, worstRef = 0;
        string worstAt = "";
        foreach (var (t, p) in SinglePhaseGrid(s))
        {
            if (!s.TryUpdate(input_pairs.PT_INPUTS, p, t))
                continue;
            double rhomolar = Native.Rhomolar(s.Handle);
            if (!reference.TryUpdate(input_pairs.DmolarT_INPUTS, rhomolar, tRef))
                continue;
            CoolPropTransportState cp = Read(s, reference);

            var a = new Ammonia { Temperature = Temperature.FromKelvin(cp.Temperature), Density = Density.FromKilogramPerCubicMeter(cp.MassDensity) };
            var ef = new HelmholtzTransportState<AmmoniaModel>(a);

            // the reference isotherm from AmmoniaModel.AtTau against CoolProp's alphar derivatives at (rho, T_ref)
            ef.AlphaR_DeltaDerivativesAtTau(AmmoniaModel.ReducingTemperature.Kelvin / tRef, out double d1, out double d2);
            worstRef = Math.Max(worstRef, Math.Abs(d1 - cp.AlphaR_dDeltaRef) / Math.Max(Math.Abs(cp.AlphaR_dDeltaRef), 1e-3));
            worstRef = Math.Max(worstRef, Math.Abs(d2 - cp.AlphaR_dDelta2Ref) / Math.Max(Math.Abs(cp.AlphaR_dDelta2Ref), 1e-3));

            double fromCoolProp = critical.Evaluate(in cp);
            double fromState = critical.Evaluate(in ef);
            compared++;
            if (fromCoolProp > 0) enhanced++;
            double scale = Native.Conductivity(s.Handle);
            double err = Math.Abs(fromState - fromCoolProp) / scale;
            if (err > worst) { worst = err; worstAt = $"T={t:G6} K, p={p:G4} Pa"; }
        }
        TestContext.WriteLine($"{compared} states ({enhanced} enhanced); reference-isotherm alphar derivatives: worst {worstRef:E2}; enhancement: worst {worst:E2} of the conductivity at {worstAt}");
        Assert.IsTrue(compared > 200 && enhanced > 100, $"{compared} states, {enhanced} with an enhancement");
        Assert.IsTrue(worstRef <= 1e-9, $"reference isotherm: {worstRef:E2}");
        Assert.IsTrue(worst <= 1e-9, $"enhancement: {worst:E2} at {worstAt}");
    }
}
