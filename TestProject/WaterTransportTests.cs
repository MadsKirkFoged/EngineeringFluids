using EngineeringFluids.Fluids;
using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.InteropServices;

namespace TestProject;

// CoolProp's water, called straight into the CoolProp64 library the SharpFluids package ships (CoolProp 6.4.2dev; its
// SharpFluids wrapper returns 0 for the alphaR derivatives). Only ever give it inputs it can solve: a C++ exception
// thrown through these exports crashes the test process. And only from tests that do not run in parallel: CoolProp
// loads its fluid library on first use without a lock, and two threads doing that at once crash it too.
internal sealed class CoolPropWater : IDisposable
{
    [DllImport("CoolProp64", EntryPoint = "CSharp_PropsSI")]
    public static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);

    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_factory__SWIG_0")]
    private static extern IntPtr Factory(string backend, string fluids);
    [DllImport("CoolProp64", EntryPoint = "CSharp_delete_AbstractState")]
    private static extern void Delete(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_update")]
    private static extern void Update(IntPtr state, int inputPair, double value1, double value2);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_T")]
    private static extern double T(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_rhomass")]
    private static extern double Rhomass(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_delta")]
    private static extern double Delta(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_tau")]
    private static extern double Tau(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_dalphar_dDelta")]
    private static extern double DalpharDDelta(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_d2alphar_dDelta2")]
    private static extern double D2alpharDDelta2(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_cpmass")]
    private static extern double Cpmass(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_cvmass")]
    private static extern double Cvmass(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_viscosity")]
    private static extern double Viscosity(IntPtr state);
    [DllImport("CoolProp64", EntryPoint = "CSharp_AbstractState_conductivity")]
    private static extern double Conductivity(IntPtr state);

    private readonly IntPtr _state = Factory("HEOS", "Water");

    public void UpdateDmassT(double rhomass, double t) => Update(_state, (int)input_pairs.DmassT_INPUTS, rhomass, t);
    public void UpdateDmolarT(double rhomolar, double t) => Update(_state, (int)input_pairs.DmolarT_INPUTS, rhomolar, t);
    public double T() => T(_state);
    public double Rhomass() => Rhomass(_state);
    public double Delta() => Delta(_state);
    public double Tau() => Tau(_state);
    public double DalpharDDelta() => DalpharDDelta(_state);
    public double D2alpharDDelta2() => D2alpharDDelta2(_state);
    public double Cpmass() => Cpmass(_state);
    public double Cvmass() => Cvmass(_state);
    public double Viscosity() => Viscosity(_state);
    public double Conductivity() => Conductivity(_state);

    public void Dispose() => Delete(_state);
}

// Water's transport correlations - IAPWS 2008 viscosity, IAPWS 2011 thermal conductivity, Mulero surface tension -
// on their own: the EOS inputs they need (alphaR derivatives at the state and at T_R = 1.5 Tc, cp, cv) are given
// explicitly, or taken from CoolProp itself - so these check the ports independently of the IAPWS-95 implementation.
[TestClass]
[DoNotParallelize] // CoolProp
public class WaterTransportCorrelationTests
{
    private const double Tc = 647.096;
    private const double TR = 1.5 * Tc;                        // CoolProp's tau there is exactly 1/1.5
    private const double ReducingRhomolar = 17873.72799560906; // mol/m3, CoolProp's delta = rhomolar / this

    // CoolProp's alphaR_delta and alphaR_deltadelta at tau = 1/1.5 and this delta. CoolProp forms delta as
    // rhomolar / 17873.73 mol/m3, which cannot hit every double: then the nearest one it can (1 ulp off) is used.
    private static (double dDelta, double dDelta2) ReferenceDerivatives(CoolPropWater reference, double delta)
    {
        double rhomolar = delta * ReducingRhomolar;
        for (int i = 0; i < 4 && rhomolar / ReducingRhomolar != delta; i++)
        {
            double next = rhomolar / ReducingRhomolar < delta ? Math.BitIncrement(rhomolar) : Math.BitDecrement(rhomolar);
            if (Math.Abs(next / ReducingRhomolar - delta) > Math.Abs(rhomolar / ReducingRhomolar - delta))
                break;
            rhomolar = next;
        }

        reference.UpdateDmolarT(rhomolar, TR);
        double achieved = reference.Delta();
        Assert.IsTrue(achieved == delta || Math.BitIncrement(achieved) == delta || Math.BitDecrement(achieved) == delta,
            $"reference delta {achieved:R} for {delta:R}");
        Assert.AreEqual(1 / 1.5, reference.Tau(), 0.0, "reference tau");
        return (reference.DalpharDDelta(), reference.D2alpharDDelta2());
    }

    // Our correlations with every EOS input from CoolProp, next to CoolProp's own result at the same state
    private sealed record Evaluated(double Viscosity, double CoolPropViscosity, double Conductivity, double CoolPropConductivity);

    private static Evaluated Evaluate(CoolPropWater state, CoolPropWater reference, double t, double rhomass)
    {
        state.UpdateDmassT(rhomass, t);
        double T = state.T(), rho = state.Rhomass(), delta = state.Delta();
        double dDelta = state.DalpharDDelta(), dDelta2 = state.D2alpharDDelta2();
        double coolPropViscosity = state.Viscosity();

        var temperature = Temperature.FromKelvin(T);
        var density = Density.FromKilogramPerCubicMeter(rho);

        // Viscosity: reference derivatives at delta = rho/322; conductivity: at the EOS delta (both as CoolProp)
        var (viscosityRefD1, viscosityRefD2) = ReferenceDerivatives(reference, rho / 322);
        double viscosity = WaterViscosity.Viscosity(temperature, density, dDelta, dDelta2, viscosityRefD1, viscosityRefD2).PascalSecond;

        var (conductivityRefD1, conductivityRefD2) = ReferenceDerivatives(reference, delta);
        double conductivity = WaterThermalConductivity.Conductivity(temperature, density, delta, dDelta, dDelta2, conductivityRefD1, conductivityRefD2,
            SpecificHeatCapacity.FromJoulePerKilogramKelvin(state.Cpmass()), SpecificHeatCapacity.FromJoulePerKilogramKelvin(state.Cvmass()),
            DynamicViscosity.FromPascalSecond(coolPropViscosity)).WattPerMeterKelvin;

        return new Evaluated(viscosity, coolPropViscosity, conductivity, state.Conductivity());
    }

    private static double Rel(double expected, double actual) => Math.Abs(actual / expected - 1);

    // EOS inputs for which CoolProp's clamp switches the critical enhancement off (DeltaChibar < 0 at any rho > 0, and 0 at
    // rho = 0): a state stiffer than the reference. What remains is the background - dilute gas times finite density.
    private const double StiffDDelta = 1, StiffDDelta2 = 0, ReferenceDDelta = 0, ReferenceDDelta2 = 0;

    // IAPWS R12-08, Table 4: (T K, rho kg/m3, mu uPa s) of Eq. (10) with mu_2 = 1, given to 6 decimals
    private static readonly (double T, double Rho, double Mu)[] Iapws2008Table4 =
    {
        (298.15, 998, 889.735100), (298.15, 1200, 1437.649467), (373.15, 1000, 307.883622), (433.15, 1, 14.538324),
        (433.15, 1000, 217.685358), (873.15, 1, 32.619287), (873.15, 100, 35.802262), (873.15, 600, 77.430195),
        (1173.15, 1, 44.217245), (1173.15, 100, 47.640433), (1173.15, 400, 64.154608),
    };

    // IAPWS R12-08, Table 5: the critical region, mu_2 included
    private static readonly (double T, double Rho, double Mu)[] Iapws2008Table5 =
    {
        (647.35, 122, 25.520677), (647.35, 222, 31.337589), (647.35, 272, 36.228143),
        (647.35, 322, 42.961579), (647.35, 372, 45.688204), (647.35, 422, 49.436256),
    };

    // IAPWS R15-11, Table 4 (lambda_2 = 0) and Table 5 (critical region): (T K, rho kg/m3, lambda mW/m/K, last digit).
    // rho = 0 is CoolProp's 1e-14 kg/m3, as in its own tests.
    private static readonly (double T, double Rho, double Lambda, double Ulp)[] Iapws2011Table4 =
    {
        (298.15, 1e-14, 18.4341883, 1e-7), (298.15, 998, 607.712868, 1e-6), (298.15, 1200, 799.038144, 1e-6), (873.15, 1e-14, 79.1034659, 1e-7),
    };

    private static readonly (double T, double Rho, double Lambda, double Ulp)[] Iapws2011Table5 =
    {
        (647.35, 1, 51.9298924, 1e-7), (647.35, 122, 130.922885, 1e-6), (647.35, 222, 367.787459, 1e-6), (647.35, 272, 757.959776, 1e-6),
        (647.35, 322, 1443.75556, 1e-5), (647.35, 372, 650.319402, 1e-6), (647.35, 422, 448.883487, 1e-6), (647.35, 750, 600.961346, 1e-6),
    };

    [TestMethod]
    public void Viscosity_Background_MatchesIapws2008Table4()
    {
        foreach (var (t, rho, mu) in Iapws2008Table4)
        {
            double actual = WaterViscosity.Viscosity(Temperature.FromKelvin(t), Density.FromKilogramPerCubicMeter(rho),
                StiffDDelta, StiffDDelta2, ReferenceDDelta, ReferenceDDelta2).PascalSecond * 1e6;
            Assert.AreEqual(mu, actual, 1e-6, $"T={t} K, rho={rho} kg/m3");
        }
    }

    [TestMethod]
    public void Conductivity_Background_MatchesIapws2011Table4()
    {
        // Any finite cp, cv and viscosity: with the enhancement off they only multiply a zero
        var cp = SpecificHeatCapacity.FromJoulePerKilogramKelvin(4000);
        var mu = DynamicViscosity.FromPascalSecond(1e-3);
        foreach (var (t, rho, lambda, ulp) in Iapws2011Table4)
        {
            double actual = WaterThermalConductivity.Conductivity(Temperature.FromKelvin(t), Density.FromKilogramPerCubicMeter(rho), rho / 322,
                StiffDDelta, StiffDDelta2, ReferenceDDelta, ReferenceDDelta2, cp, cp, mu).WattPerMeterKelvin * 1e3;
            Assert.AreEqual(lambda, actual, ulp, $"T={t} K, rho={rho} kg/m3");
        }
    }

    // The full correlations, enhancement included, with IAPWS-95 inputs (CoolProp's): every IAPWS check value to its
    // published digits
    [TestMethod]
    public void WithCoolPropEosInputs_MatchIapwsCheckValues()
    {
        using var state = new CoolPropWater();
        using var reference = new CoolPropWater();

        foreach (var (t, rho, mu) in Iapws2008Table4.Concat(Iapws2008Table5))
            Assert.AreEqual(mu, Evaluate(state, reference, t, rho).Viscosity * 1e6, 1e-6, $"viscosity at T={t} K, rho={rho} kg/m3");

        foreach (var (t, rho, lambda, ulp) in Iapws2011Table4.Concat(Iapws2011Table5))
            Assert.AreEqual(lambda, Evaluate(state, reference, t, rho).Conductivity * 1e3, ulp, $"conductivity at T={t} K, rho={rho} kg/m3");
    }

    // The ports against CoolProp's own routines with identical inputs, over liquid, gas, supercritical, two-phase bulk
    // states and the critical region. Of these 424 states, 224 have the enhancements on, and in 121 of those the
    // viscosity takes the other branch of Y (zeta >= 0.3817). Measured: the viscosity is bit-identical at every state;
    // the conductivity at 384 of them, the rest within 3.3e-16 (its dilute-gas powers are products here, pow() in
    // CoolProp - with pow() it is bit-identical everywhere too).
    [TestMethod]
    public void WithCoolPropEosInputs_ReproduceCoolProp()
    {
        using var state = new CoolPropWater();
        using var reference = new CoolPropWater();

        var points = new List<(double T, double Rho)>();
        foreach (double t in new[] { 273.16, 280, 300, 350, 400, 450, 500, 550, 600, 640, 700, 800, 1000, 1273.15, 1500, 2000 })
            foreach (double rho in new[] { 1e-3, 0.1, 1, 10, 50, 100, 200, 300, 322, 400, 500, 600, 700, 800, 900, 1000, 1050, 1100, 1200 })
                points.Add((t, rho));
        foreach (double t in new[] { 647.1, 647.15, 647.2, 647.35, 648, 650, 655, 670 })
            foreach (double rho in new[] { 100, 200, 250, 280, 300, 310, 315, 320, 322, 324, 330, 340, 360, 400, 450 })
                points.Add((t, rho));

        double worstMu = 0, worstLambda = 0;
        string atMu = "", atLambda = "";
        foreach (var (t, rho) in points)
        {
            Evaluated e = Evaluate(state, reference, t, rho);
            double errMu = Rel(e.CoolPropViscosity, e.Viscosity);
            double errLambda = Rel(e.CoolPropConductivity, e.Conductivity);
            if (!(errMu <= worstMu)) { worstMu = errMu; atMu = $"T={t} K, rho={rho} kg/m3: {e.Viscosity:R} vs {e.CoolPropViscosity:R}"; }
            if (!(errLambda <= worstLambda)) { worstLambda = errLambda; atLambda = $"T={t} K, rho={rho} kg/m3: {e.Conductivity:R} vs {e.CoolPropConductivity:R}"; }
        }

        Console.WriteLine($"{points.Count} states. Worst viscosity {worstMu:E2} ({atMu}); worst conductivity {worstLambda:E2} ({atLambda})");
        Assert.IsTrue(worstMu <= 1e-15, $"viscosity {worstMu:E2} at {atMu}");
        Assert.IsTrue(worstLambda <= 1e-15, $"conductivity {worstLambda:E2} at {atLambda}");
    }

    // CoolProp 6.4.2dev: (T K, sigma N/m)
    private static readonly (double T, double Sigma)[] SurfaceTensionReference =
    {
        (273.16, 0.0757055097380121), (300, 0.071769324052462113), (373.15, 0.058920585659229238),
        (500, 0.031264474019764094), (600, 0.0083003258382644343), (640, 0.00082229348832465717),
    };

    [TestMethod]
    public void SurfaceTension_MatchesCoolProp()
    {
        foreach (var (t, sigma) in SurfaceTensionReference)
            Assert.AreEqual(sigma, WaterSurfaceTension.SurfaceTension(Temperature.FromKelvin(t)).NewtonPerMeter, 0.0, $"T={t} K");

        // And CoolProp itself, from the triple point to 1 K below Tc (bit-identical: same pow, same order)
        for (int i = 0; i <= 200; i++)
        {
            double t = 273.16 + i * (Tc - 1 - 273.16) / 200;
            Assert.AreEqual(CoolPropWater.PropsSI("I", "T", t, "Q", 0, "Water"),
                WaterSurfaceTension.SurfaceTension(Temperature.FromKelvin(t)).NewtonPerMeter, 0.0, $"T={t:R} K");
        }

        Assert.AreEqual(0.0, WaterSurfaceTension.SurfaceTension(Temperature.FromKelvin(Tc)).NewtonPerMeter);
        Assert.IsTrue(double.IsNaN(WaterSurfaceTension.SurfaceTension(Temperature.FromKelvin(Tc + 1e-9)).NewtonPerMeter));
    }
}

// Water's transport properties through the state, against CoolProp 6.4.2dev (the SharpFluids 3.0.510 build).
//
// ======================================================================================================================
// THESE NEED THE IAPWS-95 EOS (WaterEos) AND THE WATER ANCILLARIES. Until those are merged every test here fails with
// NotImplementedException - that is expected. Once they are in, every value must agree to 1e-9.
// ======================================================================================================================
[TestClass]
[TestCategory("NeedsWaterEos")]
[DoNotParallelize] // CoolProp
public class WaterTransportStateTests
{
    private const double RelTol = 1e-9;
    private const double Tc = 647.096;

    private static void AssertRelTol(double expected, double actual, string what, double tol)
    {
        double rel = Math.Abs(actual / expected - 1);
        Assert.IsTrue(rel <= tol, $"{what}: expected {expected:R}, actual {actual:R}, rel {rel:E2}");
    }

    private static void AssertRel(double expected, double actual, string what)
    {
        double rel = Math.Abs(actual / expected - 1);
        Assert.IsTrue(rel <= RelTol, $"{what}: expected {expected:R}, actual {actual:R}, rel {rel:E2}");
    }

    // (T K, rho kg/m3, mu Pa s, lambda W/m/K), CoolProp at DmassT
    private static readonly (double T, double Rho, double Mu, double Lambda)[] TRhoStates =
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
    public void TRhoStates_MatchCoolProp()
    {
        foreach (var (t, rho, mu, lambda) in TRhoStates)
        {
            var water = new Water { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(rho) };
            AssertRel(mu, water.DynamicViscosity.PascalSecond, $"viscosity at T={t} K, rho={rho} kg/m3");
            AssertRel(lambda, water.Conductivity.WattPerMeterKelvin, $"conductivity at T={t} K, rho={rho} kg/m3");
        }
    }

    // (p Pa, T K, rho kg/m3, mu Pa s, lambda W/m/K), CoolProp at PT
    private static readonly (double P, double T, double Rho, double Mu, double Lambda)[] PTStates =
    {
        (101325, 293.15, 998.2071504679284, 0.0010015961431205946, 0.598012355523438),
        (1e6, 473.15, 4.853858845701027, 1.5876042973405564E-05, 0.0363119377573586),
        (25e6, 650, 488.84603410096, 5.6551974670928765E-05, 0.41094259804705663),
    };

    [TestMethod]
    public void PTStates_MatchCoolProp()
    {
        foreach (var (p, t, rho, mu, lambda) in PTStates)
        {
            var water = new Water();
            water.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
            // UpdatePT solves the pressure to 1e-8 (by design, see SolveRhoMolar_TP), so a gas density is only that close
            AssertRelTol(rho, water.Density.KilogramPerCubicMeter, $"density at p={p} Pa, T={t} K", 2e-8);
            AssertRelTol(mu, water.DynamicViscosity.PascalSecond, $"viscosity at p={p} Pa, T={t} K", 2e-8);
            AssertRelTol(lambda, water.Conductivity.WattPerMeterKelvin, $"conductivity at p={p} Pa, T={t} K", 2e-8);
        }
    }

    // (T K, sigma N/m, liquid mu Pa s, liquid lambda W/m/K, vapor mu, vapor lambda), CoolProp at QT
    private static readonly (double T, double Sigma, double MuL, double LambdaL, double MuV, double LambdaV)[] SaturationStates =
    {
        (273.16, 0.0757055097380121, 0.0017913578521483893, 0.55559853949349081, 8.9457814641845512E-06, 0.016760576323722728),
        (300, 0.071769324052462113, 0.00085375135424305235, 0.609444986677558, 9.759577077891826E-06, 0.018562921669707941),
        (373.15, 0.058920585659229238, 0.0002815820076656736, 0.677210514516111, 1.2232152237186659E-05, 0.024570253748875514),
        (500, 0.031264474019764094, 0.00011789837693445807, 0.63943791903106173, 1.6593767239137638E-05, 0.044197188012712885),
        (600, 0.0083003258382644343, 7.5667448743232683E-05, 0.50767308001809386, 2.1276334503547485E-05, 0.093663979182223508),
        (640, 0.00082229348832465717, 5.5307299905514279E-05, 0.43251932927451503, 2.7860448210414812E-05, 0.26818312084708307),
    };

    [TestMethod]
    public void SaturationStates_MatchCoolProp()
    {
        foreach (var (t, sigma, muL, lambdaL, muV, lambdaV) in SaturationStates)
        {
            var liquid = new Water();
            liquid.UpdateTXExact(Temperature.FromKelvin(t), 0);
            AssertRel(sigma, liquid.SurfaceTension.NewtonPerMeter, $"surface tension at T={t} K");
            AssertRel(muL, liquid.DynamicViscosity.PascalSecond, $"liquid viscosity at T={t} K");
            AssertRel(lambdaL, liquid.Conductivity.WattPerMeterKelvin, $"liquid conductivity at T={t} K");

            var vapor = new Water();
            vapor.UpdateTXExact(Temperature.FromKelvin(t), 1);
            AssertRel(muV, vapor.DynamicViscosity.PascalSecond, $"vapor viscosity at T={t} K");
            AssertRel(lambdaV, vapor.Conductivity.WattPerMeterKelvin, $"vapor conductivity at T={t} K");
        }
    }

    // Inside the dome CoolProp evaluates both at the bulk state (T, mixture density) - so does HelmholtzFluid
    [TestMethod]
    public void TwoPhase_IsTheBulkState_LikeCoolProp()
    {
        var water = new Water();
        water.UpdateTXExact(Temperature.FromKelvin(300), 0.5);
        AssertRel(0.051178033154050014, water.Density.KilogramPerCubicMeter, "mixture density at T=300 K, q=0.5");
        AssertRel(9.750750958363576E-06, water.DynamicViscosity.PascalSecond, "viscosity at T=300 K, q=0.5");
        AssertRel(0.01856301077492378, water.Conductivity.WattPerMeterKelvin, "conductivity at T=300 K, q=0.5");
    }

    // Single-phase states over the whole range, against CoolProp live at the same (T, rho). Not closer to Tc than
    // 647.35 K: nearer, (dp/drho)_T is so small that the EOS's own last-digit differences from CoolProp show up at 1e-9.
    [TestMethod]
    public void SinglePhaseGrid_MatchesCoolProp()
    {
        using var coolProp = new CoolPropWater();
        double worstMu = 0, worstLambda = 0;
        string atMu = "", atLambda = "";
        int count = 0;

        foreach (double t in new[] { 273.16, 280, 300, 350, 400, 450, 500, 550, 600, 640, 647.35, 648, 650, 655, 670, 700, 800, 1000, 1273.15, 1500, 2000 })
        {
            // Below Tc, leave out the dome (and a margin around it)
            double rhoL = t < Tc ? CoolPropWater.PropsSI("Dmass", "T", t, "Q", 0, "Water") : double.NaN;
            double rhoV = t < Tc ? CoolPropWater.PropsSI("Dmass", "T", t, "Q", 1, "Water") : double.NaN;

            foreach (double rho in new[] { 1e-3, 0.1, 1, 10, 50, 100, 200, 250, 300, 322, 350, 400, 500, 600, 700, 800, 900, 1000, 1050, 1100, 1200 })
            {
                if (t < Tc && rho > 0.9 * rhoV && rho < 1.01 * rhoL)
                    continue;

                count++;
                coolProp.UpdateDmassT(rho, t);
                var water = new Water { Temperature = Temperature.FromKelvin(t), Density = Density.FromKilogramPerCubicMeter(rho) };

                double errMu = Math.Abs(water.DynamicViscosity.PascalSecond / coolProp.Viscosity() - 1);
                double errLambda = Math.Abs(water.Conductivity.WattPerMeterKelvin / coolProp.Conductivity() - 1);
                if (!(errMu <= worstMu)) { worstMu = errMu; atMu = $"T={t} K, rho={rho} kg/m3"; }
                if (!(errLambda <= worstLambda)) { worstLambda = errLambda; atLambda = $"T={t} K, rho={rho} kg/m3"; }
            }
        }

        Console.WriteLine($"{count} states. Worst viscosity {worstMu:E2} ({atMu}); worst conductivity {worstLambda:E2} ({atLambda})");
        Assert.IsTrue(count > 280, $"only {count} states");
        Assert.IsTrue(worstMu <= RelTol, $"viscosity {worstMu:E2} at {atMu}");
        Assert.IsTrue(worstLambda <= RelTol, $"conductivity {worstLambda:E2} at {atLambda}");
    }
}
