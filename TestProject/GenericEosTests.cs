using EngineeringFluids.Helmholtz;
using EngineeringUnits.Fast;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using System;
using System.Collections.Generic;
using System.Linq;

namespace TestProject;

// The generic Helmholtz term classes (Helmholtz/Terms) and MeltingLine against CoolProp 8.0.0, for the fluids
// Tools/FluidCodegen.cs can generate: each fluid's EOS built from CoolProp's own fluid file (CoolPropEosJson - the
// codegen's mapping), evaluated at single-phase states CoolProp's PT flash found, and compared term sum by term sum with
// CoolProp's alpha0, alphaR and their derivatives at the same (rho, T). So the next fluid's generated model is checked
// before it exists - the target fluids of the transcritical and hydrocarbon racks first, then a few more.
[TestClass]
public class GenericEosTests
{
    public TestContext TestContext { get; set; } = null!;

    public static IEnumerable<object[]> Fluids()
    {
        // (R22 and R152A are left out: their cp0 forms - IdealGasHelmholtzCP0PolyT/CP0Constant - have no generic class yet)
        foreach (string fluid in new[] { "CarbonDioxide", "n-Butane", "IsoButane", "n-Propane", "R134a", "Ethane", "n-Pentane", "Water",
            "Ethylene", "Propylene", "R32", "R1234yf", "R1234ze(E)", "R245fa" })
            yield return [fluid];
    }

    // The fluids above that have a melting line
    public static IEnumerable<object[]> FluidsWithAMeltingLine()
    {
        foreach (string fluid in new[] { "CarbonDioxide", "n-Butane", "IsoButane", "n-Propane", "Ethane", "n-Pentane", "Water", "Ethylene", "Propylene" })
            yield return [fluid];
    }

    [DataTestMethod]
    [DynamicData(nameof(Fluids), DynamicDataSourceType.Method)]
    public void GenericTerms_MatchCoolProp(string fluid)
    {
        CoolPropEosJson eos;
        try
        {
            eos = CoolPropEosJson.Build(CoolPropAbstractState.FluidJson(fluid));
        }
        catch (NotSupportedException e)
        {
            Assert.Inconclusive($"{fluid}: {e.Message} is not covered by the generic term classes");
            return;
        }

        using var coolProp = new CoolPropAbstractState(fluid);
        double tc = CoolPropFunctions.PropsSI("Tcrit", "", 0, "", 0, fluid), pc = CoolPropFunctions.PropsSI("pcrit", "", 0, "", 0, fluid);
        double ptriple = CoolPropFunctions.PropsSI("ptriple", "", 0, "", 0, fluid);

        var names = new[] { "alpha0", "alpha0_tau", "alpha0_tautau", "alphar", "alphar_delta", "alphar_tau", "alphar_deltadelta", "alphar_tautau", "alphar_deltatau" };
        var worst = names.ToDictionary(n => n, _ => (Err: 0.0, At: ""));
        double worstIsotherm = 0;
        int states = 0;

        // Single phase over the fluid's range: 14 temperatures, 12 pressures, away from the critical point
        double tLow = eos.Ttriple + 0.02 * (tc - eos.Ttriple), tHigh = 0.98 * eos.Tmax;
        double pLow = Math.Max(10 * ptriple, 100), pHigh = Math.Min(0.9 * eos.Pmax, 20 * pc);
        foreach (double t in Enumerable.Range(0, 14).Select(i => tLow + i * (tHigh - tLow) / 13))
        {
            if (Math.Abs(t - tc) < 1)
                continue;
            foreach (double p in Enumerable.Range(0, 12).Select(i => Math.Exp(Math.Log(pLow) + i * (Math.Log(pHigh) - Math.Log(pLow)) / 11)))
            {
                // CoolProp 8's PT flash rejects liquid below the melting line above Pc too (6.4 did not check there), and
                // through PropsSI such a rejection is left pending and thrown by the next call ("FATAL: An earlier pending
                // exception from unmanaged code was missed"): states within 10 mK of the line are left out
                if (eos.Melting?.TemperatureFrom(Pressure.FromPascal(p), Pressure.FromPascal(ptriple)).Kelvin is double tm && t < tm + 0.01)
                    continue;
                double rho = CoolPropFunctions.PropsSI("Dmolar", "P", p, "T", t, fluid);
                if (!double.IsFinite(rho) || rho <= 0 || rho > 1e7)
                    continue;
                coolProp.UpdateDmolarT(rho, t);
                double tau = coolProp.Tau, delta = coolProp.Delta;
                states++;

                eos.Evaluate(delta, tau, out IdealDerivatives ideal, out ResidualDerivatives residual);
                double[] ours = [ideal.Value, ideal.dTau, ideal.dTau2, residual.Value, residual.dDelta, residual.dTau, residual.dDelta2, residual.dTau2, residual.dDeltadTau];
                double[] theirs = [coolProp.Alpha0, coolProp.Alpha0_dTau, coolProp.Alpha0_dTau2, coolProp.AlphaR, coolProp.AlphaR_dDelta, coolProp.AlphaR_dTau,
                    coolProp.AlphaR_dDelta2, coolProp.AlphaR_dTau2, coolProp.AlphaR_dDeltadTau];
                for (int k = 0; k < names.Length; k++)
                {
                    double err = Math.Abs(ours[k] - theirs[k]) / Math.Max(Math.Abs(theirs[k]), 1e-6);
                    if (err > worst[names[k]].Err)
                        worst[names[k]] = (err, $"T={t:G6} K, p={p:G6} Pa");
                }

                eos.IsothermResidualDelta(tau, delta, out double value, out double dDelta, out double dDelta2);
                foreach (var (a, b) in new[] { (value, residual.Value), (dDelta, residual.dDelta), (dDelta2, residual.dDelta2) })
                    worstIsotherm = Math.Max(worstIsotherm, Math.Abs(a - b) / Math.Max(Math.Abs(b), 1e-3));
            }
        }

        TestContext.WriteLine($"{fluid}: {states} states; isotherm path vs full {worstIsotherm:E1}");
        foreach (string n in names)
            TestContext.WriteLine($"  {n,-18} max rel dev {worst[n].Err:E1} at {worst[n].At}");

        // A wrong mapping (sign, convention, a missing term) shows up as 1e-3 or more. What is left is rounding: up to 1e-10
        // of the second derivatives where they are a remainder of larger terms (n-pentane's alphar_deltadelta in the dilute
        // gas; CO2's Gaussian terms cancel each other by four orders of magnitude)
        Assert.IsTrue(states > 50, $"{fluid}: only {states} states");
        foreach (string n in names)
        {
            bool second = n.EndsWith("tautau") || n.EndsWith("deltadelta") || n.EndsWith("deltatau");
            Assert.IsTrue(worst[n].Err < (second ? 1e-9 : 1e-10), $"{fluid} {n}: {worst[n].Err:E2} at {worst[n].At}");
        }
        Assert.IsTrue(worstIsotherm < 1e-10, $"{fluid} isotherm path: {worstIsotherm:E2}");
    }

    // The generic melting line (Simon, polynomial_in_Tr, polynomial_in_Theta; one or more segments) against CoolProp's
    // melting_line, both ways, over each line's whole range
    [DataTestMethod]
    [DynamicData(nameof(FluidsWithAMeltingLine), DynamicDataSourceType.Method)]
    public void MeltingLine_MatchesCoolProp(string fluid)
    {
        CoolPropEosJson eos;
        try
        {
            eos = CoolPropEosJson.Build(CoolPropAbstractState.FluidJson(fluid));
        }
        catch (NotSupportedException e)
        {
            Assert.Inconclusive($"{fluid}: {e.Message} is not covered by the generic term classes");
            return;
        }
        if (eos.Melting is not MeltingLine melting)
        {
            Assert.Inconclusive($"{fluid} has no melting line");
            return;
        }

        using var coolProp = new CoolPropAbstractState(fluid);
        double tMin = melting.TemperatureMin.Kelvin, tMax = melting.TemperatureMax.Kelvin;
        double worstP = 0, worstT = 0;
        int compared = 0;
        foreach (double t in Enumerable.Range(0, 50).Select(i => Math.Min(tMin, tMax) + i * Math.Abs(tMax - tMin) / 49))
        {
            double expectedP = coolProp.MeltingPressure(t);
            double p = melting.MeltingPressure(Temperature.FromKelvin(t)).Pascal;
            worstP = Math.Max(worstP, Math.Abs(p / expectedP - 1));

            // T(p) back, where CoolProp inverts it (it answers 0 where it fails)
            double expectedT = coolProp.MeltingTemperature(p);
            if (expectedT > 0)
            {
                compared++;
                worstT = Math.Max(worstT, Math.Abs(melting.MeltingTemperature(Pressure.FromPascal(p)).Kelvin / expectedT - 1));
            }
        }
        TestContext.WriteLine($"{fluid}: p(T) {worstP:E1}, T(p) {worstT:E1} over {compared} inversions");
        Assert.IsTrue(worstP < 1e-13, $"{fluid} p(T): {worstP:E2}");
        Assert.IsTrue(compared > 40, $"{fluid}: CoolProp inverted only {compared} of 50");
        Assert.IsTrue(worstT < 1e-10, $"{fluid} T(p): {worstT:E2}");
    }
}
