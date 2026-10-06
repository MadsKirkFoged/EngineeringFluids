using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;

namespace TestProject;

// Defects the review of the merged fluids found, all within microkelvins of a critical point or in the gap between a
// fluid's stated Tc and its EOS's own critical point.
[TestClass]
public class NearCriticalRegressionTests
{
    // SolveAtT's narrow-dome polish averaged its last iterates - and ~1 microK below Tc Newton could step onto the trivial
    // root rhoL = rhoV meanwhile, where both residuals vanish: the mean was then a factor of up to 27 off the dome. A
    // result there must be on the dome (throwing is fine: the flashes then treat the state as single-phase).
    [DataTestMethod]
    [DataRow("Ammonia", 405.55999898268163)]
    [DataRow("Ammonia", 405.5599998045461)]
    [DataRow("Ammonia", 405.5599996197668)]
    [DataRow("Water", 647.0959989413267)]
    [DataRow("CarbonDioxide", 304.1281998982742)]
    [DataRow("NButane", 425.12499968233374)]
    public void SolveAtT_MicrokelvinsBelowTc_IsOnTheDomeOrThrows(string fluid, double T)
    {
        Pressure expected, actual;
        try
        {
            switch (fluid)
            {
                case "Ammonia": actual = new Ammonia().SolveAtT(Temperature.FromKelvin(T)).Psat; expected = AmmoniaModel.SaturationPressure(Temperature.FromKelvin(T)); break;
                case "Water": actual = new Water().SolveAtT(Temperature.FromKelvin(T)).Psat; expected = WaterModel.SaturationPressure(Temperature.FromKelvin(T)); break;
                case "CarbonDioxide": actual = new CarbonDioxide().SolveAtT(Temperature.FromKelvin(T)).Psat; expected = CarbonDioxideModel.SaturationPressure(Temperature.FromKelvin(T)); break;
                default: actual = new NButane().SolveAtT(Temperature.FromKelvin(T)).Psat; expected = NButaneModel.SaturationPressure(Temperature.FromKelvin(T)); break;
            }
        }
        catch (InvalidOperationException)
        {
            return;
        }
        Assert.AreEqual(1.0, actual.Pascal / expected.Pascal, 1e-6, $"{fluid} at {T} K");
    }

    // Propane's and R134a's EOS critical points lie above the Tc CoolProp 6.4 stated, so the EOS's saturation pressure at
    // that Tc was below the stated Pc: the saturation helpers used to throw in between, and there gave the dome's end.
    // With CoolProp 8's constants - the critical point located on the EOS - just below Pc is just below the dome's end.
    [TestMethod]
    public void GetSatTemperature_JustBelowPc_DoesNotThrow()
    {
        foreach (IEngineeringFluid fluid in new IEngineeringFluid[] { new NPropane(), new R134a() })
        {
            Pressure p = fluid.CriticalPressure * (1 - 2e-6);
            Temperature t = fluid.GetSatTemperature(p);
            Assert.IsTrue(t < fluid.CriticalTemperature && t > fluid.CriticalTemperature - Temperature.FromKelvin(1e-3), $"{fluid.GetType().Name}: {t.Kelvin} K");
            Assert.AreEqual(p.Pascal, fluid.GetSatPressure(t).Pascal, 1e-8 * p.Pascal, fluid.GetType().Name);
            fluid.UpdatePXExact(p, 0.5);
            Assert.AreEqual(0.5, fluid.Quality, fluid.GetType().Name);
        }
    }

    // Isobutane's EOS dome ends at 407.81 K (CoolProp 8's Tc), below the Tc of 407.817 K CoolProp 6.4 stated: from there up
    // its isotherms have no loop, and UpdatePT just above Pc failed to bracket a density there.
    [TestMethod]
    public void IsoButane_UpdatePT_BetweenTheEndOfTheDomeAndTheStatedTc()
    {
        var isobutane = new IsoButane();
        isobutane.UpdatePT(Pressure.FromPascal(3629362.9), Temperature.FromKelvin(407.814));
        Assert.IsTrue(isobutane.Density.KilogramPerCubicMeter > 150 && isobutane.Density.KilogramPerCubicMeter < 300);
        Assert.AreEqual(3629362.9, isobutane.Pressure.Pascal, 1e-3);
    }
}
