using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;

namespace TestProject;

// Defects found by reviewing the Water work, each pinned with the CoolProp answer (6.4.2dev, SharpFluids 3.0.510; the
// same to 1e-14 in CoolProp 8.0.0, SharpFluids 3.0.518).
[TestClass]
public class WaterRegressionTests
{
    // Supercooled liquid: above the melting line but below the triple-point temperature (and any cold liquid above Pc).
    // UpdatePT used to start its density solve inside IAPWS-95's unstable loop there and fail to bracket. (At 1 GPa the
    // melting line - ice VI - is at 301.1 K: the liquid there is from CoolProp 8, whose PT flash rejects anything colder.)
    [DataTestMethod]
    [DataRow(1e5, 273.152, 999.842546855367)]
    [DataRow(1e6, 273.1, 1000.29658375825)]
    [DataRow(1e7, 272.5, 1004.79774264594)]
    [DataRow(2.2e7, 272.0, 1010.70757184053)]
    [DataRow(1e8, 265.0, 1046.77575926447)]
    [DataRow(3e8, 255.0, 1119.29925677558)]
    [DataRow(1e9, 302.0, 1236.48428893845)]
    public void UpdatePT_SupercooledLiquid_MatchesCoolProp(double p, double t, double rho)
    {
        var water = new Water();
        water.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
        Assert.AreEqual(rho, water.Density.KilogramPerCubicMeter, 1e-8 * rho);
    }

    // Below the melting line above Pc - ice III to VI - CoolProp 8 rejects liquid states (6.4 checked the line only up to
    // Pc), and so does Water: at 1 GPa the liquid ends at 301.1 K
    [DataTestMethod]
    [DataRow(1e9, 260.0)]
    [DataRow(1e9, 300.0)]
    [DataRow(2.1e8, 250.0)]
    [DataRow(1e8, 263.0)]
    public void UpdatePT_BelowTheMeltingLineAbovePc_IsRejectedLikeCoolProp(double p, double t)
        => Assert.ThrowsException<InvalidOperationException>(() => new Water().UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t)));

    // A compressed liquid at exactly the triple-point temperature (SharpFluids' LimitTemperatureMin): the DP root is the
    // lower end of the bracket, with a rounding-sized residual of either sign. (Up to 6e8 Pa: above ~6.3e8 Pa 273.16 K is
    // below the melting line.)
    [DataTestMethod]
    [DataRow(2e7)]
    [DataRow(5e7)]
    [DataRow(1e8)]
    [DataRow(3e8)]
    [DataRow(6e8)]
    public void UpdateDP_AtTheTriplePointTemperature_RoundTrips(double p)
    {
        var water = new Water();
        water.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(273.16));
        var back = new Water();
        back.UpdateDP(water.Density, Pressure.FromPascal(p));
        Assert.AreEqual(273.16, back.Temperature.Kelvin, 1e-6);
    }

    // Below the triple-point pressure there is no dome: PH/PS give the vapor (the exact mode used to throw, the fast mode
    // to make up a two-phase state)
    [TestMethod]
    public void UpdatePH_BelowTheTriplePointPressure_IsVapor()
    {
        var fast = new Water();
        fast.UpdatePH(Pressure.FromPascal(500), Enthalpy.FromJoulePerKilogram(2.55e6));
        var exact = new Water();
        exact.UpdatePHExact(Pressure.FromPascal(500), Enthalpy.FromJoulePerKilogram(2.55e6));

        Assert.AreEqual(-1.0, fast.Quality);
        Assert.AreEqual(-1.0, exact.Quality);
        Assert.AreEqual(exact.Temperature.Kelvin, fast.Temperature.Kelvin, 1e-6);
        Assert.AreEqual(500, exact.Pressure.Pascal, 1e-5);
    }
}
