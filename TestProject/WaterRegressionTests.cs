using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;

namespace TestProject;

// Defects found by reviewing the Water work, each pinned with the CoolProp 6.4.2dev (SharpFluids 3.0.510) answer.
[TestClass]
public class WaterRegressionTests
{
    // Supercooled liquid: above the melting line but below the triple-point temperature (and any cold liquid above Pc).
    // UpdatePT used to start its density solve inside IAPWS-95's unstable loop there and fail to bracket.
    [DataTestMethod]
    [DataRow(1e5, 273.152, 999.842546855367)]
    [DataRow(1e6, 273.1, 1000.29658375825)]
    [DataRow(1e7, 272.5, 1004.79774264594)]
    [DataRow(2.2e7, 272.0, 1010.70757184053)]
    [DataRow(1e8, 265.0, 1046.77575926447)]
    [DataRow(3e8, 255.0, 1119.29925677558)]
    [DataRow(1e9, 260.0, 1258.81361832431)]
    public void UpdatePT_SupercooledLiquid_MatchesCoolProp(double p, double t, double rho)
    {
        var water = new Water();
        water.UpdatePT(Pressure.FromPascal(p), Temperature.FromKelvin(t));
        Assert.AreEqual(rho, water.Density.KilogramPerCubicMeter, 1e-8 * rho);
    }

    // A compressed liquid at exactly the triple-point temperature (SharpFluids' LimitTemperatureMin): the DP root is the
    // lower end of the bracket, with a rounding-sized residual of either sign.
    [DataTestMethod]
    [DataRow(2e7)]
    [DataRow(5e7)]
    [DataRow(1e8)]
    [DataRow(3e8)]
    [DataRow(1e9)]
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
