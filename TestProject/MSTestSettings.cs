[assembly: Parallelize(Scope = ExecutionScope.MethodLevel)]

namespace TestProject;

[TestClass]
public static class AssemblySetup
{
    // CoolProp loads its fluid library on first use without a lock, and two tests reaching it first at the same time
    // crash the test host. One update per fluid the tests use, before any test runs, does the loading single-threaded.
    [AssemblyInitialize]
    public static void WarmUpCoolProp(TestContext _)
    {
        foreach (var fluid in new[] { SharpFluids.FluidList.Ammonia, SharpFluids.FluidList.Water })
            new SharpFluids.Fluid(fluid).UpdatePT(EngineeringUnits.Pressure.FromBar(1), EngineeringUnits.Temperature.FromKelvins(400));
    }
}
