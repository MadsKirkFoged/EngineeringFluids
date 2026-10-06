using Microsoft.VisualStudio.TestTools.UnitTesting;
using System.Runtime.InteropServices;

namespace TestProject;

// CoolProp loads its whole fluid library on the first call. Tests run in parallel (MSTestSettings.cs), and when two
// threads make that first call at once the library is loaded twice ("Cannot load fluid [Acetone] because it is already
// in library") and the native code crashes with an access violation. One call before any test runs avoids the race.
[TestClass]
public static class CoolPropLibrary
{
    [DllImport("CoolProp64", EntryPoint = "CSharp_PropsSI")]
    private static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);

    [AssemblyInitialize]
    public static void Load(TestContext _)
    {
        PropsSI("P", "T", 300, "Q", 0, "Water");

        // SharpFluids (3.0.518 on) sends Ammonia's EngineeringUnits.Fast updates to EngineeringFluids itself: the tests
        // use SharpFluids as the CoolProp oracle, so it must stay on CoolProp
        SharpFluids.Fluid.UseEngineeringFluidsForAmmonia = false;
    }
}
