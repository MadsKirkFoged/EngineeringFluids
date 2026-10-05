using BenchmarkDotNet.Attributes;
using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using SharpFluids;

namespace Benchmark;

// Water the way PlantSolver uses it - the secondary fluid of a heat exchanger: liquid UpdatePT and UpdatePH, then the
// properties a heat-transfer calculation reads. Same three-way comparison as Benchy (SharpFluids, CoolProp directly,
// EngineeringFluids). Run with: dotnet run -c Release --project Measurements -- --filter *WaterBenchy*
[Config(typeof(ShortRunFastUnitsConfig))]
[MemoryDiagnoser]
public class WaterBenchy
{
    private const double P = 300000;     // Pa, 3 bar
    private const double T = 288.15;     // K, 15 C
    private const double H = 63000;      // J/kg, ~15 C liquid at 3 bar

    private static readonly Fluid SharpFluid = new Fluid(FluidList.Water);
    private static readonly AbstractState CoolPropState = AbstractState.factory("HEOS", "Water");
    private static readonly Water EngineeringFluid = new Water();

    [Benchmark]
    public void SharpFluidUpdatePT() => SharpFluid.UpdatePT(EngineeringUnits.Pressure.FromPascal(P), EngineeringUnits.Temperature.FromKelvins(T));

    [Benchmark]
    public void CoolPropDirectUpdatePT() => CoolPropState.update(input_pairs.PT_INPUTS, P, T);

    [Benchmark]
    public void EngineeringUpdatePT() => EngineeringFluid.UpdatePT(Pressure.FromPascal(P), Temperature.FromKelvin(T));

    [Benchmark]
    public double CoolPropDirectUpdatePTAndProperties()
    {
        CoolPropState.update(input_pairs.PT_INPUTS, P, T);
        return CoolPropState.rhomass().SI + CoolPropState.hmass().SI + CoolPropState.cpmass().SI + CoolPropState.viscosity().SI + CoolPropState.conductivity().SI;
    }

    [Benchmark]
    public double EngineeringUpdatePTAndProperties()
    {
        EngineeringFluid.UpdatePT(Pressure.FromPascal(P), Temperature.FromKelvin(T));
        return EngineeringFluid.Density.KilogramPerCubicMeter + EngineeringFluid.Enthalpy.JoulePerKilogram + EngineeringFluid.Cp.JoulePerKilogramKelvin
               + EngineeringFluid.DynamicViscosity.PascalSecond + EngineeringFluid.Conductivity.WattPerMeterKelvin;
    }

    [Benchmark]
    public void CoolPropDirectUpdatePH() => CoolPropState.update(input_pairs.HmassP_INPUTS, H, P);

    [Benchmark]
    public void EngineeringUpdatePH() => EngineeringFluid.UpdatePH(Pressure.FromPascal(P), Enthalpy.FromJoulePerKilogram(H));
}
