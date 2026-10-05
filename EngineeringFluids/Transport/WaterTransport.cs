using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

// STUBS - to be implemented (one file per class: WaterViscosity.cs, WaterThermalConductivity.cs, WaterSurfaceTension.cs)
public static class WaterViscosity
{
    public static DynamicViscosity Viscosity(HelmholtzFluid<WaterModel> state) => throw new NotImplementedException();
}

public static class WaterThermalConductivity
{
    public static ThermalConductivity Conductivity(HelmholtzFluid<WaterModel> state) => throw new NotImplementedException();
}

public static class WaterSurfaceTension
{
    public static ForcePerLength SurfaceTension(Temperature t) => throw new NotImplementedException();
}
