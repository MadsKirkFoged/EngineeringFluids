using EngineeringUnits.Fast;
using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using static EngineeringFluids.Helmholtz.Phase;

namespace EngineeringFluids.Fluids;

/// <summary>
/// A fluid state of any fluid - the non-generic face of <see cref="HelmholtzFluid{TModel}"/>, for code that picks the
/// fluid at runtime (e.g. by name, see <see cref="EngineeringFluid.Create"/>). Code that knows its fluid should use the
/// concrete class (<see cref="Ammonia"/>, <see cref="Water"/>, ...): its calls are direct, these go through the interface.
/// </summary>
public interface IEngineeringFluid
{
    // State
    Temperature Temperature { get; set; }
    Density Density { get; set; }
    Pressure Pressure { get; }
    Enthalpy Enthalpy { get; }
    SpecificEntropy Entropy { get; }
    SpecificEnergy InternalEnergy { get; }
    double Quality { get; }
    Phases Phase { get; }

    // Thermodynamic and transport properties
    SpecificHeatCapacity Cp { get; }
    SpecificHeatCapacity Cv { get; }
    Speed SoundSpeed { get; }
    DynamicViscosity DynamicViscosity { get; }
    ThermalConductivity Conductivity { get; }
    double Prandtl { get; }
    ForcePerLength SurfaceTension { get; }
    double Compressibility { get; }
    Molarity Rhomolar { get; }
    MolarEnergy MolarInternalEnergy { get; }
    MolarEnergy Gibbsmolar { get; }
    double FugacityCoefficient { get; }
    Pressure Fugacity { get; }

    // Helmholtz energy
    double Tau { get; }
    double Delta { get; }
    double Alpha0 { get; }
    double AlphaR { get; }
    double Alpha0_dTau { get; }
    double AlphaR_dDelta { get; }
    double AlphaR_dTau { get; }

    // Saturation
    Temperature Tsat { get; }
    Density GasDensity { get; }
    Density LiquidDensity { get; }
    Temperature GetSatTemperature(Pressure pressure);
    Pressure GetSatPressure(Temperature temperature);

    // Constants and limits
    MolarMass MolarMass { get; }
    Temperature CriticalTemperature { get; }
    Pressure CriticalPressure { get; }
    Temperature LimitTemperatureMin { get; }
    Temperature LimitTemperatureMax { get; }
    Pressure LimitPressureMin { get; }
    Pressure LimitPressureMax { get; }
    Temperature T_freeze { get; }

    // Updates
    void UpdatePT(Pressure pressure, Temperature temperature);
    void UpdatePT(Pressure pressure, Temperature temperature, Phases phaseHint);
    void UpdatePH(Pressure pressure, Enthalpy enthalpy);
    void UpdatePHExact(Pressure pressure, Enthalpy enthalpy);
    void UpdatePS(Pressure pressure, SpecificEntropy entropy);
    void UpdatePSExact(Pressure pressure, SpecificEntropy entropy);
    void UpdatePX(Pressure pressure, double quality);
    void UpdatePXExact(Pressure pressure, double quality);
    void UpdateTX(Temperature temperature, double quality);
    void UpdateXT(double quality, Temperature temperature);
    void UpdateTXExact(Temperature temperature, double quality);
    void UpdateXTExact(double quality, Temperature temperature);
    void UpdateTS(Temperature temperature, SpecificEntropy entropy);
    void UpdateHS(Enthalpy enthalpy, SpecificEntropy entropy);
    void UpdateDT(Density density, Temperature temperature);
    void UpdateDP(Density density, Pressure pressure);
    void UpdateDH(Density density, Enthalpy enthalpy);
    void UpdateDS(Density density, SpecificEntropy entropy);
}

/// <summary>Creates fluids by name, for code that picks the fluid at runtime (brines: EngineeringFluid.Brines.cs).</summary>
public static partial class EngineeringFluid
{
    /// <summary>
    /// A new state of the fluid called <paramref name="name"/>: CoolProp's name for it or a common alias, ignoring case
    /// (e.g. "Ammonia", "R717", "NH3", "Water", "H2O"), or a brine with its mass fraction the way CoolProp writes it
    /// ("INCOMP::MPG[0.3]", "MPG-30%"; see <see cref="TryCreateBrine"/>). False when this library does not have that fluid.
    /// </summary>
    public static bool TryCreate(string? name, [NotNullWhen(true)] out IEngineeringFluid? fluid)
    {
        fluid = name?.Trim().ToUpperInvariant() switch
        {
            "AMMONIA" or "R717" or "NH3" => new Ammonia(),
            "WATER" or "R718" or "H2O" => new Water(),
            "CARBONDIOXIDE" or "R744" or "CO2" => new CarbonDioxide(),
            "N-BUTANE" or "NBUTANE" or "BUTANE" or "R600" or "NC4H10" or "N-C4H10" => new NButane(),
            "R134A" => new R134a(),
            "N-PROPANE" or "PROPANE" or "R290" or "C3H8" or "NC3H8" or "N-C3H8" => new NPropane(),
            "ISOBUTANE" or "R600A" or "ISOBUTAN" => new IsoButane(),
            "ETHANE" or "R170" or "N-C2H6" => new Ethane(),
            "N-PENTANE" or "NPENTANE" or "PENTANE" or "R601" or "NC5H12" or "N-C5H12" => new NPentane(),
            "ETHYLENE" or "R1150" => new Ethylene(),
            _ => null,
        };
        fluid ??= BrineFromName(name); // "INCOMP::MPG[0.3]", "MPG-30%" (EngineeringFluid.Brines.cs)
        return fluid is not null;
    }

    /// <summary>A new state of the fluid called <paramref name="name"/> (see <see cref="TryCreate"/>)</summary>
    public static IEngineeringFluid Create(string name)
        => TryCreate(name, out IEngineeringFluid? fluid)
            ? fluid
            : throw new ArgumentException($"EngineeringFluids has no fluid called '{name}'. Available: {string.Join(", ", Names)}; brines, with a mass fraction: {string.Join(", ", BrineNames)} (\"MPG[0.3]\", or CreateBrine(\"MPG\", 0.3)).", nameof(name));

    /// <summary>Whether <see cref="TryCreate"/> knows <paramref name="name"/></summary>
    public static bool IsSupported(string? name) => TryCreate(name, out _);

    /// <summary>The names <see cref="TryCreate"/> accepts (CoolProp's name first for each fluid)</summary>
    public static IReadOnlyList<string> Names { get; } = new[] { "Ammonia", "R717", "NH3", "Water", "R718", "H2O", "CarbonDioxide", "R744", "CO2", "n-Butane", "nButane", "Butane", "R600", "NC4H10", "n-C4H10", "R134a", "n-Propane", "Propane", "R290", "C3H8", "NC3H8", "n-C3H8", "IsoButane", "R600a", "ISOBUTAN", "Ethane", "R170", "n-C2H6", "n-Pentane", "nPentane", "Pentane", "R601", "NC5H12", "n-C5H12", "Ethylene", "R1150" };
}
