using EngineeringUnits.Fast;
using static EngineeringFluids.Helmholtz.Phase;

namespace EngineeringFluids.Fluids;

// The state updates. Each one is a flash solved in the generic solvers (the internal Flash class, one file per
// input pair under Helmholtz/Solvers); these instance methods are the public entry points, so the same calls work on a
// concrete fluid (Ammonia, Water, ...) and through IEngineeringFluid.
public partial class HelmholtzFluid<TModel>
{
    /// <summary>Single-phase state from pressure and temperature</summary>
    public void UpdatePT(Pressure pressure, Temperature temperature) => Flash.UpdatePT(this, pressure, temperature);

    /// <summary>Single-phase state from pressure and temperature on the branch <paramref name="phaseHint"/> (Liquid or Gas)</summary>
    public void UpdatePT(Pressure pressure, Temperature temperature, Phases phaseHint) => Flash.UpdatePT(this, pressure, temperature, phaseHint);

    /// <summary>Pressure and enthalpy; the two-phase part read from the ancillary fits</summary>
    public void UpdatePH(Pressure pressure, Enthalpy enthalpy) => Flash.UpdatePH(this, pressure, enthalpy);

    /// <summary>Pressure and enthalpy; the two-phase part solved against the EOS (CoolProp-compatible)</summary>
    public void UpdatePHExact(Pressure pressure, Enthalpy enthalpy) => Flash.UpdatePHExact(this, pressure, enthalpy);

    /// <summary>Pressure and entropy; the two-phase part read from the ancillary fits</summary>
    public void UpdatePS(Pressure pressure, SpecificEntropy entropy) => Flash.UpdatePS(this, pressure, entropy);

    /// <summary>Pressure and entropy; the two-phase part solved against the EOS (CoolProp-compatible)</summary>
    public void UpdatePSExact(Pressure pressure, SpecificEntropy entropy) => Flash.UpdatePSExact(this, pressure, entropy);

    /// <summary>Pressure and vapor quality, from the ancillary fits</summary>
    public void UpdatePX(Pressure pressure, double quality) => Flash.UpdatePX(this, pressure, quality);

    /// <summary>Pressure and vapor quality, solved against the EOS (CoolProp-compatible)</summary>
    public void UpdatePXExact(Pressure pressure, double quality) => Flash.UpdatePXExact(this, pressure, quality);

    /// <summary>Temperature and vapor quality, from the ancillary fits</summary>
    public void UpdateTX(Temperature temperature, double quality) => Flash.UpdateTX(this, temperature, quality);

    /// <summary>Vapor quality and temperature, from the ancillary fits</summary>
    public void UpdateXT(double quality, Temperature temperature) => Flash.UpdateTX(this, temperature, quality);

    /// <summary>Temperature and vapor quality, solved against the EOS (CoolProp-compatible)</summary>
    public void UpdateTXExact(Temperature temperature, double quality) => Flash.UpdateTXExact(this, temperature, quality);

    /// <summary>Vapor quality and temperature, solved against the EOS (CoolProp-compatible)</summary>
    public void UpdateXTExact(double quality, Temperature temperature) => Flash.UpdateTXExact(this, temperature, quality);

    /// <summary>Temperature and entropy</summary>
    public void UpdateTS(Temperature temperature, SpecificEntropy entropy) => Flash.UpdateTS(this, temperature, entropy);

    /// <summary>Enthalpy and entropy</summary>
    public void UpdateHS(Enthalpy enthalpy, SpecificEntropy entropy) => Flash.UpdateHS(this, enthalpy, entropy);

    /// <summary>Density and temperature</summary>
    public void UpdateDT(Density density, Temperature temperature) => Flash.UpdateDT(this, density, temperature);

    /// <summary>Density and pressure</summary>
    public void UpdateDP(Density density, Pressure pressure) => Flash.UpdateDP(this, density, pressure);

    /// <summary>Density and enthalpy</summary>
    public void UpdateDH(Density density, Enthalpy enthalpy) => Flash.UpdateDH(this, density, enthalpy);

    /// <summary>Density and entropy</summary>
    public void UpdateDS(Density density, SpecificEntropy entropy) => Flash.UpdateDS(this, density, entropy);
}
