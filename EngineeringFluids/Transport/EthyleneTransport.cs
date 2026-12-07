using EngineeringUnits.Fast;

namespace EngineeringFluids.Transport;

/// <summary>
/// Ethylene: CoolProp 8.0.0's fluid file has no TRANSPORT block - CoolProp has no viscosity or thermal conductivity
/// for it - only ANCILLARIES.surface_tension (Mulero-JPCRD-2012).
/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.
/// </summary>
public static class EthyleneTransport
{
    /// <summary>Mulero-JPCRD-2012</summary>
    public static readonly SurfaceTensionCorrelation SurfaceTension = new(
        a: [0.0477],
        n: [1.17],
        Tc: Temperature.FromKelvin(282.35));
}
