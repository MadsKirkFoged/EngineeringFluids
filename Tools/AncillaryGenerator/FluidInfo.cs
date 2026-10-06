using EngineeringFluids.Fluids;

namespace AncillaryGenerator;

/// <summary>
/// The constants of one fluid that the generator needs, in SI units, read from its model. Prefix names the emitted
/// classes (<c>AmmoniaModel</c> gives <c>AmmoniaSaturationPressure</c>, ...) and, lower-cased, the fluid on the command line.
/// </summary>
internal sealed record FluidInfo(
    string Prefix,
    double Tc,          // K, the critical temperature the dome closes at (the model's Critical point, or the EOS's own
                        // where that is lower - see DomeTracer.AtEosCriticalPoint)
    double Ttriple,     // K, where the tables start
    double RhoC,        // mol/m3, critical density (the model's, or the EOS's with Tc)
    double ReducingT,   // K, tau = ReducingT / T
    double ReducingRho, // mol/m3, delta = rho / ReducingRho
    double R,           // J/(mol K)
    double TripleRhoL,  // mol/m3, the model's tabulated triple-point densities (only a Newton start)
    double TripleRhoV)
{
    /// <summary>The model's own critical temperature (CoolProp's), which Tc can lie below</summary>
    public required double ModelTc { get; init; }

    public string Name => Prefix.ToLowerInvariant();

    // The same constants and arithmetic as the emitted <Prefix>Ancillary class, so the generator sees the bits the
    // runtime sees
    public double InvTc => 1 / Tc;
    public double ThetaMax => 1 - Ttriple / Tc;

    public double Theta(double t)
    {
        double theta = Math.FusedMultiplyAdd(-t, InvTc, 1.0);
        return theta < 0 ? 0 : theta > ThetaMax ? ThetaMax : theta;
    }

    public static FluidInfo Of<TModel>() where TModel : struct, IHelmholtzModel<TModel>
    {
        string name = typeof(TModel).Name;
        string prefix = name.EndsWith("Model", StringComparison.Ordinal) ? name[..^"Model".Length] : name;
        return new FluidInfo(
            prefix,
            TModel.Critical.Temperature.SI,
            TModel.TripleLiquid.Temperature.SI,
            TModel.Critical.MolarDensity.SI,
            TModel.ReducingTemperature.SI,
            TModel.ReducingMolarDensity.SI,
            TModel.GasConstant.SI,
            TModel.TripleLiquid.MolarDensity.SI,
            TModel.TripleVapor.MolarDensity.SI)
        {
            ModelTc = TModel.Critical.Temperature.SI,
        };
    }
}
