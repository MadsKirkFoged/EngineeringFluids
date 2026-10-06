using EngineeringUnits.Fast;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Ethylene glycol - water (CoolProp's INCOMP::MEG, Melinder 2010) at a fixed mass fraction of ethylene glycol,
/// 0 to 60 %, from its freezing point to 100 °C. See <see cref="IncompressibleBrine"/> for the state and its properties.
/// </summary>
/// <example><code>
/// var brine = new EthyleneGlycolAqueous(0.30);   // 30 % by mass (SharpFluids: SetFraction(30))
/// brine.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(-5));
/// </code></example>
public sealed class EthyleneGlycolAqueous : IncompressibleBrine
{
    /// <summary>A brine of <paramref name="massFraction"/> kg ethylene glycol per kg solution (0.3 is 30 %)</summary>
    public EthyleneGlycolAqueous(double massFraction) : base(IncompressibleBrineData.EthyleneGlycol, massFraction)
    {
    }

    /// <summary>A brine of <paramref name="massFraction"/> ethylene glycol by mass (e.g. <c>Ratio.FromPercent(30)</c>)</summary>
    public EthyleneGlycolAqueous(Ratio massFraction) : this(massFraction.DecimalFraction)
    {
    }
}
