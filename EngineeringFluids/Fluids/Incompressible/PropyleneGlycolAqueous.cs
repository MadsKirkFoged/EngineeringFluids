using EngineeringUnits.Fast;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Propylene glycol - water (CoolProp's INCOMP::MPG, Melinder 2010) at a fixed mass fraction of propylene glycol,
/// 0 to 60 %, from its freezing point to 100 °C. See <see cref="IncompressibleBrine"/> for the state and its properties.
/// </summary>
/// <example><code>
/// var brine = new PropyleneGlycolAqueous(0.30);   // 30 % by mass (SharpFluids: SetFraction(30))
/// brine.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(-5));
/// </code></example>
public sealed class PropyleneGlycolAqueous : IncompressibleBrine
{
    /// <summary>A brine of <paramref name="massFraction"/> kg propylene glycol per kg solution (0.3 is 30 %)</summary>
    public PropyleneGlycolAqueous(double massFraction) : base(IncompressibleBrineData.PropyleneGlycol, massFraction)
    {
    }

    /// <summary>A brine of <paramref name="massFraction"/> propylene glycol by mass (e.g. <c>Ratio.FromPercent(30)</c>)</summary>
    public PropyleneGlycolAqueous(Ratio massFraction) : this(massFraction.DecimalFraction)
    {
    }
}
