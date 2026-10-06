using EngineeringUnits.Fast;

namespace EngineeringFluids.Fluids;

/// <summary>
/// Propylene glycol - water (CoolProp's INCOMP::MPG2, Melinder 2010 as fitted by Skovrup 2013) at a fixed mass fraction
/// of propylene glycol, 15 to 57 %, from its freezing point (or -45 °C) to 40 °C: another fit of the same data as
/// <see cref="PropyleneGlycolAqueous"/> (MPG), and not quite the same values. SharpFluids' MixMelinderPropyleneGlycol,
/// COMP2.PlantSolver's "EOL Glycol (Internal)". See <see cref="IncompressibleBrine"/> for the state and its properties.
/// </summary>
/// <example><code>
/// var brine = new MelinderPropyleneGlycolAqueous(0.35);   // 35 % by mass (SharpFluids: SetFraction(35))
/// brine.UpdatePT(Pressure.FromBar(2), Temperature.FromDegreeCelsius(-10));
/// </code></example>
public sealed class MelinderPropyleneGlycolAqueous : IncompressibleBrine
{
    /// <summary>A brine of <paramref name="massFraction"/> kg propylene glycol per kg solution (0.35 is 35 %)</summary>
    public MelinderPropyleneGlycolAqueous(double massFraction) : base(IncompressibleBrineData.MelinderPropyleneGlycol, massFraction)
    {
    }

    /// <summary>A brine of <paramref name="massFraction"/> propylene glycol by mass (e.g. <c>Ratio.FromPercent(35)</c>)</summary>
    public MelinderPropyleneGlycolAqueous(Ratio massFraction) : this(massFraction.DecimalFraction)
    {
    }
}
