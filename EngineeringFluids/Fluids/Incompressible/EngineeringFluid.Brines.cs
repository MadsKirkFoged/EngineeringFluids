using System;
using System.Collections.Generic;
using System.Diagnostics.CodeAnalysis;
using System.Globalization;

namespace EngineeringFluids.Fluids;

// The brines by name. A brine is a fluid only together with its mass fraction, so its name alone ("MPG") does not
// create one: give the fraction as an argument - TryCreateBrine("MPG", 0.3, out fluid) - or in the name the way CoolProp
// writes it: "INCOMP::MPG[0.3]" or "INCOMP::MPG-30%" (the "INCOMP::" is optional).
public static partial class EngineeringFluid
{
    /// <summary>The brines <see cref="TryCreateBrine"/> accepts (CoolProp's INCOMP names; "INCOMP::MPG" works too)</summary>
    public static IReadOnlyList<string> BrineNames { get; } = new[] { "MPG", "MEG", "MPG2" };

    /// <summary>
    /// A new state of the brine called <paramref name="name"/> at <paramref name="massFraction"/> kg solute per kg
    /// solution (0.3 is 30 % - SharpFluids' SetFraction(30)): "MPG" (propylene glycol - water), "MEG" (ethylene
    /// glycol - water) or "MPG2" (propylene glycol - water, another fit), optionally as "INCOMP::MPG", ignoring case.
    /// False when <paramref name="name"/> is not a brine of this library (pure fluids take no fraction: use
    /// <see cref="TryCreate"/>).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The mass fraction is outside the brine's data (MPG and MEG: 0 to 0.6, MPG2: 0.15 to 0.57)</exception>
    public static bool TryCreateBrine(string? name, double massFraction, [NotNullWhen(true)] out IEngineeringFluid? fluid)
    {
        fluid = BrineKey(name) switch
        {
            "MPG" => new PropyleneGlycolAqueous(massFraction),
            "MEG" => new EthyleneGlycolAqueous(massFraction),
            "MPG2" => new MelinderPropyleneGlycolAqueous(massFraction),
            _ => null,
        };
        return fluid is not null;
    }

    /// <summary>A new state of the brine called <paramref name="name"/> at <paramref name="massFraction"/> (see <see cref="TryCreateBrine"/>)</summary>
    public static IEngineeringFluid CreateBrine(string name, double massFraction)
        => TryCreateBrine(name, massFraction, out IEngineeringFluid? fluid)
            ? fluid
            : throw new ArgumentException($"EngineeringFluids has no brine called '{name}'. Available: {string.Join(", ", BrineNames)}.", nameof(name));

    // "MPG", "incomp::mpg" -> "MPG"; null when it is not a brine name
    private static string? BrineKey(string? name)
    {
        string? key = name?.Trim().ToUpperInvariant();
        if (key is not null && key.StartsWith("INCOMP::", StringComparison.Ordinal))
            key = key["INCOMP::".Length..];
        return key is "MPG" or "MEG" or "MPG2" ? key : null;
    }

    // A brine named with its fraction, the way CoolProp writes it: "MPG[0.3]" or "MPG-30%", optionally "INCOMP::"-prefixed.
    // Null when the name is not of that form (an invalid fraction still throws, as in TryCreateBrine).
    private static IEngineeringFluid? BrineFromName(string? name)
    {
        string? s = name?.Trim();
        if (string.IsNullOrEmpty(s))
            return null;

        string brine;
        double massFraction;
        if (s.EndsWith(']'))
        {
            int open = s.LastIndexOf('[');
            if (open < 0 || !double.TryParse(s.AsSpan(open + 1, s.Length - open - 2), NumberStyles.Float, CultureInfo.InvariantCulture, out massFraction))
                return null;
            brine = s[..open];
        }
        else if (s.EndsWith('%'))
        {
            int dash = s.LastIndexOf('-');
            if (dash < 0 || !double.TryParse(s.AsSpan(dash + 1, s.Length - dash - 2), NumberStyles.Float, CultureInfo.InvariantCulture, out double percent))
                return null;
            brine = s[..dash];
            massFraction = percent / 100;
        }
        else
            return null;

        return TryCreateBrine(brine, massFraction, out IEngineeringFluid? fluid) ? fluid : null;
    }
}
