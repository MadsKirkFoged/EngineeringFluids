// Generates an EngineeringFluids fluid - Fluids/<Class>.cs with `public class <Class> : HelmholtzFluid<<Class>Model>` and
// the model struct - from a CoolProp fluid file, so a new fluid's equation of state is transcribed by machine, not by
// hand. A .NET 10 file-based app:
//
//   dotnet run Tools/FluidCodegen.cs -- <directory of CoolProp fluid JSON files> <repository root> <FluidName:Class>...
//   e.g. dotnet run Tools/FluidCodegen.cs -- C:\cpjson . CarbonDioxide:CarbonDioxide n-Butane:NButane
//
// Use the fluid files of the CoolProp version EngineeringFluids matches (6.4.2dev, as SharpFluids 3.0.518 ships it): the
// coefficient texts are copied verbatim, so the C# literals parse to the same doubles CoolProp reads.
//
// What it writes, per fluid:
//  - EngineeringFluids/Fluids/<Class>.cs: the constants as CoolProp reads them (critical point from STATES.critical, the
//    triple point from EOS.STATES.sat_min_liquid/vapor - where CoolProp takes its Tmin and p_triple from -, the reducing
//    state, molar mass, gas constant, T_max and p_max of EOS[0]), the EOS as static readonly instances of the generic
//    term classes (Helmholtz/Terms) with Evaluate and the isotherm path (AtTau/ResidualDelta) in WaterEos's shape, the
//    melting line (MeltingLine), the transport (the <Class>Transport declaration TransportCodegen.cs writes) and the
//    saturation ancillaries (the <Class>* tables Tools/AncillaryGenerator writes). Until those tables exist the
//    ancillaries throw NotImplementedException - which the AncillaryGenerator handles: it traces the dome from the EOS
//    alone - and running this again once they exist wires them in.
//  - The fluid's names (CoolProp's NAME, then its ALIASES without case duplicates) into EngineeringFluid.TryCreate and
//    EngineeringFluid.Names (Fluids/IEngineeringFluid.cs), and the fluid into the AncillaryGenerator's list
//    (Tools/AncillaryGenerator/Program.cs) - each only if it is not there yet.
//
// Adding a fluid, end to end (n-butane as the example):
//   1. dotnet run Tools/TransportCodegen.cs -- <json dir> EngineeringFluids/Transport n-Butane:NButaneTransport
//   2. dotnet run Tools/FluidCodegen.cs -- <json dir> . n-Butane:NButane
//   3. dotnet run -c Release --project Tools/AncillaryGenerator -- nbutane EngineeringFluids/Helmholtz/Ancillary
//   4. dotnet run Tools/FluidCodegen.cs -- <json dir> . n-Butane:NButane      (wires the tables of step 3)
//   5. Tests: a <Class>ParityTests class over FluidParityTests (see CarbonDioxideParityTests), and EOS checks against
//      CoolProp (GenericEosTests checks the term mapping of any CoolProp fluid; CarbonDioxideEosTests is the full set).
//   The AncillaryGenerator's report (step 3) says how closely the tables follow the dome and how far toward Tc the
//   dome could be traced - check it before wiring the tables in.
//
// Terms the generic classes do not cover (GaoB, Lemmon2005, Exponential, associating; the CP0 forms, generalized
// Planck-Einstein, GERG cosh/sinh) stop the generator with an error naming them.
using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;

if (args.Length < 3)
{
    Console.Error.WriteLine("usage: dotnet run Tools/FluidCodegen.cs -- <json dir> <repository root> <FluidName:Class>...");
    return 1;
}

string jsonDir = args[0], root = args[1];
string fluidsDir = Path.Combine(root, "EngineeringFluids", "Fluids");
string ancillaryDir = Path.Combine(root, "EngineeringFluids", "Helmholtz", "Ancillary");
string transportDir = Path.Combine(root, "EngineeringFluids", "Transport");
string registryFile = Path.Combine(fluidsDir, "IEngineeringFluid.cs");
string generatorFile = Path.Combine(root, "Tools", "AncillaryGenerator", "Program.cs");
if (!Directory.Exists(fluidsDir))
{
    Console.Error.WriteLine($"{Path.GetFullPath(fluidsDir)} does not exist: the second argument must be the repository root.");
    return 1;
}

foreach (string spec in args.Skip(2))
{
    string[] parts = spec.Split(':');
    if (parts.Length != 2)
    {
        Console.Error.WriteLine($"'{spec}': expected FluidName:Class");
        return 1;
    }
    string fileName = parts[0], cls = parts[1];
    try
    {
        JsonNode fluidJson = JsonNode.Parse(File.ReadAllText(Path.Combine(jsonDir, fileName + ".json")))!;

        // The critical point as CoolProp reports it, when the dumper wrote it (<fluid>.critical.json): CoolProp 8 locates it
        // on the EOS (its superancillary's Tcrittrue/rhocrittrue and the EOS pressure there) instead of reporting the
        // tabulated STATES.critical - T, p and rhomolar come from there, h and s stay the tabulated ones
        string criticalFile = Path.Combine(jsonDir, fileName + ".critical.json");
        if (File.Exists(criticalFile))
        {
            JsonNode reported = JsonNode.Parse(File.ReadAllText(criticalFile))!;
            JsonNode states = (fluidJson is JsonArray ra ? ra[0]! : fluidJson)["STATES"]!["critical"]!;
            foreach (string key in new[] { "T", "p", "rhomolar" })
                states[key] = reported[key]!.DeepClone();
        }

        var fluid = new FluidFile(fluidJson, fileName, cls);
        bool tables = Ancillary.TableNames(cls).All(t => File.Exists(Path.Combine(ancillaryDir, t + ".cs")));
        var transport = Transport.Read(Path.Combine(transportDir, cls + "Transport.cs"));

        string code = Emitter.Fluid(fluid, tables, transport);
        string target = Path.Combine(fluidsDir, cls + ".cs");
        File.WriteAllText(target, code.Replace("\r\n", "\n").Replace("\n", "\r\n"));
        Console.WriteLine($"wrote {Path.GetFullPath(target)}");
        Console.WriteLine($"  EOS {FluidFile.Str(fluid.Eos, "BibTeX_EOS")}: {fluid.Summary()}");
        Console.WriteLine($"  isotherm buffer: {fluid.IsothermLength()} doubles");
        Console.WriteLine(tables
            ? $"  ancillaries: the {cls}* tables"
            : $"  ancillaries: NOT generated yet - run: dotnet run -c Release --project Tools/AncillaryGenerator -- {cls.ToLowerInvariant()} EngineeringFluids/Helmholtz/Ancillary, then this again");
        Console.WriteLine($"  transport: {transport.Describe(cls)}");
        foreach (string warning in fluid.Warnings)
            Console.WriteLine($"  warning: {warning}");

        Registry.Register(registryFile, fluid, cls);
        Registry.AddToGenerator(generatorFile, cls);
    }
    catch (NotSupportedException e)
    {
        Console.Error.WriteLine($"{fileName}: {e.Message}");
        return 2;
    }
}
return 0;

/// <summary>One CoolProp fluid file (EOS[0]) and the numbers the model needs from it</summary>
internal sealed class FluidFile
{
    public readonly JsonNode Root, Eos;
    public readonly string FileName, Class;
    public readonly List<string> Warnings = new();

    // The terms, merged as CoolProp merges them (several Power or Gaussian blocks append to one GenExp; several
    // Planck-Einstein blocks extend one)
    public readonly JsonObject? Lead, Offset, LogTau, IdealPower;
    public readonly List<JsonObject> PlanckEinstein = new(), Power = new(), Gaussian = new();
    public readonly JsonObject? NonAnalytic;

    public FluidFile(JsonNode root, string fileName, string cls)
    {
        Root = root is JsonArray array ? array[0]! : root;
        Eos = Root["EOS"]![0]!;
        FileName = fileName;
        Class = cls;
        if (Root["EOS"]!.AsArray().Count > 1)
            Warnings.Add($"{Root["EOS"]!.AsArray().Count} EOS in the file; CoolProp uses the first ({Str(Eos, "BibTeX_EOS")}), and so does this");

        foreach (JsonNode? term in Eos["alpha0"]!.AsArray())
        {
            JsonObject t = term!.AsObject();
            switch (Str(t, "type"))
            {
                case "IdealGasHelmholtzLead": Lead = Single(Lead, t); break;
                case "IdealGasHelmholtzEnthalpyEntropyOffset": Offset = Single(Offset, t); break;
                case "IdealGasHelmholtzLogTau": LogTau = Single(LogTau, t); break;
                case "IdealGasHelmholtzPower": IdealPower = Single(IdealPower, t); break;
                case "IdealGasHelmholtzPlanckEinstein": PlanckEinstein.Add(t); break;
                default: throw new NotSupportedException($"alpha0 term {Str(t, "type")} is not covered by the generic term classes");
            }
        }
        foreach (JsonNode? term in Eos["alphar"]!.AsArray())
        {
            JsonObject t = term!.AsObject();
            switch (Str(t, "type"))
            {
                case "ResidualHelmholtzPower": Power.Add(t); break;
                case "ResidualHelmholtzGaussian": Gaussian.Add(t); break;
                case "ResidualHelmholtzNonAnalytic": NonAnalytic = Single(NonAnalytic, t); break;
                default: throw new NotSupportedException($"alphaR term {Str(t, "type")} is not covered by the generic term classes");
            }
        }
        if (Lead is null)
            throw new NotSupportedException("no IdealGasHelmholtzLead term");
        if (Power.Count == 0)
            throw new NotSupportedException("no ResidualHelmholtzPower term");

        // Where CoolProp takes the triple point from (EOS.STATES.sat_min_*) and where it reports it from (STATES.triple_*)
        foreach (var (eosState, fluidState) in new[] { ("sat_min_liquid", "triple_liquid"), ("sat_min_vapor", "triple_vapor") })
        {
            JsonNode a = Eos["STATES"]![eosState]!;
            JsonNode? b = Root["STATES"]?[fluidState];
            if (b is null || b.AsObject().Count == 0 || D(a["T"]) != D(b["T"]) || D(a["p"]) != D(b["p"]) || D(a["rhomolar"]) != D(b["rhomolar"]))
                Warnings.Add($"EOS.STATES.{eosState} differs from STATES.{fluidState}; the model uses the former (CoolProp's Tmin and p_triple)");
        }
    }

    private static JsonObject Single(JsonObject? existing, JsonObject term)
        => existing is null ? term : throw new NotSupportedException($"two {Str(term, "type")} terms (CoolProp refuses that too)");

    public string Name => Str(Root["INFO"]!, "NAME");

    // CoolProp's NAME, then the ALIASES not equal to it or to each other ignoring case (of the spellings of one alias, the
    // first in mixed case - R600a, not R600A - else the first that is not all lower case)
    public List<string> Names()
    {
        var names = new List<string> { Name };
        var aliases = Root["INFO"]!["ALIASES"]?.AsArray().Select(x => x!.GetValue<string>()).ToList() ?? new List<string>();
        foreach (var group in aliases.GroupBy(x => x.ToUpperInvariant()))
        {
            if (names.Any(n => n.ToUpperInvariant() == group.Key))
                continue;
            names.Add(group.FirstOrDefault(x => x != x.ToLowerInvariant() && x != x.ToUpperInvariant())
                ?? group.FirstOrDefault(x => x != x.ToLowerInvariant()) ?? group.First());
        }
        return names;
    }

    public static string Str(JsonNode n, string key) => n[key]!.GetValue<string>();
    public static double D(JsonNode? n) => double.Parse(n!.ToJsonString(), CultureInfo.InvariantCulture);

    public static string StrOr(JsonNode n, string key, string fallback) => n[key] is JsonValue v ? v.GetValue<string>() : fallback;

    // Concatenated arrays of several blocks
    public static List<JsonNode> Concat(List<JsonObject> blocks, string key) => blocks.SelectMany(b => b[key]!.AsArray()).Select(x => x!).ToList();

    public int PowerCoefficients()
    {
        var d = Concat(Power, "d").Select(Int).ToList();
        var l = Concat(Power, "l").Select(Int).ToList();
        return d.Zip(l).Distinct().Count();
    }

    public int IsothermLength()
        => PowerCoefficients() + Concat(Gaussian, "n").Count + (NonAnalytic is null ? 0 : 1 + NonAnalytic["n"]!.AsArray().Count);

    public string Summary()
    {
        var ideal = new List<string> { "lead" };
        if (Offset is not null) ideal.Add($"the enthalpy/entropy offset to the {StrOr(Offset, "reference", "file's")} reference state");
        if (LogTau is not null) ideal.Add($"{Lit(LogTau["a"])} ln(tau)");
        if (IdealPower is not null) ideal.Add($"{IdealPower["n"]!.AsArray().Count} power terms");
        if (PlanckEinstein.Count > 0) ideal.Add($"{Concat(PlanckEinstein, "n").Count} Planck-Einstein terms");

        var l = Concat(Power, "l").Select(Int).ToList();
        var residual = new List<string> { $"{l.Count} power terms (l = {l.Min()}..{l.Max()})" };
        if (Gaussian.Count > 0) residual.Add($"{Concat(Gaussian, "n").Count} Gaussian terms");
        if (NonAnalytic is not null) residual.Add($"{NonAnalytic["n"]!.AsArray().Count} non-analytic terms");
        return $"alpha0: {string.Join(" + ", ideal).Replace("+ -", "- ")}. alphaR: {Join(residual)}.";
    }

    private static string Join(List<string> items) => items.Count == 1 ? items[0] : string.Join(", ", items.Take(items.Count - 1)) + " and " + items[^1];

    public static string Lit(JsonNode? n)
    {
        string text = n!.ToJsonString();
        double.Parse(text, CultureInfo.InvariantCulture); // a JSON number is a C# double literal
        return text;
    }

    public static int Int(JsonNode n)
    {
        double v = D(n);
        if (v != Math.Floor(v) || v < 0 || v > 31)
            throw new NotSupportedException($"exponent {n.ToJsonString()} is not an integer in 0..31 (the generic term classes need integer d and l)");
        return (int)v;
    }
}

/// <summary>The four ancillary tables of a fluid</summary>
internal static class Ancillary
{
    public static string[] TableNames(string cls) =>
        [$"{cls}SaturationPressure", $"{cls}SaturationTemperature", $"{cls}BubbleDensity", $"{cls}DewDensity"];
}

/// <summary>Which members the fluid's transport declaration (TransportCodegen.cs) has</summary>
internal sealed record Transport(bool Exists, bool Viscosity, bool Conductivity, bool SurfaceTension)
{
    public static Transport Read(string file)
    {
        if (!File.Exists(file))
            return new Transport(false, false, false, false);
        string text = File.ReadAllText(file);
        return new Transport(true, text.Contains("ViscosityModel Viscosity"), text.Contains("ConductivityModel Conductivity"),
            text.Contains("SurfaceTensionCorrelation SurfaceTension"));
    }

    public string Describe(string cls) => !Exists
        ? $"NO {cls}Transport.cs - run Tools/TransportCodegen.cs first (the model throws NotImplementedException until then)"
        : $"{cls}Transport (" + string.Join(", ", new[] { ("viscosity", Viscosity), ("conductivity", Conductivity), ("surface tension", SurfaceTension) }
            .Select(x => x.Item1 + (x.Item2 ? "" : " MISSING"))) + ")";
}

internal static class Emitter
{
    private const int Width = 120;

    public static string Fluid(FluidFile f, bool tables, Transport transport)
    {
        JsonNode eos = f.Eos, root = f.Root;
        string cls = f.Class, model = cls + "Model";
        JsonNode crit = root["STATES"]!["critical"]!, reducing = eos["STATES"]!["reducing"]!;
        JsonNode tripleL = eos["STATES"]!["sat_min_liquid"]!, tripleV = eos["STATES"]!["sat_min_vapor"]!;
        JsonNode? transportJson = root["TRANSPORT"];
        JsonNode? viscosity = transportJson?["viscosity"] is JsonArray va ? va[0] : transportJson?["viscosity"];
        JsonNode? melting = root["ANCILLARIES"]?["melting_line"];
        JsonNode? surface = root["ANCILLARIES"]?["surface_tension"];
        string eosKey = FluidFile.Str(eos, "BibTeX_EOS");
        string Bib(JsonNode? n) => n?["BibTeX"] is JsonValue v ? v.GetValue<string>() : "(none)";
        List<string> names = f.Names();
        string aliasText = names.Count > 1 ? $" ({string.Join(", ", names.Skip(1))})" : "";

        var s = new StringBuilder();
        s.AppendLine("using EngineeringFluids.Helmholtz;");
        if (tables)
            s.AppendLine("using EngineeringFluids.Helmholtz.Ancillary;");
        s.AppendLine("using EngineeringFluids.Helmholtz.Terms;");
        if (transport.Exists)
            s.AppendLine("using EngineeringFluids.Transport;");
        s.AppendLine("using EngineeringUnits.Fast;");
        s.AppendLine("using System;");
        s.AppendLine("using System.Runtime.CompilerServices;");
        s.AppendLine();
        s.AppendLine("namespace EngineeringFluids.Fluids;");
        s.AppendLine();
        s.AppendLine($"// Generated by Tools/FluidCodegen.cs from CoolProp 8.0.0's {f.FileName}.json (the fluid file of the CoolProp that");
        s.AppendLine("// SharpFluids 3.0.518 ships) - do not edit by hand: change the generator or the term classes, and regenerate.");
        s.AppendLine();
        s.AppendLine("/// <summary>");
        Wrap(s, "/// ", $"{f.Name}{aliasText}: the Helmholtz equation of state {eosKey} as CoolProp 8.0.0 has it, with its transport " +
            $"models (viscosity {Bib(viscosity)}, thermal conductivity {Bib(transportJson?["conductivity"])}, surface tension {Bib(surface)}). " +
            "See <see cref=\"HelmholtzFluid{TModel}\"/> for the state and its properties.");
        s.AppendLine("/// </summary>");
        s.AppendLine($"public class {cls} : HelmholtzFluid<{model}>");
        s.AppendLine("{");
        s.AppendLine("}");
        s.AppendLine();
        s.AppendLine("/// <summary>");
        Wrap(s, "/// ", $"The {f.Name} model: CoolProp 8.0.0's {f.FileName}.json - EOS {eosKey}, viscosity {Bib(viscosity)}, conductivity " +
            $"{Bib(transportJson?["conductivity"])}, surface tension {Bib(surface)}, melting line {(melting is null ? "none" : Bib(melting))}.");
        s.AppendLine("/// </summary>");
        s.AppendLine("/// <remarks>");
        Wrap(s, "/// ", f.Summary());
        s.AppendLine("/// </remarks>");
        s.AppendLine($"public readonly struct {model} : IHelmholtzModel<{model}>");
        s.AppendLine("{");

        // ---------------- constants
        Section(s, "Constants");
        Comment(s, "As CoolProp reads them: the critical point as CoolProp 8 locates it on the EOS (T, p, rho; h and s from STATES.critical), the triple point from EOS.STATES.sat_min_liquid " +
            "and sat_min_vapor (CoolProp's Tmin and p_triple), tau and delta from EOS.STATES.reducing, and the molar mass, gas " +
            "constant and range (T_max, p_max) of the EOS.");
        Point(s, "CriticalPoint", crit);
        Point(s, "TripleLiquidPoint", tripleL);
        Point(s, "TripleVaporPoint", tripleV);
        s.AppendLine($"    private static readonly MolarMass MolarMassValue = MolarMass.FromKilogramPerMole({FluidFile.Lit(eos["molar_mass"])});");
        s.AppendLine($"    private static readonly MolarEntropy GasConstantValue = MolarEntropy.FromJoulePerMoleKelvin({FluidFile.Lit(eos["gas_constant"])});");
        s.AppendLine($"    private static readonly Temperature ReducingTemperatureValue = Temperature.FromKelvin({FluidFile.Lit(reducing["T"])});");
        s.AppendLine($"    private static readonly Molarity ReducingMolarDensityValue = Molarity.FromMolesPerCubicMeter({FluidFile.Lit(reducing["rhomolar"])});");
        s.AppendLine($"    private static readonly Temperature LimitTemperatureMaxValue = Temperature.FromKelvin({FluidFile.Lit(eos["T_max"])});");
        s.AppendLine($"    private static readonly Pressure LimitPressureMaxValue = Pressure.FromPascal({FluidFile.Lit(eos["p_max"])});");
        s.AppendLine();
        s.AppendLine("    public static SpecificPoint Critical => CriticalPoint;");
        s.AppendLine("    public static SpecificPoint TripleLiquid => TripleLiquidPoint;");
        s.AppendLine("    public static SpecificPoint TripleVapor => TripleVaporPoint;");
        s.AppendLine("    public static MolarMass MolarMass => MolarMassValue;");
        s.AppendLine("    public static MolarEntropy GasConstant => GasConstantValue;");
        s.AppendLine("    public static Temperature ReducingTemperature => ReducingTemperatureValue;");
        s.AppendLine("    public static Molarity ReducingMolarDensity => ReducingMolarDensityValue;");
        s.AppendLine("    public static Temperature LimitTemperatureMax => LimitTemperatureMaxValue;");
        s.AppendLine("    public static Pressure LimitPressureMax => LimitPressureMaxValue;");
        s.AppendLine();

        // ---------------- melting line
        Section(s, "Melting line");
        if (melting is null)
        {
            s.AppendLine("    // CoolProp has no melting line for this fluid");
            s.AppendLine("    public static Temperature MeltingTemperature(Pressure p) => Temperature.FromKelvin(double.NaN);");
        }
        else
        {
            string form = FluidFile.Str(melting, "type") switch
            {
                "Simon" => "Simon",
                "polynomial_in_Tr" => "PolynomialInTr",
                "polynomial_in_Theta" => "PolynomialInTheta",
                var x => throw new NotSupportedException($"melting line type {x}"),
            };
            Comment(s, $"ANCILLARIES.melting_line ({Bib(melting)}): {FluidFile.Str(melting, "type")}, CoolProp's segments as they are");
            s.AppendLine($"    private static readonly MeltingLine Melting = new(MeltingLine.Form.{form},");
            var meltParts = melting["parts"]!.AsArray();
            for (int i = 0; i < meltParts.Count; i++)
            {
                JsonNode part = meltParts[i]!;
                string a = form == "Simon" ? $"[{FluidFile.Lit(part["a"])}]" : Array(part["a"]!);
                string t = form == "Simon" ? $"[{FluidFile.Lit(part["c"])}]" : Array(part["t"]!);
                s.AppendLine($"        new MeltingLine.Part(T_0: {FluidFile.Lit(part["T_0"])}, p_0: {FluidFile.Lit(part["p_0"])}, T_min: {FluidFile.Lit(part["T_min"])}, " +
                             $"T_max: {FluidFile.Lit(part["T_max"])}, a: {a}, t: {t}){(i == meltParts.Count - 1 ? ");" : ",")}");
            }
            s.AppendLine();
            s.AppendLine("    public static Temperature MeltingTemperature(Pressure p) => Melting.TemperatureFrom(p, TripleLiquidPoint.Pressure);");
        }
        s.AppendLine();

        // ---------------- EOS
        Section(s, "Equation of state");
        Comment(s, $"EOS[0].alpha0 and EOS[0].alphar of {f.FileName}.json ({eosKey}), summed in CoolProp's order (lead, offset, " +
            "ln(tau), power, Planck-Einstein; power, Gaussian, non-analytic)");
        var ideal = new List<(string Field, string Local)>();
        var residual = new List<(string Field, string Local, string Kind)>();

        s.AppendLine($"    private static readonly IdealLeadTerm Lead = new(a1: {FluidFile.Lit(f.Lead!["a1"])}, a2: {FluidFile.Lit(f.Lead["a2"])});");
        ideal.Add(("Lead", "lead"));
        if (f.Offset is not null)
        {
            s.AppendLine($"    private static readonly IdealEnthalpyEntropyOffsetTerm Offset = new(a1: {FluidFile.Lit(f.Offset["a1"])}, a2: {FluidFile.Lit(f.Offset["a2"])}, " +
                         $"reference: \"{FluidFile.StrOr(f.Offset, "reference", "")}\");");
            ideal.Add(("Offset", "offset"));
        }
        if (f.LogTau is not null)
        {
            s.AppendLine($"    private static readonly IdealLogTauTerm LogTau = new(a: {FluidFile.Lit(f.LogTau["a"])});");
            ideal.Add(("LogTau", "logTau"));
        }
        if (f.IdealPower is not null)
        {
            s.AppendLine();
            s.AppendLine("    private static readonly IdealPowerTerms IdealPower = new(");
            Arg(s, "n", f.IdealPower["n"]!.AsArray().Select(x => x!).ToList(), last: false);
            Arg(s, "t", f.IdealPower["t"]!.AsArray().Select(x => x!).ToList(), last: true);
            ideal.Add(("IdealPower", "idealPower"));
        }
        if (f.PlanckEinstein.Count > 0)
        {
            s.AppendLine();
            s.AppendLine("    private static readonly IdealPlanckEinsteinTerms PlanckEinstein = new(");
            Arg(s, "n", FluidFile.Concat(f.PlanckEinstein, "n"), last: false);
            Arg(s, "t", FluidFile.Concat(f.PlanckEinstein, "t"), last: true);
            ideal.Add(("PlanckEinstein", "planckEinstein"));
        }

        s.AppendLine();
        s.AppendLine("    private static readonly ResidualPowerTerms Power = new(");
        Arg(s, "n", FluidFile.Concat(f.Power, "n"), last: false);
        Arg(s, "d", FluidFile.Concat(f.Power, "d"), last: false, integers: true);
        Arg(s, "t", FluidFile.Concat(f.Power, "t"), last: false);
        Arg(s, "l", FluidFile.Concat(f.Power, "l"), last: true, integers: true);
        residual.Add(("Power", "power", "power coefficients (one per distinct (l, d))"));
        if (f.Gaussian.Count > 0)
        {
            s.AppendLine();
            s.AppendLine("    private static readonly ResidualGaussianTerms Gaussian = new(");
            string[] keys = ["n", "d", "t", "eta", "epsilon", "beta", "gamma"];
            for (int i = 0; i < keys.Length; i++)
                Arg(s, keys[i], FluidFile.Concat(f.Gaussian, keys[i]), last: i == keys.Length - 1, integers: keys[i] == "d");
            residual.Add(("Gaussian", "gaussian", "Gaussian"));
        }
        if (f.NonAnalytic is not null)
        {
            s.AppendLine();
            s.AppendLine("    private static readonly ResidualNonAnalyticTerms NonAnalytic = new(");
            (string Json, string Arg)[] keys = [("n", "n"), ("a", "a"), ("b", "b"), ("beta", "beta"), ("A", "capitalA"), ("B", "capitalB"), ("C", "capitalC"), ("D", "capitalD")];
            for (int i = 0; i < keys.Length; i++)
                Arg(s, keys[i].Arg, f.NonAnalytic[keys[i].Json]!.AsArray().Select(x => x!).ToList(), last: i == keys.Length - 1);
            residual.Add(("NonAnalytic", "nonAnalytic", "non-analytic"));
        }
        s.AppendLine();

        // The isotherm buffer
        int powerLength = f.PowerCoefficients(), gaussianLength = FluidFile.Concat(f.Gaussian, "n").Count;
        int nonAnalyticLength = f.NonAnalytic is null ? 0 : 1 + f.NonAnalytic["n"]!.AsArray().Count;
        var lengths = new List<string> { $"{powerLength} power coefficients (one per distinct (l, d))" };
        if (gaussianLength > 0) lengths.Add($"{gaussianLength} Gaussian");
        if (nonAnalyticLength > 0) lengths.Add($"{nonAnalyticLength} non-analytic");
        Comment(s, $"The isotherm buffer: {string.Join(", ", lengths)} tau factors");
        s.AppendLine($"    private const int IsothermLength = {f.IsothermLength()};");
        for (int i = 1; i < residual.Count; i++)
            s.AppendLine($"    private static readonly int {residual[i].Field}Offset = {(i == 1 ? "" : residual[i - 1].Field + "Offset + ")}{residual[i - 1].Field}.IsothermLength;");
        string lastOffset = residual.Count == 1 ? "0" : residual[^1].Field + "Offset";
        string lastSum = residual.Count == 1 ? "Power.IsothermLength" : $"{lastOffset} + {residual[^1].Field}.IsothermLength";
        s.AppendLine($"    private static readonly int CheckedIsothermLength = {lastSum} == IsothermLength");
        s.AppendLine("        ? IsothermLength");
        s.AppendLine($"        : throw new InvalidOperationException($\"{model}.IsothermLength must be {{{lastSum}}}.\");");
        s.AppendLine();

        // Evaluate
        s.AppendLine("    public static void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual)");
        s.AppendLine("    {");
        foreach (var (field, local) in ideal)
            s.AppendLine($"        IdealDerivatives {local} = {field}.Evaluate(delta, tau, lnTau);");
        s.AppendLine();
        foreach (var (field, local, _) in residual)
            s.AppendLine($"        ResidualDerivatives {local} = {field}.Evaluate(delta, tau, lnTau);");
        s.AppendLine();
        string Sum(IEnumerable<string> locals, string member) => string.Join(" + ", locals.Select(l => $"{l}.{member}"));
        s.AppendLine("        ideal = new IdealDerivatives(");
        string[] idealMembers = ["Value", "dTau", "dTau2"];
        for (int i = 0; i < idealMembers.Length; i++)
            s.AppendLine($"            {Sum(ideal.Select(x => x.Local), idealMembers[i])}{(i == idealMembers.Length - 1 ? ");" : ",")}");
        s.AppendLine();
        if (residual.Count == 1)
        {
            s.AppendLine($"        residual = {residual[0].Local};");
        }
        else
        {
            s.AppendLine("        residual = new ResidualDerivatives(");
            string[] members = ["Value", "dDelta", "dTau", "dDelta2", "dTau2", "dDeltadTau"];
            for (int i = 0; i < members.Length; i++)
                s.AppendLine($"            {Sum(residual.Select(x => x.Local), members[i])}{(i == members.Length - 1 ? ");" : ",")}");
        }
        s.AppendLine("    }");
        s.AppendLine();

        // The isotherm path
        s.AppendLine("    [InlineArray(IsothermLength)]");
        s.AppendLine("    private struct IsothermBuffer");
        s.AppendLine("    {");
        s.AppendLine("        private double _element0;");
        s.AppendLine("    }");
        s.AppendLine();
        Comment(s, "The tau-only factors of the residual part at one temperature (AtTau); ResidualDelta evaluates alphaR and its " +
            "delta derivatives along that isotherm");
        s.AppendLine("    private readonly IsothermBuffer _isotherm;");
        s.AppendLine();
        s.AppendLine($"    private {model}(double tau, double lnTau)");
        s.AppendLine("    {");
        s.AppendLine("        Span<double> cache = _isotherm;");
        for (int i = 0; i < residual.Count; i++)
        {
            string slice = residual.Count == 1 ? "cache.Slice(0, CheckedIsothermLength)"
                : i == 0 ? "cache"
                : i == residual.Count - 1 ? $"cache.Slice({residual[i].Field}Offset, CheckedIsothermLength - {residual[i].Field}Offset)"
                : $"cache.Slice({residual[i].Field}Offset)";
            s.AppendLine($"        {residual[i].Field}.Isotherm(tau, lnTau, {slice});");
        }
        s.AppendLine("    }");
        s.AppendLine();
        s.AppendLine($"    public static {model} AtTau(double tau, double lnTau) => new {model}(tau, lnTau);");
        s.AppendLine();
        s.AppendLine("    [MethodImpl(MethodImplOptions.AggressiveInlining)]");
        s.AppendLine("    public void ResidualDelta(double delta, out double dDelta, out double dDelta2)");
        s.AppendLine("        => ResidualDelta(delta, out _, out dDelta, out dDelta2);");
        s.AppendLine();
        s.AppendLine("    public void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2)");
        s.AppendLine("    {");
        s.AppendLine("        ReadOnlySpan<double> cache = _isotherm;");
        for (int i = 0; i < residual.Count; i++)
        {
            string slice = i == 0 ? "cache" : $"cache.Slice({residual[i].Field}Offset)";
            s.AppendLine($"        {residual[i].Field}.ResidualDelta(delta, {slice}, out double v{i}, out double d1{i}, out double d2{i});");
        }
        s.AppendLine();
        s.AppendLine($"        value = {string.Join(" + ", Enumerable.Range(0, residual.Count).Select(i => $"v{i}"))};");
        s.AppendLine($"        dDelta = {string.Join(" + ", Enumerable.Range(0, residual.Count).Select(i => $"d1{i}"))};");
        s.AppendLine($"        dDelta2 = {string.Join(" + ", Enumerable.Range(0, residual.Count).Select(i => $"d2{i}"))};");
        s.AppendLine("    }");
        s.AppendLine();

        // ---------------- ancillaries
        Section(s, "Saturation ancillaries");
        if (tables)
        {
            Comment(s, $"Fitted to this EOS's own dome by Tools/AncillaryGenerator ({cls.ToLowerInvariant()})");
            s.AppendLine($"    public static Pressure SaturationPressure(Temperature t) => {cls}SaturationPressure.Pressure(t);");
            s.AppendLine($"    public static Temperature SaturationTemperature(Pressure p) => {cls}SaturationTemperature.Temperature(p);");
            s.AppendLine($"    public static Molarity BubbleDensity(Temperature t) => {cls}BubbleDensity.Density(t);");
            s.AppendLine($"    public static Molarity DewDensity(Temperature t) => {cls}DewDensity.Density(t);");
        }
        else
        {
            Comment(s, $"Not generated yet: run Tools/AncillaryGenerator ({cls.ToLowerInvariant()}), then Tools/FluidCodegen.cs again. The " +
                "generator traces the dome from the EOS alone, so it does not need these.");
            s.AppendLine($"    private const string AncillariesPending = \"{cls}: the ancillary tables are not generated yet (Tools/AncillaryGenerator {cls.ToLowerInvariant()})\";");
            string pending = "AncillariesPending";
            s.AppendLine($"    public static Pressure SaturationPressure(Temperature t) => throw new NotImplementedException({pending});");
            s.AppendLine($"    public static Temperature SaturationTemperature(Pressure p) => throw new NotImplementedException({pending});");
            s.AppendLine($"    public static Molarity BubbleDensity(Temperature t) => throw new NotImplementedException({pending});");
            s.AppendLine($"    public static Molarity DewDensity(Temperature t) => throw new NotImplementedException({pending});");
        }
        s.AppendLine();

        // ---------------- transport
        Section(s, "Transport");
        string missing(string what) => $"throw new NotImplementedException(\"{cls}: no generic {what} (Tools/TransportCodegen.cs)\")";
        Comment(s, transport.Exists ? $"{cls}Transport, generated from the same fluid file by Tools/TransportCodegen.cs" : $"No {cls}Transport yet: run Tools/TransportCodegen.cs");
        // A fluid file without a TRANSPORT block (ethylene): CoolProp has no viscosity or conductivity for the fluid, so
        // neither has the model - NaN, as for a surface tension CoolProp lacks
        bool noTransport = transportJson is null;
        if (noTransport)
            Comment(s, "The fluid file has no TRANSPORT block: CoolProp has no viscosity or thermal conductivity for the fluid (NaN).");
        s.AppendLine($"    public static DynamicViscosity Viscosity(HelmholtzFluid<{model}> state) => " +
                     (transport.Viscosity ? $"{cls}Transport.Viscosity.Evaluate(state);"
                        : noTransport ? "DynamicViscosity.FromPascalSecond(double.NaN); // CoolProp has none" : missing("viscosity") + ";"));
        s.AppendLine($"    public static ThermalConductivity Conductivity(HelmholtzFluid<{model}> state) => " +
                     (transport.Conductivity ? $"{cls}Transport.Conductivity.Evaluate(state);"
                        : noTransport ? "ThermalConductivity.FromWattPerMeterKelvin(double.NaN); // CoolProp has none" : missing("thermal conductivity") + ";"));
        s.AppendLine($"    public static ForcePerLength SurfaceTension(Temperature t) => " +
                     (transport.SurfaceTension ? $"{cls}Transport.SurfaceTension.Evaluate(t);"
                        : surface is null ? "ForcePerLength.FromNewtonPerMeter(double.NaN); // CoolProp has none" : missing("surface tension") + ";"));
        s.AppendLine("}");
        return s.ToString();
    }

    private static void Section(StringBuilder s, string title)
    {
        s.AppendLine("    // ---------------------------");
        s.AppendLine($"    // {title}");
        s.AppendLine("    // ---------------------------");
    }

    private static void Comment(StringBuilder s, string text) => Wrap(s, "    // ", text);

    // Words of text after prefix, lines no longer than Width
    private static void Wrap(StringBuilder s, string prefix, string text)
    {
        var line = new StringBuilder(prefix);
        foreach (string word in text.Split(' ', StringSplitOptions.RemoveEmptyEntries))
        {
            if (line.Length > prefix.Length && line.Length + 1 + word.Length > Width)
            {
                s.AppendLine(line.ToString());
                line.Clear().Append(prefix);
            }
            if (line.Length > prefix.Length)
                line.Append(' ');
            line.Append(word);
        }
        s.AppendLine(line.ToString());
    }

    private static void Point(StringBuilder s, string field, JsonNode state)
    {
        s.AppendLine($"    private static readonly SpecificPoint {field} = new SpecificPoint()");
        s.AppendLine("    {");
        s.AppendLine($"        Temperature = Temperature.FromKelvin({FluidFile.Lit(state["T"])}),");
        s.AppendLine($"        MolarEnthalpy = MolarEnergy.FromJoulePerMole({FluidFile.Lit(state["hmolar"])}),");
        s.AppendLine($"        Pressure = Pressure.FromPascal({FluidFile.Lit(state["p"])}),");
        s.AppendLine($"        MolarDensity = Molarity.FromMolesPerCubicMeter({FluidFile.Lit(state["rhomolar"])}),");
        s.AppendLine($"        MolarEntropy = MolarEntropy.FromJoulePerMoleKelvin({FluidFile.Lit(state["smolar"])})");
        s.AppendLine("    };");
        s.AppendLine();
    }

    private static string Array(JsonNode node) => "[" + string.Join(", ", node.AsArray().Select(x => FluidFile.Lit(x))) + "]";

    // "        name: [v, v, ...]," wrapped to Width, continuation lines indented under the first value
    private static void Arg(StringBuilder s, string name, List<JsonNode> values, bool last, bool integers = false)
    {
        string head = $"        {name}: [";
        string indent = new(' ', 12);
        var items = values.Select(v => integers ? FluidFile.Int(v).ToString(CultureInfo.InvariantCulture) : FluidFile.Lit(v)).ToList();
        var line = new StringBuilder(head);
        for (int i = 0; i < items.Count; i++)
        {
            string item = items[i] + (i == items.Count - 1 ? "]" + (last ? ");" : ",") : ",");
            if (line.Length > indent.Length && line.Length + 1 + item.Length > Width && !line.ToString().EndsWith('['))
            {
                s.AppendLine(line.ToString());
                line.Clear().Append(indent);
            }
            else if (i > 0)
            {
                line.Append(' ');
            }
            line.Append(item);
        }
        if (items.Count == 0)
            line.Append(']').Append(last ? ");" : ",");
        s.AppendLine(line.ToString());
    }
}

/// <summary>Adds the fluid to EngineeringFluid (by name) and to the AncillaryGenerator's list, if it is not there yet</summary>
internal static class Registry
{
    public static void Register(string file, FluidFile f, string cls)
    {
        string text = File.ReadAllText(file);
        List<string> names = f.Names();
        string arm = $"            {string.Join(" or ", names.Select(n => $"\"{n.ToUpperInvariant()}\""))} => new {cls}(),";
        if (text.Contains($"=> new {cls}(),"))
        {
            Console.WriteLine($"  EngineeringFluid: {cls} is registered already");
            return;
        }

        const string defaultArm = "            _ => null,";
        const string namesEnd = " };";
        int armAt = text.IndexOf(defaultArm, StringComparison.Ordinal);
        int namesLine = text.IndexOf("public static IReadOnlyList<string> Names { get; } = new[] {", StringComparison.Ordinal);
        int namesAt = namesLine < 0 ? -1 : text.IndexOf(namesEnd, namesLine, StringComparison.Ordinal);
        if (armAt < 0 || namesAt < 0)
        {
            Console.WriteLine($"  EngineeringFluid: the registry layout changed - add by hand to TryCreate:\n{arm}\n  and to Names: {string.Join(", ", names.Select(n => $"\"{n}\""))}");
            return;
        }

        string newline = text.Contains("\r\n") ? "\r\n" : "\n";
        text = text.Insert(namesAt, ", " + string.Join(", ", names.Select(n => $"\"{n}\"")));
        text = text.Insert(armAt, arm + newline);
        File.WriteAllText(file, text);
        Console.WriteLine($"  EngineeringFluid: registered {string.Join(", ", names)}");
    }

    public static void AddToGenerator(string file, string cls)
    {
        if (!File.Exists(file))
            return;
        string text = File.ReadAllText(file);
        string entry = $"new Fluid<{cls}Model>(),";
        if (text.Contains(entry))
            return;
        const string listEnd = "\n];";
        int list = text.IndexOf("IFluid[] fluids =", StringComparison.Ordinal);
        int end = list < 0 ? -1 : text.IndexOf(listEnd, list, StringComparison.Ordinal);
        if (end < 0)
        {
            Console.WriteLine($"  AncillaryGenerator: the fluid list changed - add `{entry}` to Tools/AncillaryGenerator/Program.cs by hand");
            return;
        }
        string newline = text.Contains("\r\n") ? "\r\n" : "\n";
        int insertAt = text[end - 1] == '\r' ? end - 1 : end;
        text = text.Insert(insertAt, newline + "    " + entry);
        File.WriteAllText(file, text);
        Console.WriteLine($"  AncillaryGenerator: added {cls}Model");
    }
}
