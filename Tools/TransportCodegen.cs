// Generates an EngineeringFluids transport declaration (ViscosityModel, ConductivityModel, SurfaceTensionCorrelation) from
// a CoolProp fluid file, so a new fluid's transport is transcribed by machine, not by hand. A .NET 10 file-based app:
//
//   dotnet run Tools/TransportCodegen.cs -- <directory of CoolProp fluid JSON files> <output directory> <FluidName:ClassName>...
//   e.g. dotnet run Tools/TransportCodegen.cs -- C:\cpjson EngineeringFluids\Transport CarbonDioxide:CarbonDioxideTransport
//
// Use the fluid files of the CoolProp version EngineeringFluids matches (8.0.0, as SharpFluids 3.0.518 ships it; dump them
// with get_fluid_param_string(fluid, "JSON")): the coefficient texts are copied verbatim, so the C# literals parse to the
// same doubles CoolProp reads. (CoolProp 8 parses its fluid files with nlohmann::json, correctly rounded; CoolProp 6.4's
// rapidjson parse was not, so a few 6.4 coefficients differed from their decimal text by an ulp.) Forms the generic
// classes do not cover (ECS, Chung, rho*sr, the hardcoded Water/HeavyWater/... models) stop the generator with an error.
using System.Text;
using System.Text.Json.Nodes;

if (args.Length < 3)
{
    Console.Error.WriteLine("usage: dotnet run TransportCodegen.cs -- <json dir> <out dir> <FluidName:ClassName>...");
    return 1;
}

string dir = args[0], outDir = args[1];
foreach (string spec in args.Skip(2))
{
    string[] parts = spec.Split(':');
    string name = parts[0], cls = parts[1];
    JsonNode root = JsonNode.Parse(File.ReadAllText(Path.Combine(dir, name + ".json")))!;
    if (root is JsonArray array)
        root = array[0]!;
    JsonNode eos = root["EOS"]![0]!;
    JsonNode reducing = eos["STATES"]!["reducing"]!;
    JsonNode? st = root["ANCILLARIES"]?["surface_tension"];
    if (root["TRANSPORT"] is null)
    {
        // No TRANSPORT block (ethylene): CoolProp has no viscosity or conductivity for the fluid, only its surface tension
        WriteSurfaceTensionOnly(name, cls, st, outDir);
        continue;
    }
    JsonNode visc = root["TRANSPORT"]!["viscosity"]!;
    JsonNode cond = root["TRANSPORT"]!["conductivity"]!;
    if (visc is JsonArray va)
        visc = va[0]!; // CoolProp uses the first model of a list

    var sb = new StringBuilder();
    sb.AppendLine("using EngineeringUnits.Fast;");
    sb.AppendLine();
    sb.AppendLine("namespace EngineeringFluids.Transport;");
    sb.AppendLine();
    sb.AppendLine("/// <summary>");
    sb.AppendLine($"/// {name}: CoolProp 8.0.0's transport models and coefficients (TRANSPORT and ANCILLARIES.surface_tension of its");
    sb.AppendLine($"/// fluid file) - viscosity {visc["BibTeX"]}, thermal conductivity {cond["BibTeX"]}, surface tension {st?["BibTeX"]}.");
    sb.AppendLine("/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.");
    sb.AppendLine("/// </summary>");
    sb.AppendLine($"public static class {cls}");
    sb.AppendLine("{");
    sb.AppendLine($"    /// <summary>{visc["BibTeX"]}</summary>");
    if (Has(visc, "type") && Str(visc, "type") == "rhosr-CS")
        sb.AppendLine($"    public static readonly ViscosityModel Viscosity = ViscosityModel.RhoSr(\n        C: {Num(visc["C"])},\n        c_liq: {Arr(visc["c_liq"])},\n        c_vap: {Arr(visc["c_vap"])},\n        rhosr_critical: {Num(visc["rhosr_critical"])},\n        kineticTheoryDilute: {KineticTheory(visc, eos, reducing)});");
    else
        sb.AppendLine($"    public static readonly ViscosityModel Viscosity = new(\n        {ViscosityDilute(visc, eos, reducing)},\n        {InitialDensity(visc)},\n        {HigherOrder(visc["higher_order"]!, eos)});");
    sb.AppendLine();
    string? conductivity = null, gap = null;
    try
    {
        if (cond is JsonObject co && (co.ContainsKey("hardcoded") || co.ContainsKey("type")))
            throw new NotSupportedException($"conductivity model {cond["hardcoded"] ?? cond["type"]}");
        conductivity = $"new(\n        {ConductivityDilute(cond["dilute"]!)},\n        {ConductivityResidual(cond["residual"]!)},\n        {ConductivityCritical(cond["critical"]!, reducing)})";
    }
    catch (NotSupportedException e)
    {
        gap = e.Message; // the viscosity is still written; the conductivity needs a form the generic classes lack
    }
    if (conductivity is not null)
    {
        sb.AppendLine($"    /// <summary>{cond["BibTeX"]}</summary>");
        sb.AppendLine($"    public static readonly ConductivityModel Conductivity = {conductivity};");
    }
    else
    {
        sb.AppendLine($"    // Thermal conductivity: not generated - CoolProp's {gap} is not covered by the generic classes");
        Console.Error.WriteLine($"{name}: conductivity not generated ({gap})");
    }
    if (st is not null)
    {
        sb.AppendLine();
        sb.AppendLine($"    /// <summary>{st["BibTeX"]}</summary>");
        sb.AppendLine($"    public static readonly SurfaceTensionCorrelation SurfaceTension = new(\n        a: {Arr(st["a"])},\n        n: {Arr(st["n"])},\n        Tc: {K(st["Tc"])});");
    }
    sb.AppendLine("}");
    File.WriteAllText(Path.Combine(outDir, cls + ".cs"), sb.ToString().Replace("\r\n", "\n").Replace("\n", "\r\n"));
    Console.WriteLine($"wrote {Path.Combine(outDir, cls + ".cs")}");
}
return 0;

static void WriteSurfaceTensionOnly(string name, string cls, JsonNode? st, string outDir)
{
    var sb = new StringBuilder();
    sb.AppendLine("using EngineeringUnits.Fast;");
    sb.AppendLine();
    sb.AppendLine("namespace EngineeringFluids.Transport;");
    sb.AppendLine();
    sb.AppendLine("/// <summary>");
    sb.AppendLine($"/// {name}: CoolProp 8.0.0's fluid file has no TRANSPORT block - CoolProp has no viscosity or thermal conductivity");
    sb.AppendLine($"/// for it - only ANCILLARIES.surface_tension ({st?["BibTeX"]}).");
    sb.AppendLine("/// Generated from the fluid file by Tools/TransportCodegen.cs; ready for the fluid's IHelmholtzModel once its EOS exists.");
    sb.AppendLine("/// </summary>");
    sb.AppendLine($"public static class {cls}");
    sb.AppendLine("{");
    if (st is not null)
    {
        sb.AppendLine($"    /// <summary>{st["BibTeX"]}</summary>");
        sb.AppendLine($"    public static readonly SurfaceTensionCorrelation SurfaceTension = new(\n        a: {Arr(st["a"])},\n        n: {Arr(st["n"])},\n        Tc: {K(st["Tc"])});");
    }
    sb.AppendLine("}");
    File.WriteAllText(Path.Combine(outDir, cls + ".cs"), sb.ToString().Replace("\r\n", "\n").Replace("\n", "\r\n"));
    Console.WriteLine($"wrote {Path.Combine(outDir, cls + ".cs")} (surface tension only: the fluid file has no TRANSPORT)");
}

static string Num(JsonNode? n) => n!.ToJsonString();
static string Arr(JsonNode? n) => "[" + string.Join(", ", n!.AsArray().Select(x => x!.ToJsonString())) + "]";
static string K(JsonNode? n) => $"Temperature.FromKelvin({Num(n)})";
static bool Has(JsonNode n, string key) => n.AsObject().ContainsKey(key);
static string Str(JsonNode n, string key) => n[key]!.GetValue<string>();

static string Sigma(JsonNode visc) => Has(visc, "sigma_eta") ? $"Length.FromMeter({Num(visc["sigma_eta"])})"
    : throw new NotSupportedException("no sigma_eta (CoolProp would estimate it by Chung's method)");
static string Eps(JsonNode visc) => Has(visc, "epsilon_over_k") ? K(visc["epsilon_over_k"])
    : throw new NotSupportedException("no epsilon_over_k (CoolProp would estimate it by Chung's method)");

// Kinetic theory with the file's Lennard-Jones parameters, or with the ones CoolProp estimates by Chung's method
static string KineticTheory(JsonNode visc, JsonNode eos, JsonNode reducing) => Has(visc, "sigma_eta") && Has(visc, "epsilon_over_k")
    ? $"ViscosityDilute.KineticTheory(\n            eosMolarMass: MolarMass.FromKilogramPerMole({Num(eos["molar_mass"])}),\n            sigmaEta: {Sigma(visc)}, epsilonOverK: {Eps(visc)})"
    : $"ViscosityDilute.KineticTheoryChung(\n            eosMolarMass: MolarMass.FromKilogramPerMole({Num(eos["molar_mass"])}),\n            reducingTemperature: {K(reducing["T"])}, reducingMolarDensity: Molarity.FromMolesPerCubicMeter({Num(reducing["rhomolar"])}))";

static string ViscosityDilute(JsonNode visc, JsonNode eos, JsonNode reducing)
{
    if (Has(visc, "hardcoded") || (Has(visc, "type") && visc["type"] is JsonValue))
        throw new NotSupportedException($"viscosity model {visc["hardcoded"] ?? visc["type"]} is not a generic (dilute + initial + higher order) model");
    JsonNode d = visc["dilute"]!;
    if (Has(d, "hardcoded"))
        return Str(d, "hardcoded") switch
        {
            "Ethane" => "ViscosityDilute.Ethane",
            "Cyclohexane" => "ViscosityDilute.Cyclohexane",
            "CarbonDioxideLaeseckeJPCRD2017" => "ViscosityDilute.CarbonDioxideLaesecke2017",
            var h => throw new NotSupportedException("hardcoded dilute viscosity " + h),
        };
    return Str(d, "type") switch
    {
        "collision_integral" => $"ViscosityDilute.CollisionIntegral(\n            a: {Arr(d["a"])},\n            t: {Arr(d["t"])},\n            C: {Num(d["C"])}, molarMass: MolarMass.FromKilogramPerMole({Num(d["molar_mass"])}),\n            sigmaEta: {Sigma(visc)}, epsilonOverK: {Eps(visc)})",
        "kinetic_theory" => KineticTheory(visc, eos, reducing),
        "powers_of_T" => $"ViscosityDilute.PowersOfT(\n            a: {Arr(d["a"])},\n            t: {Arr(d["t"])})",
        "powers_of_Tr" => $"ViscosityDilute.PowersOfTr(\n            a: {Arr(d["a"])},\n            t: {Arr(d["t"])},\n            reducingTemperature: {K(d["T_reducing"])})",
        "collision_integral_powers_of_Tstar" => $"ViscosityDilute.CollisionIntegralPowersOfTstar(\n            a: {Arr(d["a"])},\n            t: {Arr(d["t"])},\n            reducingTemperature: {K(d["T_reducing"])}, C: {Num(d["C"])})",
        var t => throw new NotSupportedException("dilute viscosity " + t),
    };
}

static string InitialDensity(JsonNode visc)
{
    if (!Has(visc, "initial_density"))
        return "null";
    JsonNode i = visc["initial_density"]!;
    return Str(i, "type") switch
    {
        "Rainwater-Friend" => $"ViscosityInitialDensity.RainwaterFriend(\n            b: {Arr(i["b"])},\n            t: {Arr(i["t"])},\n            sigmaEta: {Sigma(visc)}, epsilonOverK: {Eps(visc)})",
        "empirical" => $"ViscosityInitialDensity.Empirical(\n            n: {Arr(i["n"])},\n            d: {Arr(i["d"])},\n            t: {Arr(i["t"])},\n            reducingTemperature: {K(i["T_reducing"])}, reducingMolarDensity: Molarity.FromMolesPerCubicMeter({Num(i["rhomolar_reducing"])}))",
        var t => throw new NotSupportedException("initial-density viscosity " + t),
    };
}

static string HigherOrder(JsonNode h, JsonNode eos)
{
    if (Has(h, "hardcoded"))
        return Str(h, "hardcoded") switch
        {
            "Ethane" => "ViscosityHigherOrder.Ethane",
            // CoolProp takes the triple-point temperature (EOS.STATES.sat_min_liquid.T), molar mass and gas constant from the EOS
            "CarbonDioxideLaeseckeJPCRD2017" => $"ViscosityHigherOrder.CarbonDioxideLaesecke2017(\n            tripleTemperature: {K(eos["STATES"]!["sat_min_liquid"]!["T"])}, eosMolarMass: MolarMass.FromKilogramPerMole({Num(eos["molar_mass"])}),\n            gasConstant: MolarEntropy.FromJoulePerMoleKelvin({Num(eos["gas_constant"])}))",
            var x => throw new NotSupportedException("hardcoded higher-order viscosity " + x),
        };
    switch (Str(h, "type"))
    {
        case "modified_Batschinski_Hildebrand":
            return $"ViscosityHigherOrder.ModifiedBatschinskiHildebrand(\n            T_reduce: {K(h["T_reduce"])}, rhomolar_reduce: Molarity.FromMolesPerCubicMeter({Num(h["rhomolar_reduce"])}),\n" +
                   $"            a: {Arr(h["a"])},\n            d1: {Arr(h["d1"])},\n            t1: {Arr(h["t1"])},\n            gamma: {Arr(h["gamma"])},\n            l: {Arr(h["l"])},\n" +
                   $"            f: {Arr(h["f"])}, d2: {Arr(h["d2"])}, t2: {Arr(h["t2"])},\n            g: {Arr(h["g"])}, h: {Arr(h["h"])},\n            p: {Arr(h["p"])}, q: {Arr(h["q"])})";
        case "friction_theory":
        {
            var s = new StringBuilder();
            s.Append($"ViscosityHigherOrder.FrictionTheory(\n            T_reduce: {K(h["T_reduce"])}, c1: {Num(h["c1"])}, c2: {Num(h["c2"])},\n");
            s.Append($"            Ai: {Arr(h["Ai"])},\n            Aa: {Arr(h["Aa"])}, Na: {Num(h["Na"])},\n            Ar: {Arr(h["Ar"])}, Nr: {Num(h["Nr"])},\n            Aaa: {Arr(h["Aaa"])}, Naa: {Num(h["Naa"])},\n");
            s.Append($"            Arr: {(Has(h, "Arr") ? Arr(h["Arr"]) : "null")}, Adrdr: {(Has(h, "Adrdr") ? Arr(h["Adrdr"]) : "null")}, Nrr: {Num(h["Nrr"])}");
            if (Has(h, "Aii"))
                s.Append($",\n            Aii: {Arr(h["Aii"])}, Nii: {Num(h["Nii"])}");
            if (Has(h, "Aaaa") && Has(h, "Arrr"))
                s.Append($",\n            Arrr: {Arr(h["Arrr"])}, Nrrr: {Num(h["Nrrr"])}, Aaaa: {Arr(h["Aaaa"])}, Naaa: {Num(h["Naaa"])}");
            s.Append(')');
            return s.ToString();
        }
        default:
            throw new NotSupportedException("higher-order viscosity " + Str(h, "type"));
    }
}

static string ConductivityDilute(JsonNode d)
{
    if (Has(d, "hardcoded"))
        return Str(d, "hardcoded") switch
        {
            "none" => "ConductivityDilute.None",
            "Ethane" => "ConductivityDilute.Ethane(Viscosity.Dilute)",
            "CarbonDioxideHuberJPCRD2016" => "ConductivityDilute.CarbonDioxideHuber2016",
            var h => throw new NotSupportedException("hardcoded dilute conductivity " + h),
        };
    return Str(d, "type") switch
    {
        "ratio_of_polynomials" => $"ConductivityDilute.RatioOfPolynomials(\n            A: {Arr(d["A"])},\n            n: {Arr(d["n"])},\n            B: {Arr(d["B"])},\n            m: {Arr(d["m"])},\n            T_reducing: {K(d["T_reducing"])})",
        "eta0_and_poly" => $"ConductivityDilute.Eta0AndPoly(\n            A: {Arr(d["A"])},\n            t: {Arr(d["t"])},\n            Viscosity.Dilute)",
        var t => throw new NotSupportedException("dilute conductivity " + t),
    };
}

static string ConductivityResidual(JsonNode r)
{
    if (Has(r, "hardcoded"))
        throw new NotSupportedException("hardcoded residual conductivity " + Str(r, "hardcoded"));
    return Str(r, "type") switch
    {
        "polynomial" => $"ConductivityResidual.Polynomial(\n            B: {Arr(r["B"])},\n            t: {Arr(r["t"])},\n            d: {Arr(r["d"])},\n            T_reducing: {K(r["T_reducing"])}, rhomass_reducing: Density.FromKilogramPerCubicMeter({Num(r["rhomass_reducing"])}))",
        "polynomial_and_exponential" => $"ConductivityResidual.PolynomialAndExponential(\n            A: {Arr(r["A"])},\n            t: {Arr(r["t"])},\n            d: {Arr(r["d"])},\n            gamma: {Arr(r["gamma"])},\n            l: {Arr(r["l"])})",
        var t => throw new NotSupportedException("residual conductivity " + t),
    };
}

static string ConductivityCritical(JsonNode c, JsonNode reducing)
{
    if (Has(c, "hardcoded"))
        return Str(c, "hardcoded") switch
        {
            "None" => "ConductivityCritical.None",
            "Ammonia" => "ConductivityCritical.Ammonia",
            "R123" => "ConductivityCritical.R123",
            var h => throw new NotSupportedException("hardcoded critical conductivity " + h),
        };
    if (Str(c, "type") != "simplified_Olchowy_Sengers")
        throw new NotSupportedException("critical conductivity " + Str(c, "type"));
    var s = new StringBuilder();
    s.Append($"ConductivityCritical.SimplifiedOlchowySengers(\n            reducingTemperature: {K(reducing["T"])}, reducingMolarDensity: Molarity.FromMolesPerCubicMeter({Num(reducing["rhomolar"])}),\n            reducingPressure: Pressure.FromPascal({Num(reducing["p"])})");
    foreach (string key in new[] { "qD", "zeta0", "GAMMA", "gamma", "R0" })
        if (Has(c, key))
            s.Append($", {key}: {Num(c[key])}");
    if (Has(c, "T_ref"))
        s.Append($", T_ref: {K(c["T_ref"])}");
    s.Append(')');
    return s.ToString();
}
