using EngineeringFluids.Transport;
using EngineeringUnits.Fast;
using System;
using System.Linq;
using System.Text.Json.Nodes;

namespace TestProject;

// Builds the generic transport classes straight from a CoolProp fluid file (TRANSPORT and ANCILLARIES.surface_tension),
// the same mapping Tools/TransportCodegen.cs writes out as C#. Lets the tests check every CoolProp fluid whose forms the
// generic classes cover, not only the ones EngineeringFluids carries declarations for. Throws NotSupportedException for
// a form they do not cover (ECS, Chung, rho*sr, hardcoded whole-property models, ...).
internal static class CoolPropTransportJson
{
    // Conductivity is null (with the reason in ConductivityGap) when the fluid has none or uses a form not covered;
    // the viscosity must be covered (the critical enhancement of the conductivity needs it).
    public sealed record Transport(ViscosityModel Viscosity, ConductivityModel? Conductivity, SurfaceTensionCorrelation? SurfaceTension,
                                   double? OlchowySengersTref, string? ConductivityGap);

    public static Transport Build(string json)
    {
        JsonNode root = JsonNode.Parse(json)!;
        if (root is JsonArray array)
            root = array[0]!;
        JsonNode eos = root["EOS"]![0]!;
        JsonNode reducing = eos["STATES"]!["reducing"]!;
        JsonNode transport = root["TRANSPORT"] ?? throw new NotSupportedException("no TRANSPORT block");
        JsonNode visc = transport["viscosity"] ?? throw new NotSupportedException("no viscosity model");
        if (visc is JsonArray va)
            visc = va[0]!; // CoolProp uses the first model of a list

        ViscosityModel viscosity = Viscosity(visc, eos, reducing);

        ConductivityModel? conductivity = null;
        double? tRef = null;
        string? gap = null;
        try
        {
            JsonNode cond = transport["conductivity"] ?? throw new NotSupportedException("no conductivity model");
            conductivity = Conductivity(cond, reducing, viscosity, out tRef);
        }
        catch (NotSupportedException e)
        {
            gap = e.Message;
        }

        JsonNode? st = root["ANCILLARIES"]?["surface_tension"];
        SurfaceTensionCorrelation? surface = st is null || !Has(st, "a")
            ? null
            : new SurfaceTensionCorrelation(Arr(st["a"]), Arr(st["n"]), K(st["Tc"]));
        return new Transport(viscosity, conductivity, surface, tRef, gap);
    }

    private static bool Has(JsonNode n, string key) => n is JsonObject o && o.ContainsKey(key);
    private static double D(JsonNode? n) => n!.GetValue<double>();
    private static int I(JsonNode? n) => (int)n!.GetValue<double>();
    private static double[] Arr(JsonNode? n) => n!.AsArray().Select(x => x!.GetValue<double>()).ToArray();
    private static Temperature K(JsonNode? n) => Temperature.FromKelvin(D(n));
    private static string S(JsonNode n, string key) => n[key]!.GetValue<string>();

    private static ViscosityModel Viscosity(JsonNode visc, JsonNode eos, JsonNode reducing)
    {
        var eosMolarMass = MolarMass.FromKilogramPerMole(D(eos["molar_mass"]));
        // Without sigma_eta/epsilon_over_k CoolProp estimates them by Chung's method (default_transport)
        bool lennardJones = Has(visc, "sigma_eta") && Has(visc, "epsilon_over_k");
        ViscosityDilute KineticTheory() => lennardJones
            ? ViscosityDilute.KineticTheory(eosMolarMass, Length.FromMeter(D(visc["sigma_eta"])), K(visc["epsilon_over_k"]))
            : ViscosityDilute.KineticTheoryChung(eosMolarMass, K(reducing["T"]), Molarity.FromMolesPerCubicMeter(D(reducing["rhomolar"])));

        if (Has(visc, "type") && S(visc, "type") == "rhosr-CS")
            return ViscosityModel.RhoSr(D(visc["C"]), Arr(visc["c_liq"]), Arr(visc["c_vap"]), D(visc["rhosr_critical"]), KineticTheory());
        if (Has(visc, "hardcoded") || Has(visc, "type"))
            throw new NotSupportedException($"viscosity model {visc["hardcoded"] ?? visc["type"]}");
        Length sigma = lennardJones
            ? Length.FromMeter(D(visc["sigma_eta"]))
            : Length.FromMeter(0.809 / Math.Pow(D(reducing["rhomolar"]) / 1000.0, 1.0 / 3.0) / 1e9);
        Temperature eps = lennardJones ? K(visc["epsilon_over_k"]) : Temperature.FromKelvin(D(reducing["T"]) / 1.2593);

        JsonNode d = visc["dilute"] ?? throw new NotSupportedException("no dilute viscosity");
        ViscosityDilute dilute = Has(d, "hardcoded")
            ? S(d, "hardcoded") switch
            {
                "Ethane" => ViscosityDilute.Ethane,
                "Cyclohexane" => ViscosityDilute.Cyclohexane,
                "CarbonDioxideLaeseckeJPCRD2017" => ViscosityDilute.CarbonDioxideLaesecke2017,
                var other => throw new NotSupportedException("hardcoded dilute viscosity " + other),
            }
            : S(d, "type") switch
            {
                "collision_integral" => ViscosityDilute.CollisionIntegral(Arr(d["a"]), Arr(d["t"]), D(d["C"]), MolarMass.FromKilogramPerMole(D(d["molar_mass"])), sigma, eps),
                "kinetic_theory" => KineticTheory(),
                "powers_of_T" => ViscosityDilute.PowersOfT(Arr(d["a"]), Arr(d["t"])),
                "powers_of_Tr" => ViscosityDilute.PowersOfTr(Arr(d["a"]), Arr(d["t"]), K(d["T_reducing"])),
                "collision_integral_powers_of_Tstar" => ViscosityDilute.CollisionIntegralPowersOfTstar(Arr(d["a"]), Arr(d["t"]), K(d["T_reducing"]), D(d["C"])),
                var t => throw new NotSupportedException("dilute viscosity " + t),
            };

        ViscosityInitialDensity? initial = null;
        if (Has(visc, "initial_density"))
        {
            JsonNode i = visc["initial_density"]!;
            initial = S(i, "type") switch
            {
                "Rainwater-Friend" => ViscosityInitialDensity.RainwaterFriend(Arr(i["b"]), Arr(i["t"]), sigma, eps),
                "empirical" => ViscosityInitialDensity.Empirical(Arr(i["n"]), Arr(i["d"]), Arr(i["t"]), K(i["T_reducing"]), Molarity.FromMolesPerCubicMeter(D(i["rhomolar_reducing"]))),
                var t => throw new NotSupportedException("initial-density viscosity " + t),
            };
        }

        JsonNode h = visc["higher_order"] ?? throw new NotSupportedException("no higher-order viscosity");
        ViscosityHigherOrder higher;
        if (Has(h, "hardcoded"))
            higher = S(h, "hardcoded") switch
            {
                "Ethane" => ViscosityHigherOrder.Ethane,
                // CoolProp takes the triple point (EOS.STATES.sat_min_liquid.T), molar mass and gas constant from the EOS
                "CarbonDioxideLaeseckeJPCRD2017" => ViscosityHigherOrder.CarbonDioxideLaesecke2017(K(eos["STATES"]!["sat_min_liquid"]!["T"]),
                    MolarMass.FromKilogramPerMole(D(eos["molar_mass"])), MolarEntropy.FromJoulePerMoleKelvin(D(eos["gas_constant"]))),
                var x => throw new NotSupportedException("hardcoded higher-order viscosity " + x),
            };
        else if (S(h, "type") == "modified_Batschinski_Hildebrand")
            higher = ViscosityHigherOrder.ModifiedBatschinskiHildebrand(K(h["T_reduce"]), Molarity.FromMolesPerCubicMeter(D(h["rhomolar_reduce"])),
                Arr(h["a"]), Arr(h["d1"]), Arr(h["t1"]), Arr(h["gamma"]), Arr(h["l"]),
                Arr(h["f"]), Arr(h["d2"]), Arr(h["t2"]), Arr(h["g"]), Arr(h["h"]), Arr(h["p"]), Arr(h["q"]));
        else if (S(h, "type") == "friction_theory")
        {
            bool cubic = Has(h, "Aaaa") && Has(h, "Arrr");
            higher = ViscosityHigherOrder.FrictionTheory(K(h["T_reduce"]), D(h["c1"]), D(h["c2"]),
                Arr(h["Ai"]), Arr(h["Aa"]), I(h["Na"]), Arr(h["Ar"]), I(h["Nr"]), Arr(h["Aaa"]), I(h["Naa"]),
                Has(h, "Arr") ? Arr(h["Arr"]) : null, Has(h, "Adrdr") ? Arr(h["Adrdr"]) : null, I(h["Nrr"]),
                Has(h, "Aii") ? Arr(h["Aii"]) : null, Has(h, "Aii") ? I(h["Nii"]) : 0,
                cubic ? Arr(h["Arrr"]) : null, cubic ? I(h["Nrrr"]) : 0, cubic ? Arr(h["Aaaa"]) : null, cubic ? I(h["Naaa"]) : 0);
        }
        else
            throw new NotSupportedException("higher-order viscosity " + S(h, "type"));

        return new ViscosityModel(dilute, initial, higher);
    }

    private static ConductivityModel Conductivity(JsonNode cond, JsonNode reducing, ViscosityModel viscosity, out double? tRef)
    {
        if (cond is JsonArray ca)
            cond = ca[0]!;
        tRef = null;
        if (Has(cond, "hardcoded") || Has(cond, "type"))
            throw new NotSupportedException($"conductivity model {cond["hardcoded"] ?? cond["type"]}");

        JsonNode d = cond["dilute"] ?? throw new NotSupportedException("no dilute conductivity");
        ConductivityDilute dilute = Has(d, "hardcoded")
            ? S(d, "hardcoded") switch
            {
                "none" => ConductivityDilute.None,
                "Ethane" => ConductivityDilute.Ethane(viscosity.Dilute),
                "CarbonDioxideHuberJPCRD2016" => ConductivityDilute.CarbonDioxideHuber2016,
                var h => throw new NotSupportedException("hardcoded dilute conductivity " + h),
            }
            : S(d, "type") switch
            {
                "ratio_of_polynomials" => ConductivityDilute.RatioOfPolynomials(Arr(d["A"]), Arr(d["n"]), Arr(d["B"]), Arr(d["m"]), K(d["T_reducing"])),
                "eta0_and_poly" => ConductivityDilute.Eta0AndPoly(Arr(d["A"]), Arr(d["t"]), viscosity.Dilute),
                var t => throw new NotSupportedException("dilute conductivity " + t),
            };

        JsonNode r = cond["residual"] ?? throw new NotSupportedException("no residual conductivity");
        if (Has(r, "hardcoded"))
            throw new NotSupportedException("hardcoded residual conductivity " + S(r, "hardcoded"));
        ConductivityResidual residual = S(r, "type") switch
        {
            "polynomial" => ConductivityResidual.Polynomial(Arr(r["B"]), Arr(r["t"]), Arr(r["d"]), K(r["T_reducing"]), Density.FromKilogramPerCubicMeter(D(r["rhomass_reducing"]))),
            "polynomial_and_exponential" => ConductivityResidual.PolynomialAndExponential(Arr(r["A"]), Arr(r["t"]), Arr(r["d"]), Arr(r["gamma"]), Arr(r["l"])),
            var t => throw new NotSupportedException("residual conductivity " + t),
        };

        JsonNode c = cond["critical"] ?? throw new NotSupportedException("no critical conductivity");
        ConductivityCritical critical;
        if (Has(c, "hardcoded"))
            critical = S(c, "hardcoded") switch
            {
                "None" => ConductivityCritical.None,
                "Ammonia" => ConductivityCritical.Ammonia,
                "R123" => ConductivityCritical.R123,
                var h => throw new NotSupportedException("hardcoded critical conductivity " + h),
            };
        else if (S(c, "type") == "simplified_Olchowy_Sengers")
        {
            double tc = D(reducing["T"]);
            tRef = Has(c, "T_ref") ? D(c["T_ref"]) : 1.5 * tc;
            critical = ConductivityCritical.SimplifiedOlchowySengers(
                Temperature.FromKelvin(tc), Molarity.FromMolesPerCubicMeter(D(reducing["rhomolar"])), Pressure.FromPascal(D(reducing["p"])),
                qD: Has(c, "qD") ? D(c["qD"]) : 2e9,
                zeta0: Has(c, "zeta0") ? D(c["zeta0"]) : 1.94e-10,
                GAMMA: Has(c, "GAMMA") ? D(c["GAMMA"]) : 0.0496,
                gamma: Has(c, "gamma") ? D(c["gamma"]) : 1.239,
                R0: Has(c, "R0") ? D(c["R0"]) : 1.03,
                T_ref: Has(c, "T_ref") ? K(c["T_ref"]) : null);
        }
        else
            throw new NotSupportedException("critical conductivity " + S(c, "type"));

        return new ConductivityModel(dilute, residual, critical);
    }
}
