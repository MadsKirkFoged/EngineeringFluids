using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Terms;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.Json.Nodes;

namespace TestProject;

// Builds the generic Helmholtz term classes and the melting line straight from a CoolProp fluid file (EOS[0].alpha0,
// EOS[0].alphar, ANCILLARIES.melting_line) - the same mapping Tools/FluidCodegen.cs writes out as C#. Lets the tests check
// every CoolProp fluid whose terms the generic classes cover, not only the ones EngineeringFluids carries. Throws
// NotSupportedException for a term they do not cover (GaoB, Lemmon2005, CP0 forms, ...).
internal sealed class CoolPropEosJson
{
    public required double ReducingT { get; init; }
    public required double ReducingRhomolar { get; init; }
    public required double Ttriple { get; init; }
    public required double Tmax { get; init; }
    public required double Pmax { get; init; }

    private readonly List<Func<double, double, double, IdealDerivatives>> _ideal = new();
    private ResidualPowerTerms _power = null!;
    private ResidualGaussianTerms? _gaussian;
    private ResidualNonAnalyticTerms? _nonAnalytic;

    /// <summary>ANCILLARIES.melting_line, or null when the file has none</summary>
    public MeltingLine? Melting { get; private init; }

    public static CoolPropEosJson Build(string json)
    {
        JsonNode root = JsonNode.Parse(json)!;
        if (root is JsonArray array)
            root = array[0]!;
        JsonNode eos = root["EOS"]![0]!;
        JsonNode reducing = eos["STATES"]!["reducing"]!;

        var model = new CoolPropEosJson
        {
            ReducingT = D(reducing["T"]),
            ReducingRhomolar = D(reducing["rhomolar"]),
            Ttriple = D(eos["STATES"]!["sat_min_liquid"]!["T"]),
            Tmax = D(eos["T_max"]),
            Pmax = D(eos["p_max"]),
            Melting = root["ANCILLARIES"]?["melting_line"] is JsonNode melting ? MeltingLineOf(melting) : null,
        };

        // alpha0, in CoolProp's order of summation: lead, offset, ln(tau), power, Planck-Einstein
        JsonObject[] alpha0 = eos["alpha0"]!.AsArray().Select(x => x!.AsObject()).ToArray();
        foreach (JsonObject t in alpha0)
        {
            string type = S(t, "type");
            if (type is not ("IdealGasHelmholtzLead" or "IdealGasHelmholtzEnthalpyEntropyOffset" or "IdealGasHelmholtzLogTau"
                or "IdealGasHelmholtzPower" or "IdealGasHelmholtzPlanckEinstein"))
                throw new NotSupportedException("alpha0 term " + type);
        }
        foreach (JsonObject t in alpha0.Where(t => S(t, "type") == "IdealGasHelmholtzLead"))
            model._ideal.Add(new IdealLeadTerm(D(t["a1"]), D(t["a2"])).Evaluate);
        foreach (JsonObject t in alpha0.Where(t => S(t, "type") == "IdealGasHelmholtzEnthalpyEntropyOffset"))
            model._ideal.Add(new IdealEnthalpyEntropyOffsetTerm(D(t["a1"]), D(t["a2"]), S(t, "reference")).Evaluate);
        foreach (JsonObject t in alpha0.Where(t => S(t, "type") == "IdealGasHelmholtzLogTau"))
            model._ideal.Add(new IdealLogTauTerm(D(t["a"])).Evaluate);
        foreach (JsonObject t in alpha0.Where(t => S(t, "type") == "IdealGasHelmholtzPower"))
            model._ideal.Add(new IdealPowerTerms(Arr(t["n"]), Arr(t["t"])).Evaluate);
        JsonObject[] planckEinstein = alpha0.Where(t => S(t, "type") == "IdealGasHelmholtzPlanckEinstein").ToArray();
        if (planckEinstein.Length > 0)
            model._ideal.Add(new IdealPlanckEinsteinTerms(Concat(planckEinstein, "n"), Concat(planckEinstein, "t")).Evaluate);

        // alphaR: the power and Gaussian blocks append to one set each (CoolProp's GenExp), at most one non-analytic block
        JsonObject[] alphar = eos["alphar"]!.AsArray().Select(x => x!.AsObject()).ToArray();
        foreach (JsonObject t in alphar)
        {
            if (S(t, "type") is not ("ResidualHelmholtzPower" or "ResidualHelmholtzGaussian" or "ResidualHelmholtzNonAnalytic"))
                throw new NotSupportedException("alphar term " + S(t, "type"));
        }
        JsonObject[] power = alphar.Where(t => S(t, "type") == "ResidualHelmholtzPower").ToArray();
        JsonObject[] gaussian = alphar.Where(t => S(t, "type") == "ResidualHelmholtzGaussian").ToArray();
        JsonObject? nonAnalytic = alphar.SingleOrDefault(t => S(t, "type") == "ResidualHelmholtzNonAnalytic");
        model._power = new ResidualPowerTerms(Concat(power, "n"), Ints(power, "d"), Concat(power, "t"), Ints(power, "l"));
        if (gaussian.Length > 0)
            model._gaussian = new ResidualGaussianTerms(Concat(gaussian, "n"), Ints(gaussian, "d"), Concat(gaussian, "t"), Concat(gaussian, "eta"),
                Concat(gaussian, "epsilon"), Concat(gaussian, "beta"), Concat(gaussian, "gamma"));
        if (nonAnalytic is not null)
            model._nonAnalytic = new ResidualNonAnalyticTerms(Arr(nonAnalytic["n"]), Arr(nonAnalytic["a"]), Arr(nonAnalytic["b"]),
                Arr(nonAnalytic["beta"]), Arr(nonAnalytic["A"]), Arr(nonAnalytic["B"]), Arr(nonAnalytic["C"]), Arr(nonAnalytic["D"]));
        return model;
    }

    public void Evaluate(double delta, double tau, out IdealDerivatives ideal, out ResidualDerivatives residual)
    {
        double lnTau = Math.Log(tau);
        double v = 0, d1 = 0, d2 = 0;
        foreach (var term in _ideal)
        {
            IdealDerivatives i = term(delta, tau, lnTau);
            v += i.Value;
            d1 += i.dTau;
            d2 += i.dTau2;
        }
        ideal = new IdealDerivatives(v, d1, d2);

        var parts = new List<ResidualDerivatives> { _power.Evaluate(delta, tau, lnTau) };
        if (_gaussian is not null)
            parts.Add(_gaussian.Evaluate(delta, tau, lnTau));
        if (_nonAnalytic is not null)
            parts.Add(_nonAnalytic.Evaluate(delta, tau, lnTau));
        residual = new ResidualDerivatives(parts.Sum(x => x.Value), parts.Sum(x => x.dDelta), parts.Sum(x => x.dTau),
            parts.Sum(x => x.dDelta2), parts.Sum(x => x.dTau2), parts.Sum(x => x.dDeltadTau));
    }

    // The isotherm path of every residual part: tau-only factors once, then alphaR and its delta derivatives
    public void IsothermResidualDelta(double tau, double delta, out double value, out double dDelta, out double dDelta2)
    {
        double lnTau = Math.Log(tau);
        value = dDelta = dDelta2 = 0;

        var cache = new double[_power.IsothermLength];
        _power.Isotherm(tau, lnTau, cache);
        _power.ResidualDelta(delta, cache, out double v, out double d1, out double d2);
        value += v; dDelta += d1; dDelta2 += d2;

        if (_gaussian is not null)
        {
            cache = new double[_gaussian.IsothermLength];
            _gaussian.Isotherm(tau, lnTau, cache);
            _gaussian.ResidualDelta(delta, cache, out v, out d1, out d2);
            value += v; dDelta += d1; dDelta2 += d2;
        }
        if (_nonAnalytic is not null)
        {
            cache = new double[_nonAnalytic.IsothermLength];
            _nonAnalytic.Isotherm(tau, lnTau, cache);
            _nonAnalytic.ResidualDelta(delta, cache, out v, out d1, out d2);
            value += v; dDelta += d1; dDelta2 += d2;
        }
    }

    private static MeltingLine MeltingLineOf(JsonNode melting)
    {
        string type = S(melting, "type");
        MeltingLine.Part[] parts = melting["parts"]!.AsArray().Select(p => type == "Simon"
            ? new MeltingLine.Part(D(p!["T_0"]), D(p["p_0"]), D(p["T_min"]), D(p["T_max"]), [D(p["a"])], [D(p["c"])])
            : new MeltingLine.Part(D(p!["T_0"]), D(p["p_0"]), D(p["T_min"]), D(p["T_max"]), Arr(p["a"]), Arr(p["t"]))).ToArray();
        return type switch
        {
            "Simon" => new MeltingLine(MeltingLine.Form.Simon, parts),
            "polynomial_in_Tr" => new MeltingLine(MeltingLine.Form.PolynomialInTr, parts),
            "polynomial_in_Theta" => new MeltingLine(MeltingLine.Form.PolynomialInTheta, parts),
            _ => throw new NotSupportedException("melting line " + type),
        };
    }

    private static string S(JsonNode n, string key) => n[key]!.GetValue<string>();
    private static double D(JsonNode? n) => n!.GetValue<double>();
    private static double[] Arr(JsonNode? n) => n!.AsArray().Select(x => x!.GetValue<double>()).ToArray();
    private static double[] Concat(JsonObject[] blocks, string key) => blocks.SelectMany(b => Arr(b[key])).ToArray();

    private static int[] Ints(JsonObject[] blocks, string key) => Concat(blocks, key).Select(x =>
        x == Math.Floor(x) && x >= 0 && x <= 31 ? (int)x : throw new NotSupportedException($"{key} = {x} is not an integer in 0..31")).ToArray();
}
