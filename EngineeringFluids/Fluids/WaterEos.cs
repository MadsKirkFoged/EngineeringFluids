using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Terms;
using System;
using System.Runtime.CompilerServices;

namespace EngineeringFluids.Fluids;

/// <summary>
/// IAPWS-95 (Wagner and Pruss 2002) as CoolProp has it: the coefficients of CoolProp's Water.json, evaluated by the
/// generic Helmholtz term classes (<see cref="Helmholtz.Terms"/>).
/// </summary>
/// <remarks>
/// alpha0: lead + 3.00632 ln(tau) + 5 Planck-Einstein terms. alphaR: 51 power terms (l = 0..6, t from -0.5 to 50),
/// 3 Gaussian terms and the 2 non-analytic critical-region terms. The reference state is IAPWS-95's own (u = s = 0
/// for the saturated liquid at the triple point); CoolProp applies no offset for water either.
/// </remarks>
public static class WaterEos
{
    // ---------------------------
    // Ideal part
    // ---------------------------
    private static readonly IdealLeadTerm Lead = new(a1: -8.3204464837497, a2: 6.6832105275932);

    private static readonly IdealLogTauTerm LogTau = new(a: 3.00632);

    private static readonly IdealPlanckEinsteinTerms PlanckEinstein = new(
        n: [0.012436, 0.97315, 1.2795, 0.96956, 0.24873],
        t: [1.28728967, 3.53734222, 7.74073708, 9.24437796, 27.5075105]);

    // ---------------------------
    // Residual part
    // ---------------------------

    // n[0] is the official IAPWS-95 value, as current CoolProp has it. The CoolProp in SharpFluids 3.0.510 (6.4.2dev)
    // has 0.0125335479355233 - 2.4e-14 relative, far below anything the properties resolve.
    private static readonly ResidualPowerTerms Power = new(
        n: [0.012533547935523, 7.8957634722828, -8.7803203303561, 0.31802509345418, -0.26145533859358, -0.0078199751687981,
            0.0088089493102134, -0.66856572307965, 0.20433810950965, -6.6212605039687e-05, -0.19232721156002, -0.25709043003438,
            0.16074868486251, -0.040092828925807, 3.9343422603254e-07, -7.5941377088144e-06, 0.00056250979351888, -1.5608652257135e-05,
            1.1537996422951e-09, 3.6582165144204e-07, -1.3251180074668e-12, -6.2639586912454e-10, -0.10793600908932, 0.017611491008752,
            0.22132295167546, -0.40247669763528, 0.58083399985759, 0.0049969146990806, -0.031358700712549, -0.74315929710341,
            0.4780732991548, 0.020527940895948, -0.13636435110343, 0.014180634400617, 0.0083326504880713, -0.029052336009585,
            0.038615085574206, -0.020393486513704, -0.0016554050063734, 0.0019955571979541, 0.00015870308324157, -1.638856834253e-05,
            0.043613615723811, 0.034994005463765, -0.076788197844621, 0.022446277332006, -6.2689710414685e-05, -5.5711118565645e-10,
            -0.19905718354408, 0.31777497330738, -0.11841182425981],
        d: [1, 1, 1, 2, 2, 3, 4, 1, 1, 1, 2, 2, 3, 4, 4, 5, 7, 9, 10, 11, 13, 15, 1, 2, 2, 2, 3, 4, 4, 4, 5, 6, 6, 7, 9, 9, 9, 9, 9,
            10, 10, 12, 3, 4, 4, 5, 14, 3, 6, 6, 6],
        t: [-0.5, 0.875, 1, 0.5, 0.75, 0.375, 1, 4, 6, 12, 1, 5, 4, 2, 13, 9, 3, 4, 11, 4, 13, 1, 7, 1, 9, 10, 10, 3, 7, 10, 10, 6,
            10, 10, 1, 2, 3, 4, 8, 6, 9, 8, 16, 22, 23, 23, 10, 50, 44, 46, 50],
        l: [0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
            2, 2, 2, 3, 3, 3, 3, 4, 6, 6, 6, 6]);

    private static readonly ResidualGaussianTerms Gaussian = new(
        n: [-31.306260323435, 31.546140237781, -2521.3154341695],
        d: [3, 3, 3],
        t: [0, 1, 4],
        eta: [20, 20, 20],
        epsilon: [1, 1, 1],
        beta: [150, 150, 250],
        gamma: [1.21, 1.21, 1.25]);

    private static readonly ResidualNonAnalyticTerms NonAnalytic = new(
        n: [-0.14874640856724, 0.31806110878444],
        a: [3.5, 3.5],
        b: [0.85, 0.95],
        beta: [0.3, 0.3],
        capitalA: [0.32, 0.32],
        capitalB: [0.2, 0.2],
        capitalC: [28, 32],
        capitalD: [700, 800]);

    // The isotherm buffer: 31 power coefficients (one per distinct (l, d)), 3 Gaussian and 3 non-analytic tau factors
    private const int IsothermLength = 37;
    private static readonly int GaussianOffset = Power.IsothermLength;
    private static readonly int NonAnalyticOffset = GaussianOffset + Gaussian.IsothermLength;
    private static readonly int CheckedIsothermLength = NonAnalyticOffset + NonAnalytic.IsothermLength == IsothermLength
        ? IsothermLength
        : throw new InvalidOperationException($"WaterEos.IsothermLength must be {NonAnalyticOffset + NonAnalytic.IsothermLength}.");

    public static void Evaluate(double delta, double tau, double lnTau, out IdealDerivatives ideal, out ResidualDerivatives residual)
    {
        IdealDerivatives lead = Lead.Evaluate(delta, tau, lnTau);
        IdealDerivatives logTau = LogTau.Evaluate(delta, tau, lnTau);
        IdealDerivatives planckEinstein = PlanckEinstein.Evaluate(delta, tau, lnTau);

        ResidualDerivatives power = Power.Evaluate(delta, tau, lnTau);
        ResidualDerivatives gaussian = Gaussian.Evaluate(delta, tau, lnTau);
        ResidualDerivatives nonAnalytic = NonAnalytic.Evaluate(delta, tau, lnTau);

        ideal = new IdealDerivatives(
            lead.Value + logTau.Value + planckEinstein.Value,
            lead.dTau + logTau.dTau + planckEinstein.dTau,
            lead.dTau2 + logTau.dTau2 + planckEinstein.dTau2);

        residual = new ResidualDerivatives(
            power.Value + gaussian.Value + nonAnalytic.Value,
            power.dDelta + gaussian.dDelta + nonAnalytic.dDelta,
            power.dTau + gaussian.dTau + nonAnalytic.dTau,
            power.dDelta2 + gaussian.dDelta2 + nonAnalytic.dDelta2,
            power.dTau2 + gaussian.dTau2 + nonAnalytic.dTau2,
            power.dDeltadTau + gaussian.dDeltadTau + nonAnalytic.dDeltadTau);
    }

    [InlineArray(IsothermLength)]
    private struct IsothermBuffer
    {
        private double _element0;
    }

    /// <summary>The tau-only factors of the residual part at one temperature; evaluates alphaR and its delta derivatives along that isotherm.</summary>
    public readonly struct Isotherm
    {
        private readonly IsothermBuffer _cache;

        public Isotherm(double tau, double lnTau)
        {
            Span<double> cache = _cache;
            Power.Isotherm(tau, lnTau, cache);
            Gaussian.Isotherm(tau, lnTau, cache.Slice(GaussianOffset));
            NonAnalytic.Isotherm(tau, lnTau, cache.Slice(NonAnalyticOffset, CheckedIsothermLength - NonAnalyticOffset));
        }

        public void ResidualDelta(double delta, out double dDelta, out double dDelta2)
            => ResidualDelta(delta, out _, out dDelta, out dDelta2);

        public void ResidualDelta(double delta, out double value, out double dDelta, out double dDelta2)
        {
            ReadOnlySpan<double> cache = _cache;
            Power.ResidualDelta(delta, cache, out double v0, out double d10, out double d20);
            Gaussian.ResidualDelta(delta, cache.Slice(GaussianOffset), out double v1, out double d11, out double d21);
            NonAnalytic.ResidualDelta(delta, cache.Slice(NonAnalyticOffset), out double v2, out double d12, out double d22);

            value = v0 + v1 + v2;
            dDelta = d10 + d11 + d12;
            dDelta2 = d20 + d21 + d22;
        }
    }
}
