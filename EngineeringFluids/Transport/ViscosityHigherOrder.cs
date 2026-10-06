using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The higher-order (residual) viscosity contribution [Pa s]: CoolProp's TRANSPORT.viscosity.higher_order forms
/// (TransportRoutines::viscosity_higher_order_*; unchanged from CoolProp 6.4 to 8.0, which adds CO2's Laesecke-Muzny form).
/// </summary>
public sealed class ViscosityHigherOrder
{
    private enum Kind : byte { ModifiedBatschinskiHildebrand, FrictionTheory, Ethane, CarbonDioxideLaesecke2017 }

    private readonly Kind _kind;
    private readonly double _tReduce, _rhoReduce;

    // CO2 (Laesecke and Muzny 2017): the triple-point liquid viscosity eta_tL [Pa s]; _tReduce is the triple-point temperature
    private readonly double _etaTL;

    // modified Batschinski-Hildebrand
    private readonly PowerTerms? _s;              // sum a delta^d1 tau^t1 exp(gamma delta^l)
    private readonly PowerTerms? _f;              // sum f delta^d2 tau^t2 (null when every f is 0)
    private readonly PowerSum? _delta0Numerator;  // sum g tau^h
    private readonly PowerSum? _delta0Denominator; // sum p tau^q

    // friction theory
    private readonly FrictionTheoryData? _ft;

    private ViscosityHigherOrder(Kind kind, double tReduce, double rhoReduce)
    {
        _kind = kind;
        _tReduce = tReduce;
        _rhoReduce = rhoReduce;
    }

    private ViscosityHigherOrder(double tReduce, double rhoReduce, PowerTerms s, PowerTerms? f, PowerSum numerator, PowerSum denominator)
        : this(Kind.ModifiedBatschinskiHildebrand, tReduce, rhoReduce)
    {
        _s = s;
        _f = f;
        _delta0Numerator = numerator;
        _delta0Denominator = denominator;
    }

    private ViscosityHigherOrder(FrictionTheoryData ft) : this(Kind.FrictionTheory, ft.TReduce, double.NaN) => _ft = ft;

    /// <summary>
    /// "modified_Batschinski_Hildebrand": S + F (1/(delta0 - delta) - 1/delta0), with delta = rho/rhomolar_reduce,
    /// tau = T_reduce/T, S = sum a_i delta^d1_i tau^t1_i exp(gamma_i delta^l_i), F = sum f_i delta^d2_i tau^t2_i and
    /// delta0 = (sum g_i tau^h_i) / (sum p_i tau^q_i).
    /// </summary>
    /// <remarks>
    /// When every f_i is 0 the F term is skipped: it is then exactly 0 everywhere except at delta = delta0, where CoolProp
    /// computes 0 * infinity = NaN.
    /// </remarks>
    public static ViscosityHigherOrder ModifiedBatschinskiHildebrand(
        Temperature T_reduce, Molarity rhomolar_reduce,
        double[] a, double[] d1, double[] t1, double[] gamma, double[] l,
        double[] f, double[] d2, double[] t2,
        double[] g, double[] h,
        double[] p, double[] q)
    {
        ArgumentNullException.ThrowIfNull(f);
        bool anyF = false;
        foreach (double fi in f)
            anyF |= fi != 0;

        return new ViscosityHigherOrder(T_reduce.Kelvin, rhomolar_reduce.MolesPerCubicMeter,
            new PowerTerms(a, d1, t1, gamma, l, expOfX: true),
            anyF ? new PowerTerms(f, d2, t2) : null,
            new PowerSum(g, h),
            new PowerSum(p, q));
    }

    /// <summary>
    /// "friction_theory" (Quinones-Cisneros and Deiters): kappa_i pid + kappa_a pa + kappa_r deltapr + kappa_aa pa^2 +
    /// kappa_drdr deltapr^2 + kappa_rr pr^2 + kappa_ii pid^2 + kappa_rrr pr^3 + kappa_aaa pa^3, with the repulsive
    /// pressure pr = T dp/dT|rho, the attractive pa = p - pr and the ideal pid = rho R T, all in bar. Each A* array holds
    /// 3 coefficients; give either Arr or Adrdr (not both), and Aii/Nii and Arrr/Aaaa/Nrrr/Naaa only when the fluid file has them.
    /// </summary>
    public static ViscosityHigherOrder FrictionTheory(
        Temperature T_reduce, double c1, double c2,
        double[] Ai, double[] Aa, int Na, double[] Ar, int Nr, double[] Aaa, int Naa,
        double[]? Arr, double[]? Adrdr, int Nrr,
        double[]? Aii = null, int Nii = 0,
        double[]? Arrr = null, int Nrrr = 0, double[]? Aaaa = null, int Naaa = 0)
    {
        if ((Arr is null) == (Adrdr is null))
            throw new ArgumentException("Give exactly one of Arr and Adrdr (as CoolProp requires).");
        return new ViscosityHigherOrder(new FrictionTheoryData(T_reduce.Kelvin, c1, c2, Ai, Aa, Na, Ar, Nr, Aaa, Naa, Arr, Adrdr, Nrr,
                                                               Aii, Nii, Arrr, Nrrr, Aaaa, Naaa));
    }

    /// <summary>"hardcoded": "Ethane" - Friend, Ingham and Ely, JPCRD 20 (1991) 275 (TransportRoutines::viscosity_ethane_higher_order_hardcoded)</summary>
    public static ViscosityHigherOrder Ethane { get; } = new(Kind.Ethane, 305.33, 6870);

    // Laesecke and Muzny 2017: the triple-point liquid density [kg/m3] and the Eq. 8 constants
    private const double CarbonDioxideRhoTL = 1178.53;
    private const double CarbonDioxideC1 = 0.360603235428487, CarbonDioxideC2 = 0.121550806591497, CarbonDioxideGamma = 8.06282737481277;

    /// <summary>
    /// "hardcoded": "CarbonDioxideLaeseckeJPCRD2017" - Laesecke and Muzny, JPCRD 46 (2017) 013107, Eqs. 8-9
    /// (TransportRoutines::viscosity_CO2_higher_order_hardcoded_LaeseckeJPCRD2017, CoolProp 8.0):
    /// eta_tL (c1 Tr rhor^3 + (rhor^2 + rhor^gamma) / (Tr - c2)), Tr = T/T_triple, rhor = rho_mass / 1178.53 kg/m3, with
    /// eta_tL = rho_tL^(2/3) sqrt(R T_triple) / (M^(1/6) 84446887.43579945). CoolProp takes T_triple, R and M from the EOS.
    /// </summary>
    /// <param name="tripleTemperature">The EOS's triple-point temperature (CoolProp's Ttriple: EOS.STATES.sat_min_liquid.T)</param>
    /// <param name="eosMolarMass">The EOS's molar mass</param>
    /// <param name="gasConstant">The EOS's gas constant</param>
    public static ViscosityHigherOrder CarbonDioxideLaesecke2017(Temperature tripleTemperature, MolarMass eosMolarMass, MolarEntropy gasConstant)
    {
        double Tt = tripleTemperature.Kelvin;
        // Eq. 9, as CoolProp writes it (it evaluates this on every call; it depends on the EOS's constants only)
        double eta_tL = Math.Pow(CarbonDioxideRhoTL, 2.0 / 3.0) * Math.Sqrt(gasConstant.JoulePerMoleKelvin * Tt)
                        / (Math.Pow(eosMolarMass.KilogramPerMole, 1.0 / 6.0) * 84446887.43579945);
        return new ViscosityHigherOrder(Tt, eta_tL);
    }

    private ViscosityHigherOrder(double tripleTemperature, double etaTL) : this(Kind.CarbonDioxideLaesecke2017, tripleTemperature, double.NaN)
        => _etaTL = etaTL;

    // Ethane: 15.977 sum1/(1 + sum2) / 1e6, sum = g delta^r tau^s, terms 1..9 and 10..11
    private static readonly PowerTerms EthaneSum1 = new(
        [0.47177003, -0.23950311, 0.39808301, -0.27343335, 0.35192260, -0.21101308, -0.00478579, 0.07378129, -0.030435255],
        [1, 1, 2, 2, 2, 3, 3, 4, 4],
        [0, 1, 0, 1, 1.5, 0, 2, 0, 1]);
    private static readonly PowerTerms EthaneSum2 = new([-0.30435286, 0.001215675], [1, 1], [0, 1]);

    /// <summary>The contribution [Pa s] at the state</summary>
    public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
    {
        switch (_kind)
        {
            case Kind.ModifiedBatschinskiHildebrand:
            {
                double delta = state.MolarDensity / _rhoReduce, tau = _tReduce / state.Temperature;
                double S = _s!.Evaluate(delta, tau);
                if (_f is null)
                    return S;
                double F = _f.Evaluate(delta, tau);
                double delta0 = _delta0Numerator!.Evaluate(tau) / _delta0Denominator!.Evaluate(tau);
                return S + F * (1 / (delta0 - delta) - 1 / delta0);
            }
            case Kind.FrictionTheory:
                return _ft!.Evaluate(in state);
            case Kind.Ethane:
            {
                double tau = 305.33 / state.Temperature, delta = state.MolarDensity / 6870;
                double sum1 = EthaneSum1.Evaluate(delta, tau);
                double sum2 = EthaneSum2.Evaluate(delta, tau);
                return 15.977 * sum1 / (1 + sum2) / 1e6;
            }
            case Kind.CarbonDioxideLaesecke2017:
            {
                // Eq. 8, expression for expression (Math.Pow, as CoolProp's pow, for the integer powers too)
                double Tr = state.Temperature / _tReduce, rhor = state.MassDensity / CarbonDioxideRhoTL;
                return _etaTL * (CarbonDioxideC1 * Tr * Math.Pow(rhor, 3) + (Math.Pow(rhor, 2) + Math.Pow(rhor, CarbonDioxideGamma)) / (Tr - CarbonDioxideC2));
            }
            default:
                throw new InvalidOperationException($"Unknown higher-order viscosity form {_kind}.");
        }
    }

    private sealed class FrictionTheoryData
    {
        public readonly double TReduce;
        private readonly double _c1, _c2;
        private readonly double[] _ai, _aa, _ar, _aaa;
        private readonly double[]? _arr, _adrdr, _aii, _arrr, _aaaa;
        private readonly int _na, _nr, _naa, _nrr, _nii, _nrrr, _naaa;

        public FrictionTheoryData(double tReduce, double c1, double c2,
            double[] ai, double[] aa, int na, double[] ar, int nr, double[] aaa, int naa,
            double[]? arr, double[]? adrdr, int nrr, double[]? aii, int nii, double[]? arrr, int nrrr, double[]? aaaa, int naaa)
        {
            TReduce = tReduce;
            _c1 = c1;
            _c2 = c2;
            _ai = Three(ai, nameof(ai));
            _aa = Three(aa, nameof(aa));
            _ar = Three(ar, nameof(ar));
            _aaa = Three(aaa, nameof(aaa));
            _arr = arr is null ? null : Three(arr, nameof(arr));
            _adrdr = adrdr is null ? null : Three(adrdr, nameof(adrdr));
            _aii = aii is null ? null : Three(aii, nameof(aii));
            // CoolProp uses the cubic terms only when both are given
            bool cubic = arrr is not null && aaaa is not null;
            _arrr = cubic ? Three(arrr!, nameof(arrr)) : null;
            _aaaa = cubic ? Three(aaaa!, nameof(aaaa)) : null;
            _na = na;
            _nr = nr;
            _naa = naa;
            _nrr = nrr;
            _nii = nii;
            _nrrr = nrrr;
            _naaa = naaa;
        }

        private static double[] Three(double[] a, string name)
        {
            ArgumentNullException.ThrowIfNull(a, name);
            if (a.Length != 3)
                throw new ArgumentException($"{name} must have 3 coefficients.", name);
            return (double[])a.Clone();
        }

        // tau^N for CoolProp's integer exponents (pow(double, int))
        private static double PowN(double x, int n) => n >= 0 ? PowerPlan.IntPow(x, n) : 1.0 / PowerPlan.IntPow(x, -n);

        public double Evaluate<TState>(in TState state) where TState : struct, ITransportState
        {
            double T = state.Temperature;
            double tau = TReduce / T, kii = 0, krrr = 0, kaaa = 0, krr, kdrdr;

            double psi1 = Math.Exp(tau) - _c1;
            double psi2 = Math.Exp(tau * tau) - _c2;

            double ki = (_ai[0] + _ai[1] * psi1 + _ai[2] * psi2) * tau;

            double ka = (_aa[0] + _aa[1] * psi1 + _aa[2] * psi2) * PowN(tau, _na);
            double kr = (_ar[0] + _ar[1] * psi1 + _ar[2] * psi2) * PowN(tau, _nr);
            double kaa = (_aaa[0] + _aaa[1] * psi1 + _aaa[2] * psi2) * PowN(tau, _naa);
            if (_arr is null)
            {
                double[] adrdr = _adrdr!;
                krr = 0;
                kdrdr = (adrdr[0] + adrdr[1] * psi1 + adrdr[2] * psi2) * PowN(tau, _nrr);
            }
            else
            {
                krr = (_arr[0] + _arr[1] * psi1 + _arr[2] * psi2) * PowN(tau, _nrr);
                kdrdr = 0;
            }
            if (_aii is not null)
                kii = (_aii[0] + _aii[1] * psi1 + _aii[2] * psi2) * PowN(tau, _nii);
            if (_arrr is not null && _aaaa is not null)
            {
                krrr = (_arrr[0] + _arrr[1] * psi1 + _arrr[2] * psi2) * PowN(tau, _nrrr);
                kaaa = (_aaaa[0] + _aaaa[1] * psi1 + _aaaa[2] * psi2) * PowN(tau, _naaa);
            }

            double p = state.Pressure / 1e5;                  // bar
            double pr = T * state.DpDTConstantDensity / 1e5; // bar
            double pa = p - pr;                              // bar
            double pid = state.MolarDensity * state.GasConstant * T / 1e5; // bar
            double deltapr = pr - pid;

            return ka * pa + kr * deltapr + ki * pid + kaa * pa * pa + kdrdr * deltapr * deltapr + krr * pr * pr + kii * pid * pid
                   + krrr * pr * pr * pr + kaaa * pa * pa * pa; // Pa s
        }
    }
}
