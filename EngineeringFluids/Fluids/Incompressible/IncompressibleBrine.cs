using EngineeringUnits.Fast;
using System;
using static EngineeringFluids.Helmholtz.Phase;

namespace EngineeringFluids.Fluids;

/// <summary>
/// The state of a brine - a water solution at a fixed mass fraction - described the way CoolProp's incompressible
/// backend (INCOMP) does: density, heat capacity, viscosity, conductivity and freezing point are polynomial fits in
/// temperature and mass fraction, and the liquid is incompressible (density does not depend on pressure).
/// <see cref="PropyleneGlycolAqueous"/> (CoolProp's MPG), <see cref="EthyleneGlycolAqueous"/> (MEG) and
/// <see cref="MelinderPropyleneGlycolAqueous"/> (MPG2) are this class for their data.
/// </summary>
/// <remarks>
/// <para>
/// The properties are CoolProp 6.4.2dev's (the CoolProp in SharpFluids 3.0.510), computed with the same operations in
/// the same order, so they agree with it to the last bit or two. Enthalpy and entropy are CoolProp's too: h is the
/// integral of cp over temperature plus p·(∂h/∂p)_T = p·(v - T (∂v/∂T)_p), s the integral of cp/T plus
/// p·(∂s/∂p)_T = -p·(∂v/∂T)_p, both zero at 20 °C and 101325 Pa (CoolProp's reference state for incompressibles,
/// at the brine's own mass fraction). The internal energy is h - p/ρ, and Cv = Cp.
/// </para>
/// <para>
/// Updates: <see cref="UpdatePT(Pressure, Temperature)"/>, <see cref="UpdatePH"/>, <see cref="UpdatePS"/> and
/// <see cref="UpdateDP"/> - the input pairs CoolProp's INCOMP backend takes. Like CoolProp, every state must be
/// within the fit's range: between <see cref="LimitTemperatureMin"/> and <see cref="LimitTemperatureMax"/>, not below
/// the freezing point <see cref="T_freeze"/>, and at a pressure of at least 0 Pa. A brine has no vapor phase, no
/// Helmholtz energy and no molar mass: the two-phase updates, the Helmholtz members (Tau, Delta, Alpha*), the molar
/// properties, fugacity, sound speed, surface tension and the saturation and critical properties throw
/// <see cref="NotSupportedException"/>, as CoolProp's INCOMP backend refuses them.
/// </para>
/// <para>
/// Threads: once a state is set, any number of threads may read properties of the same instance at the same time.
/// Changing the state must not overlap with anything else on that instance.
/// </para>
/// </remarks>
public abstract class IncompressibleBrine : IEngineeringFluid
{
    // CoolProp's reference state for incompressibles (IncompressibleBackend::set_reference_state's defaults):
    // h = 0 and s = 0 at 20 °C and 101325 Pa, at the brine's mass fraction
    private const double ReferenceTemperature = 20 + 273.15;
    private const double ReferencePressure = 101325;

    private readonly IncompressibleBrineData _data;
    private readonly double _massFraction;

    // The temperature polynomials at this mass fraction (see IncompressibleBrineData): coefficients of (T - Tbase)^i
    private readonly double[] _rho;      // density
    private readonly double[] _drhoDT;   // dρ/dT
    private readonly double[] _cp;       // specific heat
    private readonly double[] _cpDT;     // ∫cp dT, the temperature part of h
    private readonly double[] _k;        // conductivity (or its log)
    private readonly double[] _mu;       // viscosity (or its log)
    private readonly bool _kExp, _muExp;

    // ∫cp/T dT (the temperature part of s) is CoolProp's Polynomial2DFrac::fracIntCentral: sum_j cp_j D_j(T), with
    // D_j(T) = (-1)^j ln(T) Tbase^j + sum_{k<j} [C(j,k) (-1)^k / (j-k)] T^(j-k) Tbase^k. The T-independent factors:
    private readonly double[] _signJ;          // (-1)^j
    private readonly double[] _tbasePow;       // Tbase^k
    private readonly double[][] _fracFactor;   // C(j,k) (-1)^k / (j-k)

    private readonly double _tFreeze;
    private readonly double _tLow;              // the lowest valid temperature: max(Tmin, T_freeze)
    private readonly double _hRawRef, _sRawRef; // CoolProp's hmass_ref and smass_ref: the raw h and s at the reference state
    private readonly double _cpRef;             // cp at the reference temperature (the flashes' first guess)

    // The state (NaN until the first update)
    private double _T = double.NaN, _p = double.NaN, _dT = double.NaN;

    // Properties of the state, computed on first read (NaN = not yet). A value is its own flag: threads that race to
    // fill one compute the same bits.
    private double _rhoValue = double.NaN, _drhoValue = double.NaN, _cpValue = double.NaN, _hValue = double.NaN,
        _sValue = double.NaN, _kValue = double.NaN, _muValue = double.NaN;

    private protected IncompressibleBrine(IncompressibleBrineData data, double massFraction)
    {
        _data = data;

        // CoolProp's IncompressibleFluid::checkX
        if (!(massFraction >= data.MassFractionMin && massFraction <= data.MassFractionMax))
            throw new ArgumentOutOfRangeException(nameof(massFraction),
                $"{data.Name} ({data.Description}): the mass fraction must be between {data.MassFractionMin} and {data.MassFractionMax} (kg/kg, e.g. 0.3 for 30 %); got {massFraction}.");
        _massFraction = massFraction;

        _rho = data.Rows(data.Density, massFraction);
        _drhoDT = data.DerivativeRows(data.Density, massFraction);
        _cp = data.Rows(data.SpecificHeat, massFraction);
        _cpDT = data.IntegralRows(data.SpecificHeat, massFraction);
        _k = data.Rows(data.Conductivity, massFraction);
        _mu = data.Rows(data.Viscosity, massFraction);
        _kExp = data.ConductivityForm == IncompressibleBrineData.Form.ExpPolynomial;
        _muExp = data.ViscosityForm == IncompressibleBrineData.Form.ExpPolynomial;

        int m = _cp.Length;
        _signJ = new double[m];
        _tbasePow = new double[m];
        _fracFactor = new double[m][];
        for (int j = 0; j < m; j++)
        {
            _signJ[j] = Math.Pow(-1.0, j);
            _tbasePow[j] = Math.Pow(data.Tbase, j);
            _fracFactor[j] = new double[j];
            for (int k = 0; k < j; k++)
                _fracFactor[j][k] = Binomial(j, k) * Math.Pow(-1.0, k) / (j - k);
        }

        _tFreeze = data.FreezingTemperatureAt(massFraction);
        _tLow = Math.Max(data.Tmin, _tFreeze);
        _hRawRef = RawEnthalpy(ReferenceTemperature, ReferencePressure);
        _sRawRef = RawEntropy(ReferenceTemperature, ReferencePressure);
        _cpRef = Horner(_cp, ReferenceTemperature - data.Tbase);
    }

    // ---------------------------
    // The brine
    // ---------------------------

    /// <summary>CoolProp's name for the brine (its INCOMP fluid), e.g. "MPG"</summary>
    public string Name => _data.Name;

    /// <summary>CoolProp's description of the brine, e.g. "Propylene Glycol - aq"</summary>
    public string Description => _data.Description;

    /// <summary>The mass fraction of the solute (glycol) in the solution, kg/kg (0.3 is 30 % by mass)</summary>
    public double MassFraction => _massFraction;

    /// <summary>The lowest mass fraction the brine's data covers (kg/kg)</summary>
    public double MassFractionMin => _data.MassFractionMin;

    /// <summary>The highest mass fraction the brine's data covers (kg/kg)</summary>
    public double MassFractionMax => _data.MassFractionMax;

    public override string ToString() => $"{_data.Name} {_massFraction * 100} % ({_data.Description})";

    // ---------------------------
    // State
    // ---------------------------

    /// <summary>The temperature. Setting it moves the state to that temperature at the current pressure (an <see cref="UpdatePT(Pressure, Temperature)"/>).</summary>
    public Temperature Temperature
    {
        get => Temperature.FromKelvin(_T);
        set => UpdatePT(CurrentPressure(nameof(Temperature)), value);
    }

    /// <summary>The density. Setting it moves the state to that density at the current pressure (an <see cref="UpdateDP"/>).</summary>
    public Density Density
    {
        get => Density.FromKilogramPerCubicMeter(Rho);
        set => UpdateDP(value, CurrentPressure(nameof(Density)));
    }

    public Pressure Pressure => Pressure.FromPascal(_p);

    /// <summary>CoolProp's enthalpy: ∫cp dT + p·(v - T (∂v/∂T)_p), zero at 20 °C and 101325 Pa</summary>
    public Enthalpy Enthalpy => Enthalpy.FromJoulePerKilogram(H);

    /// <summary>CoolProp's entropy: ∫cp/T dT - p·(∂v/∂T)_p, zero at 20 °C and 101325 Pa</summary>
    public SpecificEntropy Entropy => SpecificEntropy.FromJoulePerKilogramKelvin(S);

    /// <summary>h - p/ρ</summary>
    public SpecificEnergy InternalEnergy => SpecificEnergy.FromJoulePerKilogram(H - _p / Rho);

    /// <summary>-1: a brine is never two-phase (the library's single-phase value)</summary>
    public double Quality => -1.0;

    /// <summary>Always <see cref="Phases.Liquid"/>, as CoolProp's INCOMP backend reports</summary>
    public Phases Phase => Phases.Liquid;

    // ---------------------------
    // Thermodynamic and transport properties
    // ---------------------------
    public SpecificHeatCapacity Cp => SpecificHeatCapacity.FromJoulePerKilogramKelvin(CpValue);

    /// <summary>Equal to <see cref="Cp"/> for an incompressible liquid (as in CoolProp)</summary>
    public SpecificHeatCapacity Cv => SpecificHeatCapacity.FromJoulePerKilogramKelvin(CpValue);

    public DynamicViscosity DynamicViscosity => DynamicViscosity.FromPascalSecond(Mu);

    public ThermalConductivity Conductivity => ThermalConductivity.FromWattPerMeterKelvin(K);

    /// <summary>cp μ / λ (CoolProp's AbstractState::Prandtl)</summary>
    public double Prandtl => CpValue * Mu / K;

    /// <summary>(∂ρ/∂T) at constant pressure, kg/m3/K</summary>
    public double DensityTemperatureDerivative => DrhoDT;

    // ---------------------------
    // Limits
    // ---------------------------

    /// <summary>The lowest temperature of the fit (CoolProp's Tmin). States must also be at or above <see cref="T_freeze"/>.</summary>
    public Temperature LimitTemperatureMin => Temperature.FromKelvin(_data.Tmin);

    /// <summary>The highest temperature of the fit (CoolProp's Tmax)</summary>
    public Temperature LimitTemperatureMax => Temperature.FromKelvin(_data.Tmax);

    /// <summary>0 Pa: CoolProp rejects only negative pressures (the model has no saturation pressure)</summary>
    public Pressure LimitPressureMin => Pressure.FromPascal(0);

    /// <summary>Unbounded: the model does not depend on pressure beyond the p·v terms of h and s</summary>
    public Pressure LimitPressureMax => Pressure.FromPascal(double.PositiveInfinity);

    /// <summary>The freezing temperature at this mass fraction (CoolProp's T_freeze): the lowest temperature of a valid state</summary>
    public Temperature T_freeze => Temperature.FromKelvin(_tFreeze);

    // ---------------------------
    // Updates
    // ---------------------------

    /// <summary>The state at pressure and temperature</summary>
    public void UpdatePT(Pressure pressure, Temperature temperature)
    {
        double p = pressure.Pascal, T = temperature.Kelvin;
        CheckPressure(p, nameof(UpdatePT));
        CheckTemperature(T, nameof(UpdatePT));
        SetState(T, p);
    }

    /// <summary>The state at pressure and temperature; <paramref name="phaseHint"/> must be <see cref="Phases.Liquid"/> (a brine has no other phase)</summary>
    public void UpdatePT(Pressure pressure, Temperature temperature, Phases phaseHint)
    {
        if (phaseHint != Phases.Liquid)
            throw new ArgumentException($"{_data.Name} is an incompressible liquid: the only phase it has is Liquid, got {phaseHint}.", nameof(phaseHint));
        UpdatePT(pressure, temperature);
    }

    /// <summary>The state at pressure and enthalpy: the temperature where CoolProp's h(T, p) equals <paramref name="enthalpy"/></summary>
    public void UpdatePH(Pressure pressure, Enthalpy enthalpy)
    {
        double p = pressure.Pascal, h = enthalpy.JoulePerKilogram;
        CheckPressure(p, nameof(UpdatePH));
        if (!double.IsFinite(h))
            throw new ArgumentOutOfRangeException(nameof(enthalpy), $"UpdatePH: the enthalpy must be finite, got {h} J/kg.");

        // CoolProp's HmassP_flash solves raw_h(T, p) = h - h_ref + hmass_ref (h_ref = 0)
        double target = h + _hRawRef;
        double T = Solve(target, p, ReferenceTemperature + h / _cpRef, entropy: false, nameof(UpdatePH), h, "J/kg");
        SetState(T, p);
    }

    /// <summary>The same as <see cref="UpdatePH"/> - a brine has no two-phase region to solve more exactly</summary>
    public void UpdatePHExact(Pressure pressure, Enthalpy enthalpy) => UpdatePH(pressure, enthalpy);

    /// <summary>The state at pressure and entropy: the temperature where CoolProp's s(T, p) equals <paramref name="entropy"/></summary>
    public void UpdatePS(Pressure pressure, SpecificEntropy entropy)
    {
        double p = pressure.Pascal, s = entropy.JoulePerKilogramKelvin;
        CheckPressure(p, nameof(UpdatePS));
        if (!double.IsFinite(s))
            throw new ArgumentOutOfRangeException(nameof(entropy), $"UpdatePS: the entropy must be finite, got {s} J/kg/K.");

        // CoolProp's PSmass_flash solves raw_s(T, p) = s - s_ref + smass_ref (s_ref = 0)
        double target = s + _sRawRef;
        double T = Solve(target, p, ReferenceTemperature * Math.Exp(s / _cpRef), entropy: true, nameof(UpdatePS), s, "J/kg/K");
        SetState(T, p);
    }

    /// <summary>The same as <see cref="UpdatePS"/> - a brine has no two-phase region to solve more exactly</summary>
    public void UpdatePSExact(Pressure pressure, SpecificEntropy entropy) => UpdatePS(pressure, entropy);

    /// <summary>
    /// The state at density and pressure: the temperature where ρ(T) is <paramref name="density"/> (CoolProp's DmassP
    /// flash). Where the density has a maximum in the valid range (dilute brines near freezing), the state above it.
    /// </summary>
    public void UpdateDP(Density density, Pressure pressure)
    {
        double rho = density.KilogramPerCubicMeter, p = pressure.Pascal;
        CheckPressure(p, nameof(UpdateDP));
        if (!(rho > 0) || !double.IsFinite(rho))
            throw new ArgumentOutOfRangeException(nameof(density), $"UpdateDP: the density must be positive and finite, got {rho} kg/m3.");
        SetState(SolveDensity(rho), p);
    }

    /// <summary>Not supported: the density of an incompressible liquid does not depend on pressure, so (D, T) does not fix the state. Use <see cref="UpdatePT(Pressure, Temperature)"/> or <see cref="UpdateDP"/>.</summary>
    public void UpdateDT(Density density, Temperature temperature)
        => throw NotSupported("UpdateDT: its density does not depend on pressure, so density and temperature do not fix the state (use UpdatePT, or UpdateDP)");

    public void UpdatePX(Pressure pressure, double quality) => throw NoTwoPhase(nameof(UpdatePX));
    public void UpdatePXExact(Pressure pressure, double quality) => throw NoTwoPhase(nameof(UpdatePXExact));
    public void UpdateTX(Temperature temperature, double quality) => throw NoTwoPhase(nameof(UpdateTX));
    public void UpdateXT(double quality, Temperature temperature) => throw NoTwoPhase(nameof(UpdateXT));
    public void UpdateTXExact(Temperature temperature, double quality) => throw NoTwoPhase(nameof(UpdateTXExact));
    public void UpdateXTExact(double quality, Temperature temperature) => throw NoTwoPhase(nameof(UpdateXTExact));

    public void UpdateTS(Temperature temperature, SpecificEntropy entropy) => throw NotSupported("UpdateTS (CoolProp's INCOMP backend takes P-T, P-H, P-S and D-P)");
    public void UpdateHS(Enthalpy enthalpy, SpecificEntropy entropy) => throw NotSupported("UpdateHS (CoolProp's INCOMP backend takes P-T, P-H, P-S and D-P)");
    public void UpdateDH(Density density, Enthalpy enthalpy) => throw NotSupported("UpdateDH (CoolProp's INCOMP backend takes P-T, P-H, P-S and D-P)");
    public void UpdateDS(Density density, SpecificEntropy entropy) => throw NotSupported("UpdateDS (CoolProp's INCOMP backend takes P-T, P-H, P-S and D-P)");

    // ---------------------------
    // What a brine does not have (CoolProp's INCOMP backend throws for each)
    // ---------------------------
    public Speed SoundSpeed => throw NotSupported("SoundSpeed (an incompressible liquid has no finite speed of sound)");
    public ForcePerLength SurfaceTension => throw NotSupported("SurfaceTension");
    public double Compressibility => throw NotSupported("Compressibility (it has no molar mass)");
    public Molarity Rhomolar => throw NotSupported("Rhomolar (it has no molar mass)");
    public MolarEnergy MolarInternalEnergy => throw NotSupported("MolarInternalEnergy (it has no molar mass)");
    public MolarEnergy Gibbsmolar => throw NotSupported("Gibbsmolar (it has no molar mass)");
    public double FugacityCoefficient => throw NotSupported("FugacityCoefficient");
    public Pressure Fugacity => throw NotSupported("Fugacity");
    public MolarMass MolarMass => throw NotSupported("MolarMass (CoolProp's brines are mass-based)");

    public double Tau => throw NoHelmholtz(nameof(Tau));
    public double Delta => throw NoHelmholtz(nameof(Delta));
    public double Alpha0 => throw NoHelmholtz(nameof(Alpha0));
    public double AlphaR => throw NoHelmholtz(nameof(AlphaR));
    public double Alpha0_dTau => throw NoHelmholtz(nameof(Alpha0_dTau));
    public double AlphaR_dDelta => throw NoHelmholtz(nameof(AlphaR_dDelta));
    public double AlphaR_dTau => throw NoHelmholtz(nameof(AlphaR_dTau));

    public Temperature Tsat => throw NoSaturation(nameof(Tsat));
    public Density GasDensity => throw NoSaturation(nameof(GasDensity));

    /// <summary>The state's density: a brine is always liquid</summary>
    public Density LiquidDensity => Density;

    public Temperature GetSatTemperature(Pressure pressure) => throw NoSaturation(nameof(GetSatTemperature));
    public Pressure GetSatPressure(Temperature temperature) => throw NoSaturation(nameof(GetSatPressure));

    public Temperature CriticalTemperature => throw NotSupported("CriticalTemperature");
    public Pressure CriticalPressure => throw NotSupported("CriticalPressure");

    private NotSupportedException NotSupported(string what)
        => new($"{_data.Name} ({_data.Description}) is an incompressible brine (CoolProp's INCOMP backend): it does not support {what}.");

    private NotSupportedException NoTwoPhase(string method)
        => NotSupported($"{method}: it has no vapor phase, so no quality-based (two-phase) update");

    private NotSupportedException NoHelmholtz(string member)
        => NotSupported($"{member}: it has no Helmholtz energy equation of state");

    private NotSupportedException NoSaturation(string member)
        => NotSupported($"{member}: its data has no saturation (boiling) pressure");

    // ---------------------------
    // The state's properties (SI doubles)
    // ---------------------------
    private double Rho
    {
        get
        {
            double v = _rhoValue;
            if (double.IsNaN(v))
                _rhoValue = v = Horner(_rho, _dT);
            return v;
        }
    }

    private double DrhoDT
    {
        get
        {
            double v = _drhoValue;
            if (double.IsNaN(v))
                _drhoValue = v = Horner(_drhoDT, _dT);
            return v;
        }
    }

    private double CpValue
    {
        get
        {
            double v = _cpValue;
            if (double.IsNaN(v))
                _cpValue = v = Horner(_cp, _dT);
            return v;
        }
    }

    // CoolProp's calc_hmass: h_ref + raw_calc_hmass(T, p) - hmass_ref
    private double H
    {
        get
        {
            double v = _hValue;
            if (double.IsNaN(v))
                _hValue = v = (0.0 + RawEnthalpy(_dT, _T, _p, Rho, DrhoDT)) - _hRawRef;
            return v;
        }
    }

    // CoolProp's calc_smass: s_ref + raw_calc_smass(T, p) - smass_ref
    private double S
    {
        get
        {
            double v = _sValue;
            if (double.IsNaN(v))
                _sValue = v = (0.0 + RawEntropy(_T, _p, Rho, DrhoDT)) - _sRawRef;
            return v;
        }
    }

    private double K
    {
        get
        {
            double v = _kValue;
            if (double.IsNaN(v))
            {
                v = Horner(_k, _dT);
                _kValue = v = _kExp ? Math.Exp(v) : v;
            }
            return v;
        }
    }

    private double Mu
    {
        get
        {
            double v = _muValue;
            if (double.IsNaN(v))
            {
                v = Horner(_mu, _dT);
                _muValue = v = _muExp ? Math.Exp(v) : v;
            }
            return v;
        }
    }

    private void SetState(double T, double p)
    {
        _T = T;
        _p = p;
        _dT = T - _data.Tbase;
        _rhoValue = _drhoValue = _cpValue = _hValue = _sValue = _kValue = _muValue = double.NaN;
    }

    private Pressure CurrentPressure(string member)
        => double.IsNaN(_p)
            ? throw new InvalidOperationException($"{_data.Name}: setting {member} keeps the current pressure, and there is none yet - use an Update method first (e.g. UpdatePT).")
            : Pressure.FromPascal(_p);

    // ---------------------------
    // Input checks (CoolProp's IncompressibleBackend::update and IncompressibleFluid::checkTPX)
    // ---------------------------
    private void CheckPressure(double p, string method)
    {
        if (!(p >= 0) || !double.IsFinite(p))
            throw new ArgumentOutOfRangeException("pressure", $"{method}: {_data.Name} needs a finite pressure of at least 0 Pa, got {p} Pa.");
    }

    private void CheckTemperature(double T, string method)
    {
        if (!(T >= _data.Tmin && T <= _data.Tmax))
            throw new ArgumentOutOfRangeException("temperature", $"{method}: {_data.Name}'s temperature must be between {_data.Tmin} and {_data.Tmax} K, got {T} K.");
        if (T < _tFreeze)
            throw new ArgumentOutOfRangeException("temperature", $"{method}: {T} K is below the freezing point of {_data.Name} at {_massFraction * 100} %, {_tFreeze} K.");
    }

    // ---------------------------
    // CoolProp's polynomials
    // ---------------------------

    // Polynomial2DFrac::evaluate in T on rows already evaluated at x: posExp = 0 + row[last], then posExp *= dT, += row[i]
    private static double Horner(double[] rows, double dT)
    {
        double v = 0.0 + rows[^1];
        for (int i = rows.Length - 2; i >= 0; i--)
        {
            v *= dT;
            v += rows[i];
        }
        return v;
    }

    // The temperature derivative of a Horner polynomial in dT (for the flashes' slopes - not a CoolProp quantity)
    private static double HornerDerivative(double[] rows, double dT)
    {
        double v = 0;
        for (int i = rows.Length - 1; i >= 1; i--)
            v = v * dT + i * rows[i];
        return v;
    }

    // raw_calc_hmass: ∫cp dT + p·(∂h/∂p)_T, with (∂h/∂p)_T = 1/ρ (1 + T/ρ dρ/dT) (calc_dhdpatTx)
    private double RawEnthalpy(double T, double p)
    {
        double dT = T - _data.Tbase;
        return RawEnthalpy(dT, T, p, Horner(_rho, dT), Horner(_drhoDT, dT));
    }

    private double RawEnthalpy(double dT, double T, double p, double rho, double drho)
        => Horner(_cpDT, dT) + p * (1 / rho * (1 + T / rho * drho));

    // raw_calc_smass: ∫cp/T dT + p·(∂s/∂p)_T, with (∂s/∂p)_T = 1/ρ/ρ dρ/dT (calc_dsdpatTx)
    private double RawEntropy(double T, double p)
    {
        double dT = T - _data.Tbase;
        return RawEntropy(T, p, Horner(_rho, dT), Horner(_drhoDT, dT));
    }

    private double RawEntropy(double T, double p, double rho, double drho)
        => CpOverTIntegral(T) + p * (1 / rho / rho * drho);

    // Polynomial2DFrac::fracIntCentral(cp rows at x, T, Tbase) - CoolProp's ∫cp/T dT, term by term in its order
    private double CpOverTIntegral(double T)
    {
        int m = _cp.Length;
        Span<double> tPow = stackalloc double[m];
        for (int i = 1; i < m; i++)
            tPow[i] = Math.Pow(T, i);
        double logT = Math.Log(T);

        double result = 0;
        for (int j = 0; j < m; j++)
        {
            double d = _signJ[j] * logT * _tbasePow[j];
            double[] factor = _fracFactor[j];
            for (int k = 0; k < j; k++)
                d += factor[k] * tPow[j - k] * _tbasePow[k];
            result += _cp[j] * d;
        }
        return result;
    }

    // Polynomial2DFrac::binom
    private static double Binomial(int n, int k)
        => k == 1 ? n * 1.0 : Factorial(n) / (Factorial(k) * Factorial(n - k));

    private static double Factorial(int n)
    {
        double value = 1;
        for (int i = 2; i <= n; i++)
            value *= i;
        return value;
    }

    // ---------------------------
    // Flashes
    // ---------------------------

    /// <summary>
    /// The temperature where the raw enthalpy (or entropy) at pressure <paramref name="p"/> is <paramref name="target"/>:
    /// Newton's method (3-4 steps from a first guess off the reference state's cp), kept
    /// inside [max(Tmin, T_freeze), Tmax], where h and s rise with temperature. CoolProp brackets [Tmin, Tmax] with
    /// Brent instead; both converge to the same root, to rounding.
    /// </summary>
    private double Solve(double target, double p, double guess, bool entropy, string method, double input, string unit)
    {
        double lo = _tLow, hi = _data.Tmax;
        double T = double.IsFinite(guess) ? Math.Clamp(guess, lo, hi) : 0.5 * (lo + hi);
        for (int iter = 0; iter < 100; iter++)
        {
            double dT = T - _data.Tbase;
            double rho = Horner(_rho, dT), drho = Horner(_drhoDT, dT);
            double f = (entropy ? RawEntropy(T, p, rho, drho) : RawEnthalpy(dT, T, p, rho, drho)) - target;
            if (f == 0)
                return T;
            // The exact slope: dh/dT = cp + p T g and ds/dT = cp/T + p g, with g = d/dT (dρ/dT / ρ²)
            double cp = Horner(_cp, dT);
            double g = (HornerDerivative(_drhoDT, dT) - 2 * drho * drho / rho) / (rho * rho);
            double slope = entropy ? cp / T + p * g : cp + p * T * g;
            if (!(slope > 0))
                throw new InvalidOperationException($"{method}: {_data.Name}'s {(entropy ? "entropy" : "enthalpy")} does not rise with temperature at {T} K.");

            double next = T - f / slope;
            if (next < lo)
            {
                if (T == lo)
                {
                    // At the bound: the input is the bound's own h (s) to rounding, or it is out of range
                    if (lo - next <= 1e-12 * lo)
                        return lo;
                    throw new ArgumentOutOfRangeException(entropy ? "entropy" : "enthalpy",
                        $"{method}: {input} {unit} at {p} Pa is below {_data.Name}'s lowest valid state ({(lo == _tFreeze ? "its freezing point" : "Tmin")}, {lo} K).");
                }
                next = lo;
            }
            else if (next > hi)
            {
                if (T == hi)
                {
                    if (next - hi <= 1e-12 * hi)
                        return hi;
                    throw new ArgumentOutOfRangeException(entropy ? "entropy" : "enthalpy",
                        $"{method}: {input} {unit} at {p} Pa is above {_data.Name}'s highest valid state (Tmax, {hi} K).");
                }
                next = hi;
            }

            // The rounding noise of raw s is ~1e-11 J/kg/K (its terms cancel): steps of ~1e-12 K are noise
            if (Math.Abs(next - T) <= 1e-12 * T)
                return next;
            T = next;
        }
        throw new InvalidOperationException($"{method}: did not converge for {input} {unit} at {p} Pa.");
    }

    /// <summary>
    /// The temperature where the density is <paramref name="rho"/>: Newton's method kept inside the valid range, on its
    /// part above the density maximum (if there is one there, the density rises with temperature below it).
    /// </summary>
    private double SolveDensity(double rho)
    {
        double lo = _tLow, hi = _data.Tmax;

        // Where dρ/dT changes sign in [lo, hi] (dilute brines near freezing): search above it
        if (Horner(_drhoDT, lo - _data.Tbase) > 0 && Horner(_drhoDT, hi - _data.Tbase) < 0)
        {
            double below = lo, above = hi;
            for (int i = 0; i < 200 && above - below > 1e-12; i++)
            {
                double mid = 0.5 * (below + above);
                if (Horner(_drhoDT, mid - _data.Tbase) > 0) below = mid; else above = mid;
            }
            lo = above;
        }

        double rhoLo = Horner(_rho, lo - _data.Tbase), rhoHi = Horner(_rho, hi - _data.Tbase);
        if (!((rho - rhoLo) * (rho - rhoHi) <= 0))
            throw new ArgumentOutOfRangeException("density",
                $"UpdateDP: {_data.Name} at {_massFraction * 100} % has no valid state with a density of {rho} kg/m3 (it spans {Math.Min(rhoLo, rhoHi)} to {Math.Max(rhoLo, rhoHi)} kg/m3).");

        // Newton's method inside a bracket [a, b] of the root, bisecting when a step would leave it
        double a = lo, b = hi, fa = rhoLo - rho;
        double T = rhoLo == rhoHi ? lo : lo + (hi - lo) * (rho - rhoLo) / (rhoHi - rhoLo);
        for (int iter = 0; iter < 200; iter++)
        {
            double dT = T - _data.Tbase;
            double f = Horner(_rho, dT) - rho;
            if (f == 0)
                return T;
            if ((f < 0) == (fa < 0)) { a = T; fa = f; } else b = T;

            double slope = Horner(_drhoDT, dT);
            double next = T - f / slope;
            if (!(next > Math.Min(a, b) && next < Math.Max(a, b)))
                next = 0.5 * (a + b);
            if (Math.Abs(next - T) <= 1e-12 * T || Math.Abs(b - a) <= 1e-12 * T)
                return next;
            T = next;
        }
        throw new InvalidOperationException($"UpdateDP: did not converge for {rho} kg/m3.");
    }
}
