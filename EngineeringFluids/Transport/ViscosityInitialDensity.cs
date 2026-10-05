using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Transport;

/// <summary>
/// The initial-density (linear in density) viscosity contribution [Pa s]: CoolProp 6.4's
/// TRANSPORT.viscosity.initial_density forms, as HelmholtzEOSMixtureBackend::calc_viscosity_background combines them.
/// </summary>
public sealed class ViscosityInitialDensity
{
    private enum Kind : byte { RainwaterFriend, Empirical }

    private readonly Kind _kind;
    private readonly PowerSum? _bStar;
    private readonly PowerTerms? _terms;
    private readonly double _epsilonOverK;   // K
    private readonly double _avogadroSigma3; // N_A sigma^3 [m3/mol]
    private readonly double _tReducing;      // K
    private readonly double _rhoReducing;    // mol/m3

    private ViscosityInitialDensity(Kind kind, PowerSum? bStar = null, PowerTerms? terms = null, double epsilonOverK = double.NaN,
                                    double avogadroSigma3 = double.NaN, double tReducing = double.NaN, double rhoReducing = double.NaN)
    {
        _kind = kind;
        _bStar = bStar;
        _terms = terms;
        _epsilonOverK = epsilonOverK;
        _avogadroSigma3 = avogadroSigma3;
        _tReducing = tReducing;
        _rhoReducing = rhoReducing;
    }

    /// <summary>
    /// "Rainwater-Friend": eta0 * B_eta * rho, with the second viscosity virial coefficient B_eta = N_A sigma^3 B*(T*),
    /// B* = sum b_i (T*)^t_i, T* = T/(epsilon/k) (N_A = 6.02214129e23, the value CoolProp uses here).
    /// </summary>
    /// <param name="b">b_i</param>
    /// <param name="t">t_i</param>
    /// <param name="sigmaEta">TRANSPORT.viscosity.sigma_eta</param>
    /// <param name="epsilonOverK">TRANSPORT.viscosity.epsilon_over_k</param>
    public static ViscosityInitialDensity RainwaterFriend(double[] b, double[] t, Length sigmaEta, Temperature epsilonOverK)
        => new(Kind.RainwaterFriend, bStar: new PowerSum(b, t), epsilonOverK: epsilonOverK.Kelvin,
               avogadroSigma3: 6.02214129e23 * Math.Pow(sigmaEta.Meter, 3));

    /// <summary>"empirical": sum n_i delta^d_i tau^t_i, delta = rho/rho_reducing, tau = T_reducing/T (Tariq 2014's form)</summary>
    public static ViscosityInitialDensity Empirical(double[] n, double[] d, double[] t, Temperature reducingTemperature, Molarity reducingMolarDensity)
        => new(Kind.Empirical, terms: new PowerTerms(n, d, t), tReducing: reducingTemperature.Kelvin,
               rhoReducing: reducingMolarDensity.MolesPerCubicMeter);

    /// <summary>
    /// The contribution [Pa s] at <paramref name="temperature"/> [K] and <paramref name="molarDensity"/> [mol/m3], given the
    /// dilute-gas viscosity <paramref name="dilute"/> [Pa s] at that temperature.
    /// </summary>
    public double Evaluate(double temperature, double molarDensity, double dilute)
    {
        switch (_kind)
        {
            case Kind.RainwaterFriend:
            {
                double B_eta = _avogadroSigma3 * _bStar!.Evaluate(temperature / _epsilonOverK); // m3/mol
                return dilute * B_eta * molarDensity;
            }
            case Kind.Empirical:
                return _terms!.Evaluate(molarDensity / _rhoReducing, _tReducing / temperature);
            default:
                throw new InvalidOperationException($"Unknown initial-density viscosity form {_kind}.");
        }
    }
}
