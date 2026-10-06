using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Helmholtz;

/// <summary>
/// A fluid's melting line as CoolProp 6.4 reads it from ANCILLARIES.melting_line (MeltingLineVariables, Ancillaries.cpp):
/// segments ("parts") in T, all of one form -
/// <code>
/// Simon:               p = p0 + a*((T/T0)^c - 1)
/// polynomial_in_Tr:    p = p0*(1 + sum a_i*((T/T0)^t_i - 1))
/// polynomial_in_Theta: p = p0*(1 + sum a_i*(T/T0 - 1)^t_i)
/// </code>
/// with CoolProp's segment logic: p(T) from the first segment whose [T_min, T_max] holds T; T(p) for Simon from the
/// first segment whose inverse lands in [T0, T_max], for the polynomials from the first segment whose [p(T_min),
/// p(T_max)] holds p, solved in [T_min, T_max]. Where CoolProp throws (no segment), these return NaN.
/// </summary>
/// <remarks>
/// A model's <see cref="Fluids.IHelmholtzModel{TSelf}.MeltingTemperature"/> is <see cref="TemperatureFrom"/> its
/// triple-point pressure. The polynomial forms are inverted by Newton's method inside the segment's
/// bracket (to ~1e-14 relative; CoolProp's Brent stops at 1e-12), allocation-free.
/// </remarks>
public sealed class MeltingLine
{
    /// <summary>The "type" of the melting line</summary>
    public enum Form : byte { Simon, PolynomialInTr, PolynomialInTheta }

    /// <summary>
    /// One entry of "parts". For <see cref="Form.Simon"/> <paramref name="a"/> is [a] and <paramref name="t"/> is [c].
    /// </summary>
    public sealed record Part(double T_0, double p_0, double T_min, double T_max, double[] a, double[] t);

    private readonly Form _form;
    private readonly Part[] _parts;
    private readonly double[] _pAtTmin, _pAtTmax; // CoolProp's set_limits: p_min = p(T_min), p_max = p(T_max) per part

    public MeltingLine(Form form, params Part[] parts)
    {
        ArgumentNullException.ThrowIfNull(parts);
        if (parts.Length == 0)
            throw new ArgumentException("A melting line needs at least one part.", nameof(parts));
        foreach (Part part in parts)
        {
            if (part.a.Length != part.t.Length || part.a.Length == 0)
                throw new ArgumentException("Each part needs as many a as t (one each for Simon).", nameof(parts));
            if (form == Form.Simon && part.a.Length != 1)
                throw new ArgumentException("A Simon part has one a and one c.", nameof(parts));
        }

        _form = form;
        _parts = (Part[])parts.Clone();
        _pAtTmin = new double[parts.Length];
        _pAtTmax = new double[parts.Length];
        for (int i = 0; i < parts.Length; i++)
        {
            _pAtTmin[i] = Evaluate(parts[i], parts[i].T_min);
            _pAtTmax[i] = Evaluate(parts[i], parts[i].T_max);
        }

        // CoolProp's pmin/pmax/Tmin/Tmax: the first part's T_min end, the last part's T_max end
        PressureMin = Pressure.FromPascal(_pAtTmin[0]);
        PressureMax = Pressure.FromPascal(_pAtTmax[^1]);
        TemperatureMin = Temperature.FromKelvin(parts[0].T_min);
        TemperatureMax = Temperature.FromKelvin(parts[^1].T_max);
    }

    /// <summary>CoolProp's melting_line(iP_min): p at the first part's T_min</summary>
    public Pressure PressureMin { get; }

    /// <summary>CoolProp's melting_line(iP_max): p at the last part's T_max</summary>
    public Pressure PressureMax { get; }

    /// <summary>CoolProp's melting_line(iT_min)</summary>
    public Temperature TemperatureMin { get; }

    /// <summary>CoolProp's melting_line(iT_max)</summary>
    public Temperature TemperatureMax { get; }

    /// <summary>The melting pressure at <paramref name="T"/> (CoolProp's melting_line(iP, iT, T)); NaN outside every part</summary>
    public Pressure MeltingPressure(Temperature T)
    {
        double t = T.Kelvin;
        foreach (Part part in _parts)
        {
            if (InClosedRange(part.T_min, part.T_max, t))
                return Pressure.FromPascal(Evaluate(part, t));
        }
        return Pressure.FromPascal(double.NaN);
    }

    /// <summary>The melting temperature at <paramref name="p"/> (CoolProp's melting_line(iT, iP, p)); NaN where CoolProp throws</summary>
    public Temperature MeltingTemperature(Pressure p)
    {
        double pa = p.Pascal;
        Part[] parts = _parts;
        for (int i = 0; i < parts.Length; i++)
        {
            Part part = parts[i];
            if (_form == Form.Simon)
            {
                double t = Math.Pow((pa - part.p_0) / part.a[0] + 1, 1 / part.t[0]) * part.T_0;
                if (t >= part.T_0 && t <= part.T_max)
                    return Temperature.FromKelvin(t);
            }
            else if (InClosedRange(_pAtTmin[i], _pAtTmax[i], pa))
            {
                return Temperature.FromKelvin(Invert(part, pa, _pAtTmin[i], _pAtTmax[i]));
            }
        }
        return Temperature.FromKelvin(double.NaN);
    }

    /// <summary>
    /// The melting temperature at <paramref name="p"/> for <paramref name="pLow"/> &lt;= p &lt;= <paramref name="pHigh"/>
    /// (a model's triple-point and critical pressures: where CoolProp checks liquid states against the line), NaN
    /// outside. Where the line itself starts a little above pLow (water's line starts at 611.657 Pa, its EOS triple
    /// point is at 611.6548 Pa), CoolProp's inversion fails; the line is taken to end there instead (p is clamped to
    /// the line's own pressure range).
    /// </summary>
    public Temperature TemperatureBetween(Pressure p, Pressure pLow, Pressure pHigh)
    {
        if (!(p >= pLow) || p > pHigh)
            return Temperature.FromKelvin(double.NaN);
        Pressure lo = Pressure.Min(PressureMin, PressureMax), hi = Pressure.Max(PressureMin, PressureMax);
        return MeltingTemperature(p.Clamp(lo, hi));
    }

    /// <summary>
    /// The melting temperature at <paramref name="p"/> from <paramref name="pLow"/> up - a model's triple-point pressure:
    /// from CoolProp 8 on its PT flash checks liquid states against the line above the critical pressure too - and NaN
    /// below; otherwise as <see cref="TemperatureBetween"/>.
    /// </summary>
    public Temperature TemperatureFrom(Pressure p, Pressure pLow) => TemperatureBetween(p, pLow, Pressure.FromPascal(double.PositiveInfinity));

    private static bool InClosedRange(double x1, double x2, double x) => x >= Math.Min(x1, x2) && x <= Math.Max(x1, x2);

    // p(T) of one part, CoolProp's expression (MeltingLinePiecewise*Segment::evaluate, Simon in MeltingLineVariables)
    private double Evaluate(Part part, double T)
    {
        double[] a = part.a, t = part.t;
        switch (_form)
        {
            case Form.Simon:
                return part.p_0 + a[0] * (Math.Pow(T / part.T_0, t[0]) - 1);
            case Form.PolynomialInTr:
            {
                double summer = 0;
                for (int i = 0; i < a.Length && i < t.Length; i++)
                    summer += a[i] * (Math.Pow(T / part.T_0, t[i]) - 1);
                return part.p_0 * (1 + summer);
            }
            default:
            {
                double summer = 0;
                for (int i = 0; i < a.Length && i < t.Length; i++)
                    summer += a[i] * Math.Pow(T / part.T_0 - 1, t[i]);
                return part.p_0 * (1 + summer);
            }
        }
    }

    // dp/dT of one polynomial part
    private double Slope(Part part, double T)
    {
        double[] a = part.a, t = part.t;
        double x = _form == Form.PolynomialInTr ? T / part.T_0 : T / part.T_0 - 1;
        double summer = 0;
        for (int i = 0; i < a.Length && i < t.Length; i++)
            summer += a[i] * t[i] * Math.Pow(x, t[i] - 1);
        return part.p_0 * summer / part.T_0;
    }

    // T in [T_min, T_max] of a polynomial part where p(T) = p, p between the part's end pressures: Newton's method,
    // falling back to bisection whenever a step would leave the bracket (p is monotonic within a part)
    private double Invert(Part part, double p, double pAtTmin, double pAtTmax)
    {
        if (p == pAtTmin)
            return part.T_min;
        if (p == pAtTmax)
            return part.T_max;

        double lo = part.T_min, hi = part.T_max;
        bool risesFromLo = pAtTmax > pAtTmin;
        double T = lo + (p - pAtTmin) / (pAtTmax - pAtTmin) * (hi - lo);
        for (int i = 0; i < 100; i++)
        {
            double f = Evaluate(part, T) - p;
            if (f == 0)
                return T;
            if ((f < 0) == risesFromLo)
                lo = T;
            else
                hi = T;

            double next = T - f / Slope(part, T);
            if (!(next > Math.Min(lo, hi) && next < Math.Max(lo, hi)))
                next = 0.5 * (lo + hi);
            if (Math.Abs(next - T) <= 1e-14 * T)
                return next;
            T = next;
        }
        return T;
    }
}
