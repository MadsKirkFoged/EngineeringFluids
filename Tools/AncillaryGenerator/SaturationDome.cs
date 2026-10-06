using EngineeringFluids.Fluids;

namespace AncillaryGenerator;

/// <summary>
/// The saturation dome of an EOS as parallel arrays in ascending T, from the triple point to the closest point to Tc
/// the continuation converged at, closed by the EOS critical point (Tc, p_EOS(Tc, rhoc), rhoc, rhoc).
/// </summary>
internal sealed class Dome
{
    public required double[] T, P, RhoL, RhoV;   // K, Pa, mol/m3, mol/m3

    // Relative scatter of the reference values themselves: Newton's iterates at its noise floor scatter by the
    // floating-point noise of the residuals mapped through the (near Tc ill-conditioned) Jacobian. Each point is the mean
    // of eight such iterates; the estimate is smoothed over the neighbouring points (their median).
    public required double[] NoiseRho, NoiseP;
    public required double[] RawNoiseRho;   // per point, before smoothing

    // Points the tables are fitted to; the others (every second point) only check them
    public required bool[] Fit;

    public required double PcEos;          // Pa, the EOS's own pressure at (Tc, rhoc)
    public required double ThetaReached;   // the smallest theta = 1 - T/Tc the continuation converged at
    public required string Seed;           // where the triple-point solve started from

    // Perturbed restarts near Tc: (theta, max relative change of p, rhoL, rhoV) after re-solving from a dome 5% too wide
    // and 5% too narrow
    public required List<(double Theta, double P, double RhoL, double RhoV)> Restarts;

    public int Count => T.Length;
}

/// <summary>
/// Follows the saturation dome of <typeparamref name="TModel"/>'s EOS by continuation: a 2x2 Newton on equal pressure
/// and equal Gibbs energy in log densities at each temperature, seeded by extrapolating the previous points. The steps
/// are uniform in T far from Tc and geometric in theta = 1 - T/Tc near it, and the march stops where Newton stops
/// converging. Only the model's static EOS (AtTau / ResidualDelta) is used - no ancillary, no CoolProp.
/// </summary>
internal static class DomeTracer<TModel> where TModel : struct, IHelmholtzModel<TModel>
{
    private const double StepFar = 0.005;      // K, the step far from Tc
    private const int PerOctave = 2048;        // steps per octave of theta near Tc
    private const double ThetaStop = 1.0 / (1L << 34);  // do not go closer than this (~0.04 microK below 647 K)
    private const double NoiseStop = 1e-4;     // stop once the reference itself is this uncertain
    private const int MaxIterations = 60;

    public static Dome Trace(FluidInfo f, TextWriter log)
    {
        var t = new List<double>(); var p = new List<double>(); var rl = new List<double>(); var rv = new List<double>();
        var nr = new List<double>(); var np = new List<double>();

        // The triple point: from the model's tabulated triple densities; else from the EOS alone (the liquid at p = 0 and an
        // ideal-gas vapour of the same Gibbs energy); else from the model's ancillaries, if it has any yet
        double rhoL = f.TripleRhoL, rhoV = f.TripleRhoV, p0, n0, np0;
        string seed = "the model's triple-point densities";
        if (!Solve(f, f.Ttriple, ref rhoL, ref rhoV, out p0, out n0, out np0))
        {
            seed = "the EOS alone (liquid at p = 0, ideal-gas vapour)";
            if (!(Bootstrap(f, out rhoL, out rhoV) && Solve(f, f.Ttriple, ref rhoL, ref rhoV, out p0, out n0, out np0)))
            {
                seed = "the model's ancillaries";
                try
                {
                    rhoL = TModel.BubbleDensity(EngineeringUnits.Fast.Temperature.FromKelvin(f.Ttriple)).SI;
                    rhoV = TModel.DewDensity(EngineeringUnits.Fast.Temperature.FromKelvin(f.Ttriple)).SI;
                }
                catch (NotImplementedException)
                {
                    rhoL = rhoV = double.NaN;
                }
                if (!Solve(f, f.Ttriple, ref rhoL, ref rhoV, out p0, out n0, out np0))
                    throw new InvalidOperationException($"No saturation state found at the triple point {f.Ttriple} K");
            }
        }
        Add(f.Ttriple, p0, rhoL, rhoV, n0, np0);

        // Predictor: ln(ln(rhoL/rhoV)) and ln(rhoL rhoV)/2 extrapolated quadratically in ln(theta). Both are smooth over the
        // whole dome, and near Tc the first is ~linear (the width closes like a power of theta) and the second ~constant.
        var hs = new List<double>(); var hw = new List<double>(); var hm = new List<double>();
        void Remember(double theta, double l, double v)
        {
            hs.Add(Math.Log(theta)); hw.Add(Math.Log(Math.Log(l / v))); hm.Add(0.5 * Math.Log(l * v));
        }
        double theta = f.ThetaMax;
        Remember(theta, rhoL, rhoV);

        double dThetaFar = StepFar / f.Tc, ratio = Math.Pow(2, -1.0 / PerOctave);
        string stop = $"reached theta = 2^{Math.Log2(ThetaStop)}";
        while (true)
        {
            double next = Math.Max(theta * ratio, theta - dThetaFar);
            if (next < ThetaStop)
                break;

            // Sub-step when Newton does not converge from the extrapolation (never needed far from Tc)
            bool ok = false;
            double tNext = 0, pNext = 0, lNext = 0, vNext = 0, nNext = 0, npNext = 0;
            for (int halving = 0; halving < 6 && !ok; halving++)
            {
                double target = halving == 0 ? next : theta * Math.Pow(next / theta, Math.ScaleB(1, -halving));
                tNext = f.Tc * (1 - target);
                Predict(hs, hw, hm, Math.Log(target), out lNext, out vNext);
                double wPred = Math.Log(lNext / vNext);
                ok = Solve(f, tNext, ref lNext, ref vNext, out pNext, out nNext, out npNext)
                     && Math.Abs(Math.Log(lNext / vNext) / wPred - 1) < 0.05;   // not a jump to a spurious or trivial root
                if (ok)
                    next = target;
            }
            if (!ok)
            {
                stop = "Newton stopped converging";
                break;
            }
            if (nNext > NoiseStop)
            {
                stop = $"the reference noise reached {nNext:E1}";
                break;
            }

            theta = next;
            Add(tNext, pNext, lNext, vNext, nNext, npNext);
            Remember(theta, lNext, vNext);
        }

        double thetaReached = theta;
        log.WriteLine($"  dome: {t.Count} points from {f.Ttriple} K to theta = {thetaReached:E3} ({f.Tc * thetaReached * 1e3:G3} mK below Tc); {stop}");

        // Closing point: the EOS critical point
        double pc = CriticalPressure(f, log);
        Add(f.Tc, pc, f.RhoC, f.RhoC, 0, 0);

        // The per-point estimates are samples of the local noise level: smooth them, and hold the level where the median
        // breaks down
        double[] noiseRho = LocalMedian(nr, 32), noiseP = LocalMedian(np, 32);
        HoldLevel(noiseRho, 32);
        HoldLevel(noiseP, 32);

        var fit = new bool[t.Count];
        for (int i = 0; i < fit.Length; i++)
            fit[i] = i % 2 == 0 || i == fit.Length - 1;

        var restarts = Restarts(f, t, rl, rv, p, thetaReached);

        return new Dome
        {
            T = t.ToArray(), P = p.ToArray(), RhoL = rl.ToArray(), RhoV = rv.ToArray(), NoiseRho = noiseRho, NoiseP = noiseP, RawNoiseRho = nr.ToArray(),
            Fit = fit, PcEos = pc, ThetaReached = thetaReached, Seed = seed, Restarts = restarts,
        };

        void Add(double tt, double pp, double l, double v, double n, double npp)
        {
            t.Add(tt); p.Add(pp); rl.Add(l); rv.Add(v); nr.Add(n); np.Add(npp);
        }
    }

    /// <summary>
    /// A start at the triple point from the EOS alone: the liquid where p = 0 (Newton in ln rho from the tabulated liquid
    /// density, or a dense guess), and the ideal-gas vapour of the same Gibbs energy, ln(rhoV) = ln(rhoL) + G_L.
    /// </summary>
    internal static bool Bootstrap(FluidInfo f, out double rhoL, out double rhoV)
    {
        double tau = f.ReducingT / f.Ttriple;
        TModel isotherm = TModel.AtTau(tau, Math.Log(tau));
        double u = Math.Log(f.TripleRhoL > f.RhoC ? f.TripleRhoL : 3 * f.RhoC);
        for (int it = 0; it < 200; it++)
        {
            Branch(isotherm, Math.Exp(u), f.ReducingRho, out double P, out _, out double D, out _);
            if (!(D > 0))
            {
                u += 0.05;   // mechanically unstable: go denser
                continue;
            }
            double du = -P / (Math.Exp(u) * D);   // dP/du = rho D
            u += Math.Clamp(du, -0.1, 0.1);
            if (Math.Abs(du) < 1e-13)
                break;
        }
        rhoL = Math.Exp(u);
        Branch(isotherm, rhoL, f.ReducingRho, out _, out double G, out _, out _);
        rhoV = rhoL * Math.Exp(G);
        return double.IsFinite(rhoL) && rhoV > 0 && rhoV < rhoL;
    }

    // Quadratic (Lagrange) extrapolation through the last three points; linear with two
    private static void Predict(List<double> s, List<double> w, List<double> m, double sNew, out double rhoL, out double rhoV)
    {
        int n = s.Count;
        double lw, mm;
        if (n >= 3)
        {
            double s0 = s[n - 3], s1 = s[n - 2], s2 = s[n - 1];
            double l0 = (sNew - s1) * (sNew - s2) / ((s0 - s1) * (s0 - s2));
            double l1 = (sNew - s0) * (sNew - s2) / ((s1 - s0) * (s1 - s2));
            double l2 = (sNew - s0) * (sNew - s1) / ((s2 - s0) * (s2 - s1));
            lw = l0 * w[n - 3] + l1 * w[n - 2] + l2 * w[n - 1];
            mm = l0 * m[n - 3] + l1 * m[n - 2] + l2 * m[n - 1];
        }
        else if (n == 2)
        {
            double a = (sNew - s[0]) / (s[1] - s[0]);
            lw = w[0] + a * (w[1] - w[0]);
            mm = m[0] + a * (m[1] - m[0]);
        }
        else
        {
            lw = w[0]; mm = m[0];
        }
        double width = Math.Exp(lw);
        rhoL = Math.Exp(mm + 0.5 * width);
        rhoV = Math.Exp(mm - 0.5 * width);
    }

    // P = p/(RT) = rho Z, G = g/(RT) without its ln(delta) and constant parts, D = dP/drho = (dp/drho)/(RT)
    private static void Branch(in TModel isotherm, double rho, double reducingRho, out double P, out double G, out double D, out double Z)
    {
        double delta = rho / reducingRho;
        isotherm.ResidualDelta(delta, out double ar, out double a1, out double a2);
        Z = 1 + delta * a1;
        P = rho * Z;
        G = ar + delta * a1;
        D = 1 + 2 * delta * a1 + delta * delta * a2;
    }

    /// <summary>
    /// Saturation at T from a start (rhoL, rhoV): Newton on F1 = P_L - P_V = 0 and F2 = G_L - G_V = 0 in u = ln rhoL,
    /// v = ln rhoV. Returns false if it does not converge to a mechanically stable, non-trivial pair, or if its noise
    /// floor is above 1e-3 of the dome width ln(rhoL/rhoV). The pressure is taken from the vapour side, whose Z is not
    /// a near-cancellation (the liquid's Z is ~1e-5 at the triple point).
    /// </summary>
    internal static bool Solve(FluidInfo f, double t, ref double rhoL, ref double rhoV, out double p, out double noiseRho, out double noiseP)
    {
        p = noiseRho = noiseP = double.NaN;
        if (!(rhoL > rhoV && rhoV > 0) || !double.IsFinite(rhoL))
            return false;

        double tau = f.ReducingT / t;
        TModel isotherm = TModel.AtTau(tau, Math.Log(tau));
        double u = Math.Log(rhoL), v = Math.Log(rhoV);
        double last = double.PositiveInfinity;

        // Once the steps stop shrinking, Newton is at the noise floor of the residuals: every further iterate lands at an
        // independent noise sample around the solution, and a step is the difference of two such samples. A few more steps
        // sample it; the mean of the iterates is the solution and rms(step)/sqrt(2) the scatter of one iterate.
        const int FloorSamples = 8;
        int floor = 0;
        double sumU = 0, sumV = 0, sumStep2 = 0, noise = 0;

        for (int it = 0; it < MaxIterations; it++)
        {
            Residuals(isotherm, f.ReducingRho, u, v, out double du, out double dv, out _, out _, out _);
            double step = Math.Max(Math.Abs(du), Math.Abs(dv));
            if (!double.IsFinite(step))
                return false;

            double w = u - v;
            if (floor > 0 || (it > 0 && step >= 0.5 * last && step < 1e-3 * w))
            {
                sumU += u; sumV += v; sumStep2 += step * step;
                if (++floor == FloorSamples)
                {
                    u = sumU / FloorSamples;
                    v = sumV / FloorSamples;
                    noise = Math.Sqrt(sumStep2 / (2 * FloorSamples));
                    break;
                }
            }
            else if (step < 1e-15)
                break;

            // Damping: never let a step close the dome by more than half
            double lambda = 1;
            while (w + lambda * (du - dv) < 0.5 * w && lambda > 1e-4)
                lambda *= 0.5;
            u += lambda * du;
            v += lambda * dv;
            last = lambda * step;
            if (it == MaxIterations - 1)
                return false;
        }

        Residuals(isotherm, f.ReducingRho, u, v, out _, out _, out double PV, out double DL, out double DV);
        double l = Math.Exp(u), g = Math.Exp(v);
        if (!(DL > 0 && DV > 0 && l > g * (1 + 1e-12)))
            return false;
        rhoL = l; rhoV = g;
        p = f.R * t * PV;
        double zV = PV / g;
        noiseRho = Math.Max(noise, 1e-16);
        noiseP = Math.Max(Math.Abs(DV / zV) * noise, 1e-16);
        return true;
    }

    // The Newton step (du, dv) at (u, v) = (ln rhoL, ln rhoV), with P_V and both D
    private static void Residuals(in TModel isotherm, double reducingRho, double u, double v, out double du, out double dv, out double PV, out double DL, out double DV)
    {
        double l = Math.Exp(u), g = Math.Exp(v);
        Branch(isotherm, l, reducingRho, out double PL, out double GL, out DL, out _);
        Branch(isotherm, g, reducingRho, out PV, out double GV, out DV, out _);

        double F1 = PL - PV;
        double F2 = (u - v) + GL - GV;   // ln(deltaL/deltaV) = u - v exactly

        // J = [[l DL, -g DV], [DL, -DV]], det = DL DV (g - l)
        du = (g * F2 - F1) / (DL * (l - g));
        dv = (l * F2 - F1) / (DV * (l - g));
    }

    // p_EOS(Tc, rhoc). Where the EOS is singular exactly at its critical point (non-analytic terms), the mean of the two
    // sides 1e-9 off rhoc
    private static double CriticalPressure(FluidInfo f, TextWriter log)
    {
        double PAt(double rho)
        {
            double tau = f.ReducingT / f.Tc;
            TModel isotherm = TModel.AtTau(tau, Math.Log(tau));
            Branch(isotherm, rho, f.ReducingRho, out double P, out _, out _, out _);
            return f.R * f.Tc * P;
        }
        double pc = PAt(f.RhoC);
        if (!double.IsFinite(pc))
        {
            pc = 0.5 * (PAt(f.RhoC * (1 - 1e-9)) + PAt(f.RhoC * (1 + 1e-9)));
            log.WriteLine($"  p_EOS(Tc, rhoc) is not finite; using the mean 1e-9 either side of rhoc: {pc:R} Pa");
        }
        return pc;
    }

    // Toward Tc the saturation problem only gets worse conditioned, so the dome's scatter does not fall there by more than
    // its estimate's own spread. Where the local median does fall - to below half the level of the points just before it
    // -, most of its samples are Newton runs that hit an exact root of the rounded residuals (a zero step, which says
    // nothing about the scatter, or an rms diluted by such steps): n-butane's last microkelvins, where 11 of the last 30
    // points converged exactly and the median of the (one-sided) end window fell from 3e-6 to 1e-16, so the fit was held
    // to 1e-10 where the dome scatters by 4e-6. There the level before holds, at half.
    // (A no-op for ammonia, water and CO2: their tables are bit-identical with and without it.)
    private static void HoldLevel(double[] x, int window)
    {
        for (int i = 1; i < x.Length; i++)
        {
            double before = 0;
            for (int j = Math.Max(0, i - window); j < i; j++)
                before = Math.Max(before, x[j]);
            x[i] = Math.Max(x[i], 0.5 * before);
        }
    }

    // Beyond this the model's tabulated critical temperature is not the EOS's own, rounded: there the dome is still open
    // (or already closed), and sqrt(theta) toward a closing point that is not the dome's does not fit. Below it the
    // difference is invisible to the tables (the dome's own density scatter in the last microkelvin is ~1e-5): CO2's,
    // ammonia's, water's and n-butane's critical points are their EOS's to 3e-9, 2.7e-8, 2e-11 and 1e-11 K. R134a's EOS
    // critical point is 1.97 mK above the model's, propane's 9 microK above it (its dome is still 2.3e-3 wide at the
    // model's Tc), isobutane's 7 mK below it.
    private const double CriticalTolerance = 1e-6; // K

    /// <summary>
    /// The fluid with the dome's closing point moved to the EOS's own critical point, if the model's tabulated one is not
    /// it (beyond <see cref="CriticalTolerance"/>), either way: CoolProp's R134a (Tc = 374.21 K, rhoc = 5017.053 mol/m3)
    /// is not Tillner-Roth's critical point, 1.97 mK higher, at which the dome is still 0.7% wide; CoolProp's isobutane
    /// (407.817 K) lies above its EOS's dome, whose isotherms are monotonic from 407.81 K up, the EOS's reducing
    /// temperature. The dome is traced to, closed at and tabulated up to the EOS's critical point. Above the model's Tc
    /// (R134a) nothing reads the tables; below it (isobutane) there is no saturation state between the two, and the tables
    /// return the critical values there. Where the EOS's critical point is its reducing state to the resolution of the
    /// search (isobutane's, 7e-12 K and 2e-8 in rho), it is taken as exactly that. Otherwise unchanged.
    /// </summary>
    public static FluidInfo OnEosCriticalPoint(FluidInfo f, TextWriter log)
    {
        if (!EosCriticalPoint(f, out double tc, out double rhoc))
        {
            log.WriteLine($"  the EOS critical point (dp/drho = d2p/drho2 = 0) did not converge from the model's; the dome closes at the model's");
            return f;
        }
        if (Math.Abs(tc - f.Tc) <= CriticalTolerance)
            return f;
        // An EOS is normally reduced by its own critical point: within the search's convergence of the reducing state (1e-10
        // in T, 1e-7 in delta) it is that
        if (Math.Abs(tc - f.ReducingT) < 1e-10 * f.ReducingT && Math.Abs(rhoc / f.ReducingRho - 1) < 1e-7)
            (tc, rhoc) = (f.ReducingT, f.ReducingRho);
        log.WriteLine(FormattableString.Invariant(
            $"  the EOS's own critical point is T = {tc:R} K ({(tc - f.Tc) * 1e3:+0.000;-0.000} mK from the model's {f.Tc:R} K), rhoc = {rhoc:R} mol/m3 ({rhoc / f.RhoC - 1:+0.0E+0;-0.0E+0} from the model's): the dome is traced to it and the tables close there"));
        return f with { Tc = tc, RhoC = rhoc };
    }

    /// <summary>
    /// Where (dp/drho)_T and (d2p/drho2)_T vanish: Newton in (T, delta) from the model's tabulated critical point, on
    /// D = (dp/drho)/(RT) = 1 + 2 delta alphaR_delta + delta^2 alphaR_deltadelta and its central difference in delta (the
    /// model has no third delta derivative), with a finite-difference Jacobian.
    /// </summary>
    internal static bool EosCriticalPoint(FluidInfo f, out double tc, out double rhoc)
    {
        double D(double t, double delta)
        {
            double tau = f.ReducingT / t;
            TModel isotherm = TModel.AtTau(tau, Math.Log(tau));
            isotherm.ResidualDelta(delta, out double a1, out double a2);
            return 1 + 2 * delta * a1 + delta * delta * a2;
        }
        // D and dD/ddelta (central difference, 1e-4 relative: its truncation error moves delta by ~1e-9, T by far less)
        (double D, double Dd) Conditions(double t, double delta)
        {
            double h = 1e-4 * delta;
            return (D(t, delta), (D(t, delta + h) - D(t, delta - h)) / (2 * h));
        }

        // Converged once two steps in a row are below 1e-10 in T and 1e-7 in delta: where the EOS's critical point is its
        // reducing point (CO2, ammonia, water) the iterates then jitter at the noise of dD/ddelta, ~1e-11 K and ~1e-8
        double T = f.Tc, d = f.RhoC / f.ReducingRho;
        int small = 0;
        for (int it = 0; it < 100; it++)
        {
            var (f1, f2) = Conditions(T, d);
            double hT = 1e-7 * T, hD = 1e-6 * d;
            var (t1, t2) = Conditions(T + hT, d);
            var (d1, d2) = Conditions(T, d + hD);
            double j11 = (t1 - f1) / hT, j12 = (d1 - f1) / hD, j21 = (t2 - f2) / hT, j22 = (d2 - f2) / hD;
            double det = j11 * j22 - j12 * j21;
            double dT = -(f1 * j22 - j12 * f2) / det, dd = -(j11 * f2 - f1 * j21) / det;
            if (!double.IsFinite(dT) || !double.IsFinite(dd))
                break;
            // never more than 1% per step: the start is the tabulated point, close by
            dT = Math.Clamp(dT, -0.01 * T, 0.01 * T);
            dd = Math.Clamp(dd, -0.01 * d, 0.01 * d);
            T += dT;
            d += dd;
            small = Math.Abs(dT) < 1e-10 * T && Math.Abs(dd) < 1e-7 * d ? small + 1 : 0;
            if (small == 2)
            {
                tc = T;
                rhoc = d * f.ReducingRho;
                return true;
            }
        }
        tc = rhoc = double.NaN;
        return false;
    }

    // Median over a window of +-half points
    private static double[] LocalMedian(List<double> x, int half)
    {
        var r = new double[x.Count];
        var window = new List<double>(2 * half + 1);
        for (int i = 0; i < r.Length; i++)
        {
            window.Clear();
            for (int j = Math.Max(0, i - half); j <= Math.Min(r.Length - 1, i + half); j++)
                window.Add(x[j]);
            window.Sort();
            r[i] = window[window.Count / 2];
        }
        return r;
    }

    // Conditioning of the saturation problem near Tc: re-solve from a dome 5% too wide and 5% too narrow (in
    // ln(rhoL/rhoV), about the same ln(rhoL rhoV)) at theta = 2^-10, 2^-12, ... and measure how far it lands from the
    // continuation's solution
    private static List<(double, double, double, double)> Restarts(FluidInfo f, List<double> t, List<double> rl, List<double> rv, List<double> p, double thetaReached)
    {
        var result = new List<(double, double, double, double)>();
        for (int e = -10; Math.ScaleB(1, e) >= thetaReached; e -= 2)
        {
            double theta = Math.ScaleB(1, e);
            int i = 0;
            double best = double.MaxValue;
            for (int j = 0; j < t.Count; j++)
            {
                double d = Math.Abs(1 - t[j] / f.Tc - theta);
                if (d < best) { best = d; i = j; }
            }
            double dp = 0, dl = 0, dv = 0;
            foreach (double scale in new[] { 1.05, 0.95 })
            {
                double w = Math.Log(rl[i] / rv[i]) * scale, m = 0.5 * Math.Log(rl[i] * rv[i]);
                double l = Math.Exp(m + 0.5 * w), v = Math.Exp(m - 0.5 * w);
                if (!Solve(f, t[i], ref l, ref v, out double pp, out _, out _))
                {
                    dp = dl = dv = double.PositiveInfinity;
                    break;
                }
                dp = Math.Max(dp, Math.Abs(pp / p[i] - 1));
                dl = Math.Max(dl, Math.Abs(l / rl[i] - 1));
                dv = Math.Max(dv, Math.Abs(v / rv[i] - 1));
            }
            result.Add((1 - t[i] / f.Tc, dp, dl, dv));
        }
        return result;
    }
}
