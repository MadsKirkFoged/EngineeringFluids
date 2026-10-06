using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;
using System;

namespace EngineeringFluids.Helmholtz.Solvers;

public static class SaturationSolver
{
    public sealed record SatResult(
    Temperature T,
    Pressure Psat,
    Molarity RhomolarL,
    Molarity RhomolarV);

    // Rigorous saturation solve: equal pressure + equal fugacity between the two branches,
    // damped Newton in log-density space u=ln(rhoV), w=ln(rhoL/rhoV). Unlike
    // UpdateTX/UpdatePX, this does NOT read rhoL/rhoV/Psat off a
    // pre-fitted ancillary curve - it solves the actual phase-equilibrium conditions against
    // the real EOS every call, so its accuracy is bounded only by EOS/Newton convergence
    // (~1e-10 relative), not by how well a polynomial happens to track the true saturation
    // line. That's what makes it valuable beyond just "a slower UpdateTX": it's the same kind
    // of solver that would be needed to GENERATE ancillary fits for any new fluid in the first
    // place, since there is nothing else to fit those curves against.
    //
    // The one piece that stays fluid-specific is the initial guess: BubbleDensity/
    // DewDensity give a good starting point for ammonia because those fits already exist.
    // A brand-new fluid without ancillary fits yet would need a different bootstrap (e.g. a
    // corresponding-states or Clausius-Clapeyron estimate, or continuation from a temperature
    // where a guess IS available) - only this seed step, not the Newton iteration itself,
    // would need to change per fluid.
    public static SatResult SolveAtT<TModel>(this HelmholtzFluid<TModel> local, Temperature T) where TModel : struct, IHelmholtzModel<TModel>
    {
        Temperature Ttriple = local.TripleLiquid.Temperature;
        Temperature Tc = local.Critical.Temperature;

        if (!double.IsFinite(T.Kelvin) || T < Ttriple || T >= Tc)
            throw new ArgumentOutOfRangeException(nameof(T), "T must be between triple and critical for saturation.");

        Molarity rhoRed = local.Critical.MolarDensity;
        Molarity rhoReducing = TModel.ReducingMolarDensity;

        Molarity rhoL = TModel.BubbleDensity(T);
        Molarity rhoV = TModel.DewDensity(T);

        // ln(rhoL/rhoV) of the ancillaries, the yardstick NonTrivial checks the converged dome width against (0 = no usable
        // ancillary width: both fits end at rhoc, so right at Tc they may meet or cross)
        double wAncillary = rhoV > Molarity.Zero && rhoL > rhoV ? Math.Log((double)(rhoL / rhoV)) : 0.0;

        if (rhoV <= Molarity.Zero || rhoL <= Molarity.Zero || rhoV >= rhoL)
        {
            rhoV = Molarity.Max(Molarity.FromMolesPerCubicMeter(1e-8), rhoV);
            rhoL = Molarity.Max(rhoV * 10.0, rhoL);
        }

        const int maxIts = 80;
        // Relative, not absolute: the former fixed 1e-2 Pa is 1.6e-6 of the triple-point pressure, which capped
        // SolveAtP's accuracy there. Near the triple point the residual still jitters between ~1e-11 and ~1e-8 from
        // one iterate to the next (measured), so 1e-10 was not reliably reachable; 1e-9 is, and equals the old
        // tolerance at ~10 MPa.
        const double tolPRel = 1e-9;
        // ln(fL/fV) resolved to 10 digits (the equal-fugacity residual below carries no amplified rounding)
        const double tolLnF = 1e-10;
        // Headroom over the measured noise of the EOS (the measurement is a maximum over 64 samples, not a bound)
        const double NoiseMargin = 4;
        // An ulp relative to the value it is of (at most)
        const double Ulp = 1.0 / (1L << 52);
        // ln(rhoL/rhoV) below which the dome counts as narrow (rhoL/rhoV < 1.105, T within ~9 mK of Tc)
        const double NarrowDome = 0.1;

        // T is fixed for the whole solve, so every tau-only factor of the residual Helmholtz terms is computed once
        // here (as in UpdatePT's density solve) and each iterate only evaluates the delta-dependent exponentials.
        // The ideal part and the tau derivatives are not needed at all: p, the fugacity and their density derivatives
        // depend on alphaR and its delta derivatives only.
        double tau = (double)(TModel.ReducingTemperature / T);
        double logTau = Math.Log(tau);
        TModel isotherm = TModel.AtTau(tau, logTau);
        MolarEnergy RT = local.GasConstant * T;

        // p, dp/drho and g = alphaR + delta alphaR_delta at (T, rho). The fugacity is f = rho R T exp(g), so equal
        // fugacity is ln(rhoL/rhoV) + gL - gV = 0, with rho d(ln f)/drho = (dp/drho) / (RT). That is ln(phiL/phiV) = 0
        // once pL = pV, but well-conditioned: ln(phi) = g - ln(Z) carries the liquid's compressibility Z = p / (rho R T),
        // the remainder of terms of order 1 (1.5e-11 at propane's triple point), whose rounding it amplifies 1/Z times -
        // which left propane's vapor density 3e-4 off at 86 K.
        void Branch(Molarity rho, out Pressure p, out double g, out MolarEnergy dpdrho)
        {
            double delta = (double)(rho / rhoReducing);
            isotherm.ResidualDelta(delta, out double ar, out double a1, out double a2);

            p = rho * RT * (1 + delta * a1);
            g = ar + delta * a1;
            dpdrho = RT * (1.0 + 2.0 * delta * a1 + delta * delta * a2);
        }

        // Newton runs in log-density space, so the logarithms are taken of the plain mol/m3 values.
        double u = Math.Log(rhoV.MolesPerCubicMeter);
        double w = Math.Log((double)(rhoL / rhoV));

        int narrowPolish = 0;
        (double Residual, Pressure P, Molarity L, Molarity V) best = (double.PositiveInfinity, default, default, default);
        Molarity rhoMin = Molarity.FromMolesPerCubicMeter(1e-12);
        Molarity rhoMax = 10.0 * rhoRed;

        for (int iter = 0; iter < maxIts; iter++)
        {
            rhoV = Molarity.FromMolesPerCubicMeter(Math.Exp(u));
            rhoL = Molarity.FromMolesPerCubicMeter(Math.Exp(u + w));

            Branch(rhoV, out Pressure pV, out double gV, out MolarEnergy dpV);
            Branch(rhoL, out Pressure pL, out double gL, out MolarEnergy dpL);

            Pressure F1 = pL - pV;
            double F2 = w + gL - gV;

            // Never tighter than the rounding noise of the liquid's pressure (see ModelLimits.LiquidPressureNoise), nor
            // than what the smallest step of ln(rhoL) = u + w the iterate can take moves it, (dp/drho) rho ulp(u + w):
            // at propane's triple point (u + w = -15 + 25, Z = 1.5e-11) that is 0.12 psat - no liquid density the
            // iterate can represent has the vapor's pressure any closer
            Pressure tolP = Pressure.Max(tolPRel * pV, NoiseMargin * Pressure.Max(ModelLimits<TModel>.LiquidPressureNoise * rhoL * RT,
                Ulp * (Math.Abs(u) + Math.Abs(w)) * (dpL * rhoL).Abs()));

            // The saturation pressure is the vapor's: the liquid's is resolved only to tolP
            bool residualsConverged = F1.Abs() < tolP && Math.Abs(F2) < tolLnF;
            if (residualsConverged && w > NarrowDome)
                return NonTrivial(new SatResult(T, pV, rhoL, rhoV), wAncillary);

            // Polishing a narrow dome (below), a step that does not reduce the residuals any more was driven by their
            // rounding noise, which the ill-conditioned Jacobian maps to ~1e-5 in density a few microK below Tc: the
            // iterate before it is the answer
            if (residualsConverged)
            {
                double residual = Math.Max((double)(F1.Abs() / pV), Math.Abs(F2));
                if (residual >= best.Residual)
                    return NonTrivial(new SatResult(T, best.P, best.L, best.V), wAncillary);
                best = (residual, pV, rhoL, rhoV);
            }

            Pressure a11 = dpL * rhoL - dpV * rhoV;
            Pressure a12 = dpL * rhoL;
            double a21 = (double)((dpL - dpV) / RT);
            double a22 = (double)(dpL / RT);

            Pressure det = a11 * a22 - a12 * a21;
            if (!det.HasValue() || det.Abs() < Pressure.FromPascal(1e-30))
                throw new InvalidOperationException($"Saturation Jacobian singular at iter {iter}.");

            Pressure b1 = -F1;
            double b2 = -F2;

            double du = (double)((b1 * a22 - a12 * b2) / det);
            double dw = (double)((a11 * b2 - b1 * a21) / det);

            // In a narrow dome (the last ~9 mK below Tc) p and ln(f) are nearly flat across it, so converged residuals
            // no longer pin the densities: they still left rhoL, rhoV ~1e-5 off 0.4 mK below Tc. There Newton keeps
            // going until its width step is negligible - or, since that step bottoms out at the rounding noise of the
            // ill-conditioned problem closer to Tc, for at most three more (quadratically converging) steps.
            if (residualsConverged && (Math.Abs(dw) <= 1e-9 * w || ++narrowPolish > 3))
                return NonTrivial(new SatResult(T, pV, rhoL, rhoV), wAncillary);

            // Once Newton's own proposed correction is negligible (~1e-15, pure rounding noise) while the pressure
            // residual is converged, further iteration can only bounce between floating-point-adjacent values - accept
            // the current point rather than exhaust maxIts chasing a residual below the noise floor. [benchmark-guided]
            if (F1.Abs() < tolP && Math.Abs(du) < 1e-11 && Math.Abs(dw) < 1e-11)
                return NonTrivial(new SatResult(T, pV, rhoL, rhoV), wAncillary);

            double lambda = 1.0;
            bool accepted = false;

            for (int damp = 0; damp < 30; damp++)
            {
                double uTry = u + lambda * du;
                double wTry = w + lambda * dw;

                Molarity rhoVTry = Molarity.FromMolesPerCubicMeter(Math.Exp(uTry));
                Molarity rhoLTry = Molarity.FromMolesPerCubicMeter(Math.Exp(uTry + wTry));

                bool ok =
                    rhoVTry > rhoMin &&
                    rhoLTry > rhoVTry &&
                    rhoVTry < rhoMax &&
                    rhoLTry < rhoMax &&
                    wTry > 0.0;

                if (ok)
                {
                    u = uTry;
                    w = wTry;
                    accepted = true;
                    break;
                }

                lambda *= 0.5;
            }

            if (!accepted)
                throw new InvalidOperationException($"Saturation damping failed at iter {iter}. u={u}, w={w}");
        }

        throw new InvalidOperationException("Saturation solver did not converge.");
    }

    // Equal pressure and equal fugacity are also satisfied trivially by rhoL == rhoV, and just below Tc the damped Newton
    // could slide onto it or onto a nearby spurious root. With the old float ancillaries as the start that happened from
    // 405.24 K to 405.38 K: rhoL/rhoV = 1.0002 where the real dome is 1.378 wide, p 1.2e-4 off - and a bare
    // rhoL > 1.000001 rhoV check let it through. The ancillary dome width ln(rhoL/rhoV) is now accurate to ~1e-4 of
    // itself even 10 microK below Tc, so a real solution lies within a factor 2 of it; anything else is a failure, not a
    // saturation state.
    private static SatResult NonTrivial(SatResult sat, double wAncillary)
    {
        double w = Math.Log((double)(sat.RhomolarL / sat.RhomolarV));
        if (!(sat.RhomolarL > 1.000001 * sat.RhomolarV) || (wAncillary > 0 && !(w > 0.5 * wAncillary && w < 2 * wAncillary)))
            throw new InvalidOperationException($"Saturation solver converged to a trivial or spurious root at T={sat.T.Kelvin} K: ln(rhoL/rhoV) = {w}, ancillary {wAncillary}.");
        return sat;
    }

    // Saturation state at a given pressure, solved against the EOS like SolveAtT (no ancillary accuracy limit):
    // Newton on T with the Clausius-Clapeyron slope dp/dT = (s_V - s_L) / (v_V - v_L) around SolveAtT, started
    // from the SaturationTemperature ancillary. That start is already within ~1e-8 K (2e-9 relative in p), so it
    // typically takes one or two SolveAtT calls. The returned Psat is the requested pressure itself.
    public static SatResult SolveAtP<TModel>(this HelmholtzFluid<TModel> local, Pressure p) where TModel : struct, IHelmholtzModel<TModel>
    {
        Pressure Ptriple = local.TripleLiquid.Pressure;
        Pressure Pc = local.Critical.Pressure;

        if (!double.IsFinite(p.Pascal) || p < Ptriple || p >= Pc)
            throw new ArgumentOutOfRangeException(nameof(p), "p must be between the triple-point and critical pressures for saturation.");

        Temperature Ttriple = local.TripleLiquid.Temperature;
        Temperature Tc = local.Critical.Temperature;
        Temperature lowest = Ttriple;
        Temperature highest = Tc - Temperature.FromKelvin(1e-9);
        MolarMass M = local.MolarMass;

        Temperature T = TModel.SaturationTemperature(p).Clamp(lowest, highest);

        const int maxIts = 30;
        for (int iter = 0; iter < maxIts; iter++)
        {
            SatResult sat = local.SolveAtT(T);
            Pressure f = sat.Psat - p;

            // SolveAtT resolves Psat to ~1e-9 relative (its pressure tolerance), so asking for more only makes Newton
            // chase noise-sized steps (it did at ~8 kPa); 2e-9 still pins Tsat to ~1e-10 relative. (Psat is the vapor's
            // pressure, which carries none of the liquid's rounding noise.)
            if (f.Abs() <= 2e-9 * p)
                return new SatResult(sat.T, p, sat.RhomolarL, sat.RhomolarV);

            // Below the EOS's own saturation pressure at the triple point - which CoolProp's tabulated triple-point
            // pressure can be: propane's is 1.2e-3 below it - the dome lies below the triple-point temperature, outside
            // the model's range: the saturation state is the triple point's (as the ancillary tables have it)
            if (T == lowest && f > Pressure.Zero)
                return new SatResult(sat.T, p, sat.RhomolarL, sat.RhomolarV);

            var L = new HelmholtzFluid<TModel> { Temperature = T, Density = sat.RhomolarL * M };
            var V = new HelmholtzFluid<TModel> { Temperature = T, Density = sat.RhomolarV * M };
            MolarEntropy dS = V.MolarEntropy - L.MolarEntropy;
            UnknownUnit dV = 1.0 / sat.RhomolarV - 1.0 / sat.RhomolarL;

            Temperature step = f * dV / dS;
            T = (T - step).Clamp(lowest, highest);

            if (step.Abs() <= Temperature.FromKelvin(1e-10))
            {
                SatResult last = local.SolveAtT(T);
                if ((last.Psat - p).Abs() <= 1e-8 * p)
                    return new SatResult(last.T, p, last.RhomolarL, last.RhomolarV);
                break;
            }
        }

        throw new InvalidOperationException($"SolveAtP did not converge. P={p.Pascal} Pa.");
    }

    // Saturation state at T, the triple point included. Note that CoolProp's tabulated triple-point densities
    // (TripleLiquid/TripleVapor) do not belong to this EOS - at them it gives p = -2.6 MPa for the liquid - so the
    // triple point is solved like any other temperature (its EOS saturation pressure is 6055.8 Pa, vs the tabulated
    // 6091.2 Pa; CoolProp's own QT flash agrees with the EOS value).
    internal static SatResult SaturationAtT<TModel>(this HelmholtzFluid<TModel> local, Temperature T) where TModel : struct, IHelmholtzModel<TModel> => local.SolveAtT(T);

    // The critical point as a degenerate saturation state (both phases at the critical density).
    internal static SatResult CriticalPoint<TModel>(HelmholtzFluid<TModel> local) where TModel : struct, IHelmholtzModel<TModel>
        => new SatResult(local.Critical.Temperature, local.Critical.Pressure, local.Critical.MolarDensity, local.Critical.MolarDensity);
}