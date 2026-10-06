using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using static EngineeringFluids.Helmholtz.Phase;

internal static partial class Flash
{
    public static void UpdatePT<TModel>(HelmholtzFluid<TModel> local, Pressure pTarget, Temperature t) where TModel : struct, IHelmholtzModel<TModel>
        => UpdatePTCore(local, pTarget, t, Phases.Unknown, strictHint: false);

    public static void UpdatePT<TModel>(HelmholtzFluid<TModel> local, Pressure pTarget, Temperature t, Phases phaseHint) where TModel : struct, IHelmholtzModel<TModel>
        => UpdatePTCore(local, pTarget, t, phaseHint, strictHint: true);

    private static void UpdatePTCore<TModel>(HelmholtzFluid<TModel> local, Pressure pTarget, Temperature t, Phases phaseHint, bool strictHint) where TModel : struct, IHelmholtzModel<TModel>
    {

        // Match CoolProp behavior: PT sets single-phase state and Q=-1
        local.ClearTwoPhase();
        local.Temperature = t;

        Temperature T = t;
        Pressure p = pTarget;

        // Determine phase (or honor imposed phase)
        Phases phase;
        if (strictHint)
        {
            if (phaseHint != Phases.Liquid && phaseHint != Phases.Gas)
                throw new ArgumentException($"Strict UpdatePT requires phaseHint=Liquid or Gas, got {phaseHint}");

            phase = phaseHint;
        }
        else
        {
            if (ModelLimits<TModel>.MayBeBelowMeltingLine(T, p))
                CheckMeltingLine(local, T, p);

            phase = DeterminePhaseCheapPure(local, T, p);

            // CoolProp-like: PT for pure fluids does not support two-phase; throw if near saturation
            if (phase == Phases.Twophase)
            {
                throw new InvalidOperationException(
                    $"UpdatePT: (T,P) is in/near two-phase region for pure fluid. " +
                    $"Use UpdatePQ/UpdateQT or UpdatePT with phaseHint. T={T.Kelvin} K, P={p.Pascal} Pa.");
            }
        }

        // Build a cheap density guess (reusing the dew-density ancillary lookup, if any,
        // instead of recomputing it inside SolveRhoMolar_TP for the gas-phase bound).
        Molarity rhoGuess = GuessRhoMolar(local, T, p, phase, out Molarity? rhoDewAncillary);

        // Solve for molar density
        Molarity rhomolar = SolveRhoMolar_TP(local, T, p, phase, rhoGuess, rhoDewAncillary);

        // Set final state
        local.Density = rhomolar * local.MolarMass;
        local.SetPhase(strictHint ? phase : PhaseAfterPT(local, T, p, phase));
    }

    // CoolProp's limits (its PT phase determination): above the triple-point pressure the liquid ends at the melting
    // temperature, with 1 mK tolerance - above the critical pressure too, from CoolProp 8 on (6.4 checked nothing there) -
    // and for a fluid without a melting line (ammonia, R134a) at Tmin, the triple point, between the triple-point and
    // critical pressures; below the triple-point pressure only vapor above the triple-point temperature exists.
    // (CoolProp 8's superancillary phase determination skips the Tmin check of a fluid without a melting line - its
    // ancillary one still makes it - and accepts their liquid below the triple point: that is not reproduced. Nor is
    // what it does between 0.9999 x the triple-point pressure and the melting line's own p_min, which it does not check:
    // here the line is taken to end at the triple point.)
    private static void CheckMeltingLine<TModel>(HelmholtzFluid<TModel> a, Temperature T, Pressure p) where TModel : struct, IHelmholtzModel<TModel>
    {
        Pressure Ptriple = a.TripleLiquid.Pressure;
        if (p > a.Critical.Pressure)
        {
            if (ModelLimits<TModel>.HasMeltingLine)
            {
                Temperature TmAbove = TModel.MeltingTemperature(p);
                if (T < TmAbove - Temperature.FromKelvin(0.001))
                    throw new InvalidOperationException($"UpdatePT: T={T.Kelvin} K is below the melting temperature {TmAbove.Kelvin} K at P={p.Pascal} Pa.");
            }
            return;
        }

        if (p < 0.9999 * Ptriple)
        {
            if (!(T > a.TripleLiquid.Temperature))
                throw new InvalidOperationException(
                    $"UpdatePT: below the triple-point pressure only vapor above the triple-point temperature exists. T={T.Kelvin} K, P={p.Pascal} Pa.");
            return;
        }

        Temperature Tm = ModelLimits<TModel>.HasMeltingLine ? TModel.MeltingTemperature(Pressure.Max(p, Ptriple)) : a.TripleLiquid.Temperature;
        if (T < Tm - Temperature.FromKelvin(0.001))
            throw new InvalidOperationException(
                $"UpdatePT: T={T.Kelvin} K is below the {(ModelLimits<TModel>.HasMeltingLine ? "melting" : "triple-point")} temperature {Tm.Kelvin} K at P={p.Pascal} Pa.");
    }

    // CoolProp's label for a PT state (T_phase_determination_pure_or_pseudopure with P given): above Tc by
    // P vs Pc, exactly at Tc by P vs Pc (including the critical point itself), below Tc SupercriticalLiquid
    // above Pc and otherwise liquid/gas from the saturation pressure (the solver's own branch).
    private static Phases PhaseAfterPT<TModel>(HelmholtzFluid<TModel> a, Temperature T, Pressure p, Phases solverBranch) where TModel : struct, IHelmholtzModel<TModel>
    {
        // CoolProp's _crit.T here is the EOS's reducing temperature (R134a 374.18 K, isobutane 407.81 K; the stated Tc for the
        // others), while its _crit.p is the stated Pc
        Temperature Tc = TModel.ReducingTemperature;
        Pressure Pc = a.Critical.Pressure;

        if (T > Tc)
            return p > Pc ? Phases.Supercritical : Phases.SupercriticalGas;
        if (T == Tc)
            return p == Pc ? Phases.CriticalPoint : p > Pc ? Phases.SupercriticalLiquid : Phases.SupercriticalGas;
        if (p > Pc)
            return Phases.SupercriticalLiquid;
        return solverBranch;
    }

    /// <summary>
    /// Cheap phase discrimination for pure fluids using psat(T) ancillary.
    /// Returns Gas/Liquid/Supercritical/Twophase.
    /// </summary>
    private static Phases DeterminePhaseCheapPure<TModel>(HelmholtzFluid<TModel> a, Temperature T, Pressure p) where TModel : struct, IHelmholtzModel<TModel>
    {
        // Where the EOS's own dome ends below the stated Tc (isobutane) its isotherms have no loop from there up
        if (T >= ModelLimits<TModel>.SaturationTemperatureMax)
            return Phases.Supercritical;

        // Like CoolProp: near triple, phase determination is tricky; we still use psat(T) but keep a tight two-phase band. [1](https://coolprop.org/_static/doxygen/html/_helmholtz_e_o_s_mixture_backend_8cpp_source.html)
        Pressure psat = TModel.SaturationPressure(T);

        // Two-phase ambiguity band. Start tight; widen slightly only if you see false positives.
        double rel = (double)((p - psat).Abs() / Pressure.Max(psat, Pressure.FromPascal(1.0)));
        if (rel < 1e-6)
            return Phases.Twophase;

        return (p > psat) ? Phases.Liquid : Phases.Gas;
    }

    /// <summary>
    /// Phase-aware molar density guess.
    /// </summary>
    private static Molarity GuessRhoMolar<TModel>(HelmholtzFluid<TModel> a, Temperature T, Pressure p, Phases phase, out Molarity? rhoDewAncillary) where TModel : struct, IHelmholtzModel<TModel>
    {
        rhoDewAncillary = null;

        // Ideal gas is a robust guess for vapor/supercritical-gas-like states
        Molarity rhoIdeal = p / (a.GasConstant * T);
        rhoIdeal = Molarity.Max(rhoIdeal, Molarity.FromMolesPerCubicMeter(1e-12));

        if (phase == Phases.Gas)
        {
            // The dew-point ancillary density is only representative right at the
            // saturation dome. Away from it - which is most of the vapor region - it can
            // be many times denser than the true root, costing several extra Newton
            // iterations to correct. A sweep over the full T/P range (see PR discussion)
            // showed ideal gas alone matches or beats every dew-density-assisted variant
            // on average Newton iteration count (~2.9 either way) while avoiding the
            // ancillary lookups entirely, so it's used unconditionally here. The dew
            // density is still looked up separately in SolveRhoMolar_TP, where it is
            // load-bearing as a safety bound against crossing onto the liquid branch.
            // [benchmark-guided]
            return rhoIdeal;
        }

        if (phase == Phases.Liquid)
        {
            // Unlike vapor, liquid is nearly incompressible, so the bubble-point ancillary
            // density stays a good guess far above Psat(T), not just at the dome. Confirmed
            // by sweep: dropping it roughly doubles average Newton iterations and makes the
            // solver fail outright on many points using the fallback guess alone.
            // [benchmark-guided]
            // Below the triple point (supercooled water above its melting line, or any liquid above Pc) the triple-point
            // liquid is the start: without one Newton begins inside the unstable loop and cannot recover
            if (T < a.Critical.Temperature - TemperatureMargin)
            {
                Molarity rhoL = TModel.BubbleDensity(Temperature.Max(T, a.TripleLiquid.Temperature));
                if (rhoL.HasValue() && rhoL.IsAboveZero())
                    return Molarity.Max(Molarity.FromMolesPerCubicMeter(1e-12), Molarity.Min(rhoL, 20.0 * TModel.ReducingMolarDensity));
            }

            // Fallback: dense guess
            return Molarity.Max(1.5 * TModel.ReducingMolarDensity, 50.0 * rhoIdeal);
        }

        // Supercritical fallback
        return Molarity.Max(rhoIdeal, 0.5 * TModel.ReducingMolarDensity);
    }

    // Keeps the ancillary lookups away from the critical point. They are fitted from the triple point up, so the
    // triple point itself is included: SharpFluids clamps to exactly LimitTemperatureMin = Ttriple, and without a
    // bubble-density guess the liquid solve there used to fail to bracket at every pressure.
    private static readonly Temperature TemperatureMargin = Temperature.FromKelvin(1e-6);

    /// <summary>
    /// Solve rhomolar from (T,P) for a single-phase branch using safeguarded Newton + bisection fallback.
    /// Mirrors CoolProp's "Newton-first, bounded fallback" philosophy. [1](https://coolprop.org/_static/doxygen/html/_helmholtz_e_o_s_mixture_backend_8cpp_source.html)
    /// </summary>
    private static Molarity SolveRhoMolar_TP<TModel>(HelmholtzFluid<TModel> a, Temperature T, Pressure pTarget, Phases phase, Molarity rhoGuess, Molarity? rhoDewAncillary = null, bool warmStart = false) where TModel : struct, IHelmholtzModel<TModel>
    {
        // The density scale of the bounds, guesses and candidates below: the EOS's reducing density (a fixed parameter of the
        // EOS), not the critical density CoolProp reports, which it now locates numerically and may move with a version
        Molarity rhoRed = TModel.ReducingMolarDensity;

        // Global bounds
        Molarity rhoMin = Molarity.FromMolesPerCubicMeter(1e-12);
        Molarity rhoMax = 20.0 * rhoRed;

        // Phase-aware bounds to avoid crossing branches
        if (phase == Phases.Gas)
        {
            // 0.95*rhoRed alone is only a tight bound near the critical point; far below Tc the
            // real vapor branch tops out at the saturated-vapor (dew) density for this T, which can be
            // orders of magnitude smaller. Without this, the solver can wander onto the spurious
            // liquid-branch root of the (non-monotonic, sub-critical) p(rho) curve. [reported bug]
            Molarity gasBound = 0.95 * rhoRed;
            Temperature Tc = a.Critical.Temperature;
            Temperature Ttriple = a.TripleLiquid.Temperature;

            // At and above Tc p(rho) has a single root - no liquid branch to keep away from; within the margin below Tc the
            // vapor root is still below rhoc
            if (T >= Tc)
                gasBound = rhoMax;
            else if (T >= Tc - TemperatureMargin)
                gasBound = a.Critical.MolarDensity;

            if (T >= Ttriple && T < Tc - TemperatureMargin)
            {
                // Reuse the dew density already computed by GuessRhoMolar for the initial
                // guess instead of evaluating the same ancillary polynomial a second time.
                Molarity rhoDew = rhoDewAncillary is { } cached && cached.HasValue() && cached.IsAboveZero()
                    ? cached
                    : TModel.DewDensity(T);
                if (rhoDew.HasValue() && rhoDew.IsAboveZero())
                {
                    // Small safety factor tolerates ancillary/EOS mismatch right at the dome.
                    gasBound = Molarity.Min(gasBound, 1.2 * rhoDew);

                    // ...but never below the saturated vapor itself: within a few mK of Tc it is denser than 0.95 rhoc
                    gasBound = Molarity.Max(gasBound, 1.02 * rhoDew);
                }
            }

            rhoMax = Molarity.Min(rhoMax, gasBound);
        }
        else if (phase == Phases.Liquid)
        {
            // Above the critical density - or, within a few mK of Tc where the saturated liquid is less dense than 1.05 rhoc,
            // just below the saturated liquid
            Molarity liquidBound = 1.05 * rhoRed;
            if (T >= a.TripleLiquid.Temperature && T < a.Critical.Temperature - TemperatureMargin)
                liquidBound = Molarity.Min(liquidBound, 0.98 * TModel.BubbleDensity(T));
            rhoMin = Molarity.Max(rhoMin, liquidBound);
        }

        Molarity rho = rhoGuess.Clamp(rhoMin, rhoMax);

        // Residual scaled by pTarget (CoolProp often uses scaled residuals in solver wrappers; see DP residual example). [1](https://coolprop.org/_static/doxygen/html/_helmholtz_e_o_s_mixture_backend_8cpp_source.html)
        static double Resid(Pressure pEOS, Pressure pTarget) => (double)((pEOS - pTarget) / pTarget);

        Molarity rhoReducing = TModel.ReducingMolarDensity;
        MolarEntropy RGas = a.GasConstant;

        // T (and hence tau = Tr/T) is fixed for this whole density solve - only delta
        // (i.e. rho) changes between Newton iterations. Each residual term's tau^t /
        // exp(-beta*(tau-gamma)^2) factors were previously recomputed from scratch on every
        // iteration even though they never change; the model's isotherm evaluator computes
        // them once here (for ammonia that removes ~30 Math.Exp/Math.Log calls per Newton
        // step, 3 residual classes x up to 20 iterations otherwise). [benchmark-guided]
        double tauFixed = (double)(TModel.ReducingTemperature / T);
        double logTauFixed = Math.Log(tauFixed);
        TModel isotherm = TModel.AtTau(tauFixed, logTauFixed);

        // Fused (P, dP/drho) evaluation for the Newton loop. The loop needs both
        // alphaR_dDelta and alphaR_dDelta2 every iteration; calling them as two
        // independent methods (as `a.Pressure` + `a.dp_drhomolar_constT`
        // used to) redundantly recomputes the same tauPow/exp terms twice per
        // residual class. This evaluates each residual class exactly once per
        // iteration and also skips mutating `a.Temperature`/`a.Density` every step
        // (the caller sets the final state from the returned rho anyway). [benchmark-guided]
        void EvalPressure(Molarity rho_, out Pressure pEOS_, out MolarEnergy dpdrho_)
        {
            double delta = (double)(rho_ / rhoReducing);

            isotherm.ResidualDelta(delta, out double dDelta, out double dDelta2);

            MolarEnergy RT = RGas * T;
            pEOS_ = rho_ * RT * (1.0 + delta * dDelta);
            dpdrho_ = RT * (1.0 + 2.0 * delta * dDelta + delta * delta * dDelta2);
        }

        // The rounding noise of the EOS pressure at rho, relative to pTarget (as in UpdateDP): a dense liquid's p = rho R T Z
        // carries that of its tiny Z, rho R T times over. It exceeds the 1e-8 tolerance only for a liquid at a few Pa to a
        // few kPa - n-butane below 150 K (1.8e-6 of 1 Pa at its triple point, where Newton used to bounce until the
        // bisection fallback found a root of the unstable branch instead), propane and isobutane liquid at 1 Pa (which
        // failed to bracket or threw), water below 9.6 kPa - and is a no-op elsewhere. (ModelLimits.LiquidPressureNoise is
        // measured over neighbouring densities, so it includes the pressure step of one ulp of the density, rho dp/drho
        // 2^-52: the two agree to within 15% for ammonia, n-butane, R134a and propane; water's evaluation noise is 55x it.)
        UnknownUnit noisePerDensity = 4 * ModelLimits<TModel>.LiquidPressureNoise * RGas * T / pTarget;
        double LiquidNoise(Molarity rho_) => (double)(rho_ * noisePerDensity);

        // Supercritical spans orders of magnitude in density between low-P (near-ideal-gas)
        // and high-P (liquid-like) states, and the single fixed guess (ideal gas, floored at
        // 0.5x critical density) is only close for a narrow slice of that range - a sweep
        // across the whole supercritical dome measured ~15 average Newton iterations as a
        // result. Pressure is monotonic in density here (single branch, no dome ambiguity),
        // so trying a handful of candidate densities spanning that range and starting Newton
        // from whichever has the smallest residual is safe (can only pick a better start,
        // never a wrong branch) and cut the average to ~7 Newton iterations plus the 5 trial
        // evaluations (~12 total EOS evaluations vs ~15 before). [benchmark-guided]
        // Newton needs (pEOS, dpdrho) at the starting rho for its very first step anyway;
        // capturing them here instead of throwing them away avoids that first iteration
        // re-evaluating the exact same point from scratch (one full EvalPressure call - all
        // ~15 Exp calls across the 3 residual classes - saved on every supercritical call).
        bool havePrimedEval = false;
        Pressure primedPEOS = Pressure.Zero;
        MolarEnergy primedDpDrho = MolarEnergy.Zero;

        // (A warm start - the converged density of a nearby temperature on the same isobar, from the PH and PS flashes - is
        // usually closer than any candidate: above Tc p(rho) has one root, so Newton from it cannot land on a wrong one. It
        // is evaluated first - Newton reuses that as its first iteration - and the scan only runs when it is far off, as
        // when the previous trial temperature was distant.)
        if (phase == Phases.Supercritical && warmStart)
        {
            EvalPressure(rho, out primedPEOS, out primedDpDrho);
            havePrimedEval = true;
        }
        // A dilute supercritical gas (an ideal-gas density below the lowest candidate, 0.15 rhoRed) starts from the ideal gas
        // itself: Z is near 1 there, and above Tc p(rho) has one root. Every candidate below is orders of magnitude too dense
        // for it, and Newton - its steps limited to 500 mol/m3 - used to run out and fall back to bisection: ammonia at
        // 410 K and 100 Pa took 20 us instead of 3, and met the pressure only to 1e-8.
        Molarity rhoIdealGas = pTarget / (RGas * T);
        if (phase == Phases.Supercritical && !warmStart && rhoIdealGas < 0.15 * rhoRed)
        {
            rho = rhoIdealGas.Clamp(rhoMin, rhoMax);
        }
        else if (phase == Phases.Supercritical && (!warmStart || Math.Abs(Resid(primedPEOS, pTarget)) > 0.5))
        {
            Span<Molarity> candidates = stackalloc Molarity[] { rho, 0.15 * rhoRed, 0.5 * rhoRed, 1.5 * rhoRed, 4.0 * rhoRed };
            double bestAbsF = double.PositiveInfinity;
            Molarity bestRho = rho;
            Pressure bestPEOS = Pressure.Zero;
            MolarEnergy bestDpDrho = MolarEnergy.Zero;
            foreach (Molarity cand in candidates)
            {
                Molarity c = cand.Clamp(rhoMin, rhoMax);
                EvalPressure(c, out Pressure pEOS, out MolarEnergy dpdrho);
                double absF = Math.Abs(Resid(pEOS, pTarget));
                if (absF < bestAbsF)
                {
                    bestAbsF = absF;
                    bestRho = c;
                    bestPEOS = pEOS;
                    bestDpDrho = dpdrho;
                }
            }
            rho = bestRho;
            primedPEOS = bestPEOS;
            primedDpDrho = bestDpDrho;
            havePrimedEval = true;
        }

        // Safeguarded Newton
        const int newtonIts = 20;
        // Convergence is on a dimensionless pressure residual, and Newton's quadratic
        // convergence means loosening this by 2 orders of magnitude from 1e-10 saves a
        // fraction of an iteration on nearly every call (measured ~5-10% fewer average
        // iterations across gas/liquid/supercritical) for free, since every downstream
        // property only needs ~1e-5 relative accuracy anyway. Verified by sweeping the
        // whole domain and checking the back-calculated pressure never drifts more than
        // 1 Pa from the target: 1e-8 has zero such points; 1e-7 already produces some.
        // [benchmark-guided]
        const double tol = 1e-8;

        // Newton steps are limited to +-500 mol/m3.
        Molarity maxStep = Molarity.FromMolesPerCubicMeter(500);

        Molarity lo = rhoMin, hi = rhoMax;
        double fLo = double.NaN, fHi = double.NaN;
        bool bracketReady = false;

        for (int i = 0; i < newtonIts; i++)
        {
            Pressure pEOS;
            MolarEnergy dpdrho;
            if (havePrimedEval)
            {
                pEOS = primedPEOS;
                dpdrho = primedDpDrho;
                havePrimedEval = false;
            }
            else
            {
                EvalPressure(rho, out pEOS, out dpdrho);
            }

            double f = Resid(pEOS, pTarget);

            // Near the critical point the isotherm is nearly flat (rho dp/drho << p), and a pressure residual of 1e-8 leaves the
            // density uncertain by 1e-8 p / (rho dp/drho) - 1e-4 a few mK from Tc, enough to make h(T) along an isobar noisy.
            // There the tolerance shrinks with the slope, keeping the density to ~1e-8; elsewhere it is unchanged.
            double stiffness = (double)(dpdrho * rho / pTarget);
            double tolHere = stiffness < 0.1 ? tol * Math.Max(10 * stiffness, 1e-5) : Math.Max(tol, LiquidNoise(rho));

            if (Math.Abs(f) < tolHere)
            {
                // One more Newton step from the evaluation already in hand - no EOS call - takes the density from the
                // tolerance's ~1e-8 / stiffness to near rounding (the convergence is quadratic). Without it a liquid
                // 8 mK below CO2's Tc (stiffness 0.3, cp 8e6 J/kg/K) carried ~4 J/kg of noise in h, more than the
                // gap between the saturated liquid and a PH target 0.002 J/kg below it.
                Molarity polished = rho - f / (dpdrho / pTarget);
                if (dpdrho.IsAboveZero() && polished.HasValue() && (polished - rho).Abs() <= 1e-6 * rho)
                    rho = polished;
                SetState(a, T, rho);
                return rho;
            }

            if (!dpdrho.IsAboveZero() || !dpdrho.HasValue())
                break;

            // df/drho = (1/pTarget) * dpdrho
            Molarity step = f / (dpdrho / pTarget);
            // After 10 steps the start is far off (a liquid compressed to ~1 GPa is 25% denser than when saturated): allow
            // steps of 10% of the density from then on
            Molarity stepLimit = i < 10 ? maxStep : Molarity.Max(maxStep, 0.1 * rho);
            step = step.Clamp(-stepLimit, stepLimit);
            Molarity rhoNew = rho - step;

            // If newton steps out of range, prepare a bracket and switch to fallback
            if (!rhoNew.HasValue() || rhoNew <= rhoMin || rhoNew >= rhoMax)
            {
                bracketReady = TryBracket(a, T, pTarget, rhoMin, rhoMax, out lo, out hi, out fLo, out fHi);
                break;
            }

            // Mild damping near bounds
            if (rhoNew < rhoMin)
                rhoNew = 0.5 * (rho + rhoMin);
            if (rhoNew > rhoMax)
                rhoNew = 0.5 * (rho + rhoMax);

            rho = rhoNew;
        }

        if (!bracketReady)
        {
            bracketReady = TryBracket(a, T, pTarget, rhoMin, rhoMax, out lo, out hi, out fLo, out fHi);
        }

        if (!bracketReady)
            throw new InvalidOperationException($"UpdatePT: could not bracket density root. T={T.Kelvin} K, P={pTarget.Pascal} Pa.");

        // Bisection fallback (simple and robust)
        for (int i = 0; i < 80; i++)
        {
            Molarity mid = 0.5 * (lo + hi);
            EvalPressure(mid, out Pressure pMid, out MolarEnergy dpdrhoMid);
            double fMid = Resid(pMid, pTarget);
            double stiffMid = (double)(dpdrhoMid * mid / pTarget);

            // The same slope-scaled tolerance as the Newton steps (near the critical point a 1e-8 pressure residual is not
            // a converged density)
            if (Math.Abs(fMid) < (stiffMid < 0.1 ? tol * Math.Max(10 * stiffMid, 1e-5) : Math.Max(tol, LiquidNoise(mid))))
            {
                // The same last Newton step as above, from the evaluation in hand: the bisection stops at a 1e-8 residual
                Molarity polished = mid - fMid / (dpdrhoMid / pTarget);
                if (dpdrhoMid.IsAboveZero() && polished.HasValue() && polished > Molarity.Min(lo, hi) && polished < Molarity.Max(lo, hi))
                    mid = polished;
                SetState(a, T, mid);
                return mid;
            }

            if (Math.Sign(fMid) == Math.Sign(fLo))
            {
                lo = mid;
                fLo = fMid;
            }
            else
            {
                hi = mid;
                fHi = fMid;
            }
        }

        // 80 halvings have shrunk the bracket to rounding level. If the pressure still does not match, the
        // bracket held a discontinuity (e.g. NaN from the EOS) rather than a root - never return that silently.
        Molarity last = 0.5 * (lo + hi);
        SetState(a, T, last);
        if (!(Math.Abs(Resid(a.Pressure, pTarget)) <= Math.Max(1e-6, LiquidNoise(last))))
            throw new InvalidOperationException($"UpdatePT: density bisection did not converge. T={T.Kelvin} K, P={pTarget.Pascal} Pa.");
        return last;

        static void SetState(HelmholtzFluid<TModel> a, Temperature T, Molarity rhomolar)
        {
            a.Temperature = T;
            a.Density = rhomolar * a.MolarMass;
        }


        static bool TryBracket(HelmholtzFluid<TModel> a, Temperature T, Pressure pTarget, Molarity rhoMin, Molarity rhoMax,
            out Molarity lo, out Molarity hi, out double fLo, out double fHi)
        {
            lo = rhoMin;
            hi = rhoMax;

            SetState(a, T, lo);
            fLo = (double)((a.Pressure - pTarget) / pTarget);

            SetState(a, T, hi);
            fHi = (double)((a.Pressure - pTarget) / pTarget);

            return Math.Sign(fLo) != Math.Sign(fHi) &&
                   double.IsFinite(fLo) && double.IsFinite(fHi);
        }
    }


}
