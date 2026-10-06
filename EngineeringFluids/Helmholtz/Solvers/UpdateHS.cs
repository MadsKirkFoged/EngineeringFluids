using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using System;

internal static partial class Flash
{
    // Enthalpy + entropy, the way CoolProp's HS flash does it: along an isentrope h rises monotonically with T
    // (dh = v dp there, and p rises with T), so T is found with Brent's method over TS flashes between the triple
    // point and the EOS's maximum temperature. Like CoolProp, inputs that would need a higher temperature fail.
    // Labels come from the final TS flash.
    //
    // Liquid colder than its density maximum (water below ~4 C) breaks that: its entropy RISES with pressure, so along
    // its isentrope p rises as T falls, and at the state's own T the TS flash finds the two-phase state with that entropy
    // (a tiny quality, another enthalpy). The search over T then jumps across the liquid and fails; for such a fluid a
    // failed search is retried as a liquid (TrySolveLiquidHS).
    public static void UpdateHS<TModel>(HelmholtzFluid<TModel> local, Enthalpy enthalpy, SpecificEntropy entropy) where TModel : struct, IHelmholtzModel<TModel>
    {
        if (!enthalpy.HasValue())
            throw new ArgumentOutOfRangeException(nameof(enthalpy), "UpdateHS: enthalpy must be finite.");
        if (!entropy.HasValue())
            throw new ArgumentOutOfRangeException(nameof(entropy), "UpdateHS: entropy must be finite.");

        try
        {
            SolveHSOverTS(local, enthalpy, entropy);
        }
        catch (InvalidOperationException) when (ModelLimits<TModel>.HasDensityMaximum)
        {
            if (!TrySolveLiquidHS(local, enthalpy.JoulePerKilogram, entropy.JoulePerKilogramKelvin))
                throw;
        }
    }

    private static void SolveHSOverTS<TModel>(HelmholtzFluid<TModel> local, Enthalpy enthalpy, SpecificEntropy entropy) where TModel : struct, IHelmholtzModel<TModel>
    {
        local.ClearTwoPhase();

        double hTarget = enthalpy.JoulePerKilogram;
        double hScale = ResidualScale<TModel>(FlashProperty.Enthalpy, hTarget);
        double Tc = local.Critical.Temperature.Kelvin;

        double Residual(double TK)
        {
            // The TS flash is undefined exactly at Tc; the solution is continuous there, so step off it
            if (TK == Tc)
                TK = Math.BitIncrement(TK);
            SetTS(local, Temperature.FromKelvin(TK), entropy);
            return (local.Enthalpy.JoulePerKilogram - hTarget) / hScale;
        }

        bool TryResidual(double TK, out double f)
        {
            try { f = Residual(TK); return true; }
            catch (InvalidOperationException) { f = double.NaN; return false; }
        }

        double lo = local.TripleLiquid.Temperature.Kelvin, hi = local.LimitTemperatureMax.Kelvin;
        if (!TryResidual(lo, out double flo))
        {
            // A dilute gas's entropy can be out of the TS flash's density range at the triple point (n-butane at 1 Pa and
            // 575 K: at 135 K the same s needs less than its 1e-10 mol/m3; isobutane's gas at 0.05 Pa and 450 K: 1e-11
            // mol/m3), while the states above some temperature have it (higher T needs higher density for the same s):
            // then the lower end of the bracket is pulled up to the lowest temperature that has a TS state
            if (!TryResidual(hi, out _))
                throw new InvalidOperationException(
                    $"UpdateHS: no state with s={entropy.JoulePerKilogramKelvin} J/kg/K at the triple-point temperature; the input is outside the supported range.");
            double bad = lo, good = hi;
            for (int i = 0; i < 60; i++)
            {
                double mid = 0.5 * (good + bad);
                if (TryResidual(mid, out _))
                    good = mid;
                else
                    bad = mid;
            }
            lo = good;
            flo = Residual(lo);
        }

        // A low entropy at high T would need a density beyond the EOS's range, so the TS flash fails there. Where it
        // works is a contiguous range from the triple point up (lower T needs lower density for the same s), so the
        // upper end of the bracket is pulled down to the highest temperature that still has a TS state.
        if (!TryResidual(hi, out double fhi))
        {
            double good = lo, bad = hi;
            for (int i = 0; i < 60; i++)
            {
                double mid = 0.5 * (good + bad);
                if (TryResidual(mid, out _))
                    good = mid;
                else
                    bad = mid;
            }
            hi = good;
            fhi = Residual(hi);
        }

        // A state at the EOS's maximum temperature itself can land a rounding error beyond it: then search on to
        // 1.5 x that, as the PH and PS flashes do
        if (Math.Sign(flo) == Math.Sign(fhi) && hi == local.LimitTemperatureMax.Kelvin
            && TryResidual(ExactFlashTmax<TModel>().Kelvin, out double fBeyond) && Math.Sign(fBeyond) != Math.Sign(flo))
        {
            hi = ExactFlashTmax<TModel>().Kelvin;
            fhi = fBeyond;
        }

        // A target at the triple point is that end of the bracket - and one at the top end, too (propane's corner at 650 K
        // and 1 GPa lands a rounding error short of it, and 1.5 x 650 K at that entropy is beyond the EOS's densities)
        if (Math.Abs(flo) <= 1e-9)
        {
            Residual(lo);
            return;
        }
        if (Math.Abs(fhi) <= 1e-9)
        {
            Residual(hi);
            return;
        }

        if (Math.Sign(flo) == Math.Sign(fhi))
            throw new InvalidOperationException(
                $"UpdateHS: could not bracket a solution in [{lo:G6} K, {hi:G6} K]. h={hTarget} J/kg, s={entropy.JoulePerKilogramKelvin} J/kg/K is outside the supported range.");

        double root = RootFinder.Brent(Residual, lo, hi, flo, fhi, xTol: 1e-10);
        if (Math.Abs(Residual(root)) <= 1e-9)
            return;

        // A liquid within a few Pa of saturation has an entropy within DomeEdgeBand of the saturated liquid's, which the
        // TS flash puts ON the saturation line: h jumps there by ~1e-8, at the root itself (ammonia at 200 K, 0.07 Pa
        // above psat; found comparing with CoolProp 8 on a fine grid). Without the band the TS flash is continuous: its
        // root next to the one found is the answer.
        double Unsnapped(double TK)
        {
            if (TK == Tc)
                TK = Math.BitIncrement(TK);
            local.ClearTwoPhase();
            SetTS(local, Temperature.FromKelvin(TK), entropy, snap: false);
            return (local.Enthalpy.JoulePerKilogram - hTarget) / hScale;
        }
        try
        {
            double width = 1e-6 * root;
            double a = Math.Max(root - width, lo), b = Math.Min(root + width, hi), fa = Unsnapped(a), fb = Unsnapped(b);
            if (Math.Sign(fa) != Math.Sign(fb))
            {
                double t = RootFinder.Brent(Unsnapped, a, b, fa, fb, xTol: 1e-12);
                if (Math.Abs(Unsnapped(t)) <= 1e-9)
                    return;
            }
        }
        catch (Exception e) when (e is InvalidOperationException or ArgumentException)
        {
        }
        throw new InvalidOperationException($"UpdateHS: did not converge. h={hTarget} J/kg, s={entropy.JoulePerKilogramKelvin} J/kg/K.");
    }

    // (h, s) of a liquid, solved directly: Newton's method in (tau, delta) on s M/R and h M/(R Tr), from the saturated
    // liquid with that entropy (in cold water s depends on p so little that its T is within ~1 K of the state's up to
    // 100 MPa). In (T, rho) the problem is well conditioned even at the density maximum: there (ds/drho)_T ~ 0, and the
    // Jacobian is ~ (cv/T)(dp/drho)_T/rho. The answer is kept only if it meets the input like the search over T does and
    // is a stable liquid: in the EOS's temperature range, mechanically stable, denser than the saturated liquid at its T
    // and above the melting line.
    private static bool TrySolveLiquidHS<TModel>(HelmholtzFluid<TModel> local, double hTarget, double sTarget) where TModel : struct, IHelmholtzModel<TModel>
    {
        double M = TModel.MolarMass.KilogramPerMole, R = TModel.GasConstant.JoulePerMoleKelvin;
        double Tr = TModel.ReducingTemperature.Kelvin, rhoRed = TModel.ReducingMolarDensity.MolesPerCubicMeter;
        double Ttriple = TModel.TripleLiquid.Temperature.Kelvin;
        double hScale = ResidualScale<TModel>(FlashProperty.Enthalpy, hTarget), sScale = ResidualScale<TModel>(FlashProperty.Entropy, sTarget);

        local.ClearTwoPhase();

        void Set(double TK, double rhomolar)
        {
            local.Temperature = Temperature.FromKelvin(TK);
            local.Density = Molarity.FromMolesPerCubicMeter(rhomolar) * local.MolarMass;
        }

        // The seed: the saturated liquid (by the bubble-density ancillary) with the target entropy, its T clamped to the
        // liquid's range
        double SeedResidual(double TK)
        {
            Set(TK, TModel.BubbleDensity(Temperature.FromKelvin(TK)).MolesPerCubicMeter);
            return local.Entropy.JoulePerKilogramKelvin - sTarget;
        }
        double tLo = Ttriple, tHi = 0.95 * TModel.Critical.Temperature.Kelvin;
        double fLo = SeedResidual(tLo), fHi = SeedResidual(tHi);
        double T = fLo >= 0 ? tLo : fHi <= 0 ? tHi : RootFinder.Brent(SeedResidual, tLo, tHi, fLo, fHi, xTol: 1e-6);
        double tau = Tr / T, delta = TModel.BubbleDensity(Temperature.FromKelvin(T)).MolesPerCubicMeter / rhoRed;

        double sHat = sTarget * M / R, hHat = hTarget * M / (R * Tr);

        // pinT: tau held, delta solved for h alone
        bool Iterate(bool pinT)
        {
            for (int it = 0; it < 50; it++)
            {
                Set(Tr / tau, delta * rhoRed);
                double a0t = local.Alpha0_dTau, a0tt = local.Alpha0_dTau2;
                double ard = local.AlphaR_dDelta, art = local.AlphaR_dTau;
                double ardd = local.AlphaR_dDelta2, artt = local.AlphaR_dTau2, ardt = local.AlphaR_dDeltadTau;

                double g = 1 + tau * (a0t + art) + delta * ard;   // h / (R T)
                double f1 = tau * (a0t + art) - local.Alpha0 - local.AlphaR - sHat;
                double f2 = g / tau - hHat;

                double j11 = tau * (a0tt + artt);
                double j12 = tau * ardt - 1 / delta - ard;
                double j21 = ((a0t + art) + tau * (a0tt + artt) + delta * ardt) / tau - g / (tau * tau);
                double j22 = (tau * ardt + ard + delta * ardd) / tau;
                double det = j11 * j22 - j12 * j21;

                double dTau = pinT ? 0 : -(f1 * j22 - f2 * j12) / det;
                double dDelta = pinT ? -f2 / j22 : -(j11 * f2 - j21 * f1) / det;
                if (!double.IsFinite(dTau) || !double.IsFinite(dDelta))
                    return false;

                // At most 5 % in either per step: a liquid's pressure is steep in delta, and a full step from a poor seed
                // can land beyond the EOS's densities
                double damp = Math.Min(1, 0.05 / Math.Max(Math.Abs(dTau) / tau, Math.Abs(dDelta) / delta));
                tau += damp * dTau;
                delta += damp * dDelta;
                if (!(tau > 0 && delta > 0))
                    return false;
                if (damp == 1 && Math.Abs(dTau) <= 1e-14 * tau && Math.Abs(dDelta) <= 1e-14 * delta)
                    return true;
            }
            return true; // judged by the residual check below
        }

        if (!Iterate(pinT: false))
            return false;

        // A state at the triple-point temperature can land a rounding error below it (inputs from 273.16 K liquid water end
        // up ~5e-12 K under): that is the end of the range, as for the search over T
        bool atTriple = Tr / tau < Ttriple;
        if (atTriple)
        {
            tau = Tr / Ttriple;
            if (!Iterate(pinT: true))
                return false;
        }

        T = atTriple ? Ttriple : Tr / tau;
        Set(T, delta * rhoRed);
        if (!(Math.Abs(local.Enthalpy.JoulePerKilogram - hTarget) <= 1e-9 * hScale)
            || !(Math.Abs(local.Entropy.JoulePerKilogramKelvin - sTarget) <= 1e-9 * sScale))
            return false;

        Temperature t = local.Temperature;
        Pressure p = local.Pressure;
        if (!(T >= Ttriple && t <= TModel.LimitTemperatureMax && p.Pascal > 0 && local.dp_drhomolar_constT.JoulePerMole > 0))
            return false;
        if (t < ModelLimits<TModel>.SaturationTemperatureMax)
        {
            if (TrySaturationAtT(local, t) is not SaturationSolver.SatResult sat || !(local.MolarDensity > sat.RhomolarL && p > sat.Psat))
                return false;
            local.ClearTwoPhase(); // the saturation solve may have used this object
            Set(T, delta * rhoRed);
        }
        if (ModelLimits<TModel>.MayBeBelowMeltingLine(t, p))
        {
            try { CheckMeltingLine(local, t, p); }
            catch (InvalidOperationException) { return false; }
        }
        return true;
    }
}
