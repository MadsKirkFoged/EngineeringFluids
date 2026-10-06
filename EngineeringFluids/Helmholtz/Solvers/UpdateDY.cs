using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using System;

internal static partial class Flash
{
    // Density + enthalpy and density + entropy. Along an isochore both h and s rise monotonically with T - through
    // the dome too (there the DT flash gives the lever-rule mixture) - so T is found with Brent's method over
    // DT flashes, between the triple point and CoolProp's search limit. Labels: CoolProp's plain single-phase rule
    // (its HSU_D flash ends with recalculate_singlephase_phase), Twophase inside the dome.
    public static void UpdateDH<TModel>(HelmholtzFluid<TModel> local, Density density, Enthalpy enthalpy) where TModel : struct, IHelmholtzModel<TModel>
    {
        if (!enthalpy.HasValue())
            throw new ArgumentOutOfRangeException(nameof(enthalpy), "UpdateDH: enthalpy must be finite.");
        UpdateDY(local, density, enthalpy.JoulePerKilogram, FlashProperty.Enthalpy, nameof(UpdateDH));
    }

    public static void UpdateDS<TModel>(HelmholtzFluid<TModel> local, Density density, SpecificEntropy entropy) where TModel : struct, IHelmholtzModel<TModel>
    {
        if (!entropy.HasValue())
            throw new ArgumentOutOfRangeException(nameof(entropy), "UpdateDS: entropy must be finite.");
        UpdateDY(local, density, entropy.JoulePerKilogramKelvin, FlashProperty.Entropy, nameof(UpdateDS));
    }

    private static void UpdateDY<TModel>(HelmholtzFluid<TModel> local, Density density, double yTarget, FlashProperty y, string name) where TModel : struct, IHelmholtzModel<TModel>
    {
        if (!double.IsFinite(density.KilogramPerCubicMeter) || density <= Density.Zero)
            throw new ArgumentOutOfRangeException(nameof(density), $"{name}: density must be positive. D={density.KilogramPerCubicMeter} kg/m3.");

        local.ClearTwoPhase();
        double yScale = ResidualScale<TModel>(y, yTarget);

        double Residual(double TK)
        {
            SetDT(local, density, Temperature.FromKelvin(TK));
            return (Read(local, y) - yTarget) / yScale;
        }

        double lo = local.TripleLiquid.Temperature.Kelvin, hi = ExactFlashTmax<TModel>().Kelvin;
        double flo = Residual(lo), fhi = Residual(hi);

        // A target at the triple point is that end of the bracket
        if (Math.Abs(flo) <= 1e-9)
        {
            Residual(lo);
            if (local.Quality < 0)
                local.SetPhase(local.SinglePhaseLabel());
            return;
        }
        if (Math.Sign(flo) == Math.Sign(fhi))
            throw new InvalidOperationException(
                $"{name}: could not bracket a solution in [{lo:G6} K, {hi:G6} K]. D={density.KilogramPerCubicMeter} kg/m3, {Describe(y, yTarget)} is likely outside the supported range.");

        double root = RootFinder.Brent(Residual, lo, hi, flo, fhi, xTol: 1e-10);
        if (!(Math.Abs(Residual(root)) <= 1e-9) && !TrySingleNearDome(local, density, yTarget, y, yScale, root, lo, hi))
            throw new InvalidOperationException($"{name}: did not converge. D={density.KilogramPerCubicMeter} kg/m3, {Describe(y, yTarget)}.");

        if (local.Quality < 0)
            local.SetPhase(local.SinglePhaseLabel());
    }

    // A liquid a few Pa above its saturation pressure (water: within ~2 Pa, where its density is within DomeEdgeBand of
    // the saturated liquid's) is put ON the saturation line by the DT flash, so h - or s - jumps by ~1e-8 at the
    // root itself and the search above cannot meet the target (water at 332 K, 2 Pa above psat; found comparing with
    // CoolProp 8 on a fine grid). The single-phase isochore is continuous there: its root next to the one found is the
    // answer - if it is a stable state, outside the dome.
    private static bool TrySingleNearDome<TModel>(HelmholtzFluid<TModel> local, Density density, double yTarget, FlashProperty y, double yScale, double root, double lo, double hi) where TModel : struct, IHelmholtzModel<TModel>
    {
        double Single(double TK)
        {
            local.ClearTwoPhase();
            local.Temperature = Temperature.FromKelvin(TK);
            local.Density = density;
            return (Read(local, y) - yTarget) / yScale;
        }

        double width = 1e-6 * root;
        double a = Math.Max(root - width, lo), b = Math.Min(root + width, hi), fa = Single(a), fb = Single(b);
        if (Math.Sign(fa) == Math.Sign(fb))
            return false;
        double T = RootFinder.Brent(Single, a, b, fa, fb, xTol: 1e-12);
        if (!(Math.Abs(Single(T)) <= 1e-9))
            return false;

        // Stable only outside the dome: denser than the saturated liquid or lighter than the saturated vapor
        Temperature t = Temperature.FromKelvin(T);
        Molarity rho = density / local.MolarMass;
        if (t < local.Critical.Temperature && TrySaturationAtT(local, t) is SaturationSolver.SatResult sat
            && rho < sat.RhomolarL && rho > sat.RhomolarV)
            return false;

        Single(T); // the saturation solve may have used this object
        local.SetPhase(local.SinglePhaseLabel());
        return true;
    }
}
