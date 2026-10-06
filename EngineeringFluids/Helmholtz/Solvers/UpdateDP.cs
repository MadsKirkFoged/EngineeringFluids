using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using System;

internal static partial class Update
{
    // The largest relative pressure residual at the dome end of a DP bracket, on the side that would put the root
    // inside the dome, that still counts as "on the saturation line" (see UpdateDP)
    private const double DomeEndTol = 1e-6;

    // Density + pressure. Below Pc the exact saturation state at P decides first: a density between the saturated
    // vapor and liquid densities is two-phase at Tsat. Otherwise p(T) along the isochore is monotonic, and T is
    // found with Brent's method in a bracket that stays out of the dome:
    //   gas (rho < rhoV(P)):    Tsat(P) .. Tmax   (the isochore is superheated vapor above Tsat)
    //   liquid (rho > rhoL(P)): Tdome(rho) .. Tsat(P), Tdome being where the saturated-liquid density equals rho -
    //                           below it the isochore runs inside the dome, where the EOS is unstable
    //   P >= Pc:                above the dome (rho > rhoc: from Tdome, else from Tc - the critical isotherm is
    //                           below Pc for every rho < rhoc) up to Tmax
    // Labels: CoolProp's plain single-phase rule (the DP flash ends with recalculate_singlephase_phase).
    public static void UpdateDP<TModel>(HelmholtzFluid<TModel> local, Density density, Pressure pressure) where TModel : struct, IHelmholtzModel<TModel>
    {
        if (!double.IsFinite(density.KilogramPerCubicMeter) || density <= Density.Zero)
            throw new ArgumentOutOfRangeException(nameof(density), $"UpdateDP: density must be positive. D={density.KilogramPerCubicMeter} kg/m3.");
        if (!double.IsFinite(pressure.Pascal) || pressure <= Pressure.Zero)
            throw new ArgumentOutOfRangeException(nameof(pressure), $"UpdateDP: pressure must be positive. P={pressure.Pascal} Pa.");

        local.ClearTwoPhase();

        Pressure Pc = local.Critical.Pressure;
        Pressure Ptriple = local.TripleLiquid.Pressure;
        Temperature Ttriple = local.TripleLiquid.Temperature;
        Molarity rhoc = local.Critical.MolarDensity;
        Molarity rho = density / local.MolarMass;

        Temperature lo, hi;
        SaturationSolver.SatResult? dome = null;
        if (pressure >= Ptriple && pressure < Pc && TrySolveAtP(local, pressure) is SaturationSolver.SatResult sat)
        {
            dome = sat;
            if (rho >= (1 - DomeEdgeBand) * sat.RhomolarV && rho <= (1 + DomeEdgeBand) * sat.RhomolarL)
            {
                double q = (double)((1.0 / rho - 1.0 / sat.RhomolarL) / (1.0 / sat.RhomolarV - 1.0 / sat.RhomolarL));
                local.SetTwoPhase(sat, Math.Clamp(q, 0.0, 1.0));
                return;
            }

            // Liquid: the ancillary dome temperature can land at or above Tsat for a density just above rhoL, so
            // never start the bracket closer than 0.01 K below Tsat (a slightly stretched liquid there is still
            // below the target pressure).
            (lo, hi) = rho < sat.RhomolarV
                ? (sat.T, ExactFlashTmax<TModel>())
                : (Temperature.Min(LiquidDomeTemperature(local, rho), sat.T - Temperature.FromKelvin(0.01)), sat.T);
        }
        else if (pressure >= Ptriple)
        {
            // At or above Pc - or so close below it that SolveAtP cannot resolve the dome: search above the dome (whose
            // top is the EOS's own critical temperature, below the stated Tc for isobutane: there its isotherms between
            // the two exceed Pc at densities below rhoc)
            lo = rho > rhoc ? LiquidDomeTemperature(local, rho) : ModelLimits<TModel>.SaturationTemperatureMax;
            hi = ExactFlashTmax<TModel>();
        }
        else if (pressure < Ptriple && rho <= local.TripleVapor.MolarDensity)
        {
            // Below the triple-point pressure only vapor exists
            lo = Ttriple;
            hi = ExactFlashTmax<TModel>();
        }
        else
        {
            throw new InvalidOperationException(
                $"UpdateDP: no fluid state at D={density.KilogramPerCubicMeter} kg/m3 and P={pressure.Pascal} Pa (below the triple-point pressure only vapor exists).");
        }

        double Residual(double TK)
        {
            local.Temperature = Temperature.FromKelvin(TK);
            local.Density = density;
            return (double)((local.Pressure - pressure) / pressure);
        }

        double flo = Residual(lo.Kelvin), fhi = Residual(hi.Kelvin);

        // A fluid whose liquid has a density maximum (water, about 4 C): below it the pressure FALLS with T along an
        // isochore, so p(T) has a minimum there and both ends of the bracket can be above the target - with one root
        // on each side of the minimum. CoolProp returns the upper one, so the search restarts at the minimum.
        if (flo > 0 && fhi > 0 && IsochoreMinimum(local, density, lo, hi) is Temperature tMin)
        {
            double fMin = Residual(tMin.Kelvin);
            if (fMin < 0)
            {
                lo = tMin;
                flo = fMin;
            }
        }

        // Next to the dome the bracket ends at Tsat (gas: lo, liquid: hi), where the residual should have the sign that
        // keeps the root outside the dome. Within a few mK of Tc the isotherm is so flat that the saturation solve's own
        // pressure tolerance decides that sign (CO2's saturated vapor 1.7 mK below Tc, as CoolProp has it: +2e-9 at
        // Tsat). A density whose dome end is off by no more than that is on the saturation line.
        if (dome is not null && Math.Sign(flo) == Math.Sign(fhi))
        {
            bool gas = rho < dome.RhomolarV;
            double atDome = gas ? flo : fhi;
            if (Math.Abs(atDome) <= DomeEndTol && (gas ? atDome > 0 : atDome < 0))
            {
                local.SetTwoPhase(dome, gas ? 1.0 : 0.0);
                return;
            }
        }

        if (Math.Sign(flo) == Math.Sign(fhi))
        {
            // A liquid at exactly the triple-point temperature: the root is the bracket's lower end, and its residual is
            // only the rounding of the PT flash that made the density (PT converges p to 1e-8). Checked only here, after
            // the restart above, so a water root above the density maximum is never cut short at the triple point.
            if (lo == Ttriple && Math.Abs(flo) <= 1e-8)
            {
                Residual(lo.Kelvin);
                return;
            }
            throw new InvalidOperationException(
                $"UpdateDP: could not bracket a solution in [{lo.Kelvin:G6} K, {hi.Kelvin:G6} K]. D={density.KilogramPerCubicMeter} kg/m3, P={pressure.Pascal} Pa.");
        }

        double root = RootFinder.Brent(Residual, lo.Kelvin, hi.Kelvin, flo, fhi, xTol: 1e-12);
        // ...to 1e-9, or to the rounding noise of the EOS pressure where that is larger (a liquid at a few kPa: its bulk
        // modulus times ModelLimits.LiquidPressureNoise)
        double residual = Residual(root);
        double noise = 4 * ModelLimits<TModel>.LiquidPressureNoise * (double)(local.MolarDensity * local.GasConstant * local.Temperature / pressure);
        if (!(Math.Abs(residual) <= Math.Max(1e-9, noise)))
            throw new InvalidOperationException($"UpdateDP: did not converge. D={density.KilogramPerCubicMeter} kg/m3, P={pressure.Pascal} Pa.");
    }

    // The temperature in [lo, hi] where p falls to its minimum along the isochore at density, i.e. where (dp/dT) at
    // constant density = rho R (1 + delta alphaR_delta - delta tau alphaR_deltatau) changes sign; null when it does not
    // (p rises with T across the whole bracket, as it does for every fluid without a liquid density maximum).
    private static Temperature? IsochoreMinimum<TModel>(HelmholtzFluid<TModel> local, Density density, Temperature lo, Temperature hi) where TModel : struct, IHelmholtzModel<TModel>
    {
        double Slope(double TK)
        {
            local.Temperature = Temperature.FromKelvin(TK);
            local.Density = density;
            return 1 + local.Delta * local.AlphaR_dDelta - local.Delta * local.Tau * local.AlphaR_dDeltadTau;
        }

        double sLo = Slope(lo.Kelvin), sHi = Slope(hi.Kelvin);
        if (!(sLo < 0 && sHi > 0))
            return null;
        return Temperature.FromKelvin(RootFinder.Brent(Slope, lo.Kelvin, hi.Kelvin, sLo, sHi, xTol: 1e-9));
    }

    // Temperature at which the saturated-liquid density equals rho (the ancillary fit, inverted by bisection - it
    // only has to keep the bracket out of the dome, not be exact). Denser than the densest saturated liquid: the
    // triple point. The saturated liquid of most fluids is densest at the triple point; water's is densest at about
    // 4 C, and a density between those two values meets the saturated liquid twice - this returns the upper crossing,
    // the one bounding the liquid above the density maximum (where CoolProp's DP flash lands).
    private static Temperature LiquidDomeTemperature<TModel>(HelmholtzFluid<TModel> local, Molarity rho) where TModel : struct, IHelmholtzModel<TModel>
    {
        Temperature lo = ModelLimits<TModel>.DensestLiquidTemperature;
        Temperature hi = local.Critical.Temperature;
        if (rho >= TModel.BubbleDensity(lo))
            return local.TripleLiquid.Temperature;

        for (int i = 0; i < 60; i++)
        {
            Temperature mid = 0.5 * (lo + hi);
            if (TModel.BubbleDensity(mid) > rho)
                lo = mid;
            else
                hi = mid;
        }
        return lo;
    }
}
