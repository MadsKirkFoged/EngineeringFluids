using EngineeringFluids.Fluids;
using EngineeringFluids.Helmholtz.Solvers;
using EngineeringUnits.Fast;
using System.ComponentModel;
using static EngineeringFluids.Helmholtz.Phase;

// Binary compatibility with EngineeringFluids 0.1.4, which SharpFluids 3.0.518 is compiled against: there the updates
// were extension methods on Ammonia in this global class (SharpFluids calls them in its Ammonia routing). They are
// instance methods of HelmholtzFluid<TModel> now; these forward to them. Without them SharpFluids' calls would fail
// with MissingMethodException and it would quietly fall back to CoolProp. New code calls the instance methods.
[EditorBrowsable(EditorBrowsableState.Never)]
public static class Update
{
    public static void UpdatePT(this Ammonia local, Pressure pTarget, Temperature t) => local.UpdatePT(pTarget, t);
    public static void UpdatePT(this Ammonia local, Pressure pTarget, Temperature t, Phases phaseHint) => local.UpdatePT(pTarget, t, phaseHint);
    public static void UpdatePH(this Ammonia local, Pressure pTarget, Enthalpy hTarget) => local.UpdatePH(pTarget, hTarget);
    public static void UpdatePHExact(this Ammonia local, Pressure pTarget, Enthalpy hTarget) => local.UpdatePHExact(pTarget, hTarget);
    public static void UpdatePS(this Ammonia local, Pressure pTarget, SpecificEntropy sTarget) => local.UpdatePS(pTarget, sTarget);
    public static void UpdatePSExact(this Ammonia local, Pressure pTarget, SpecificEntropy sTarget) => local.UpdatePSExact(pTarget, sTarget);
    public static void UpdatePX(this Ammonia local, Pressure pTarget, double quality) => local.UpdatePX(pTarget, quality);
    public static void UpdatePXExact(this Ammonia local, Pressure pTarget, double quality) => local.UpdatePXExact(pTarget, quality);
    public static void UpdateTX(this Ammonia local, Temperature tTarget, double quality) => local.UpdateTX(tTarget, quality);
    public static void UpdateXT(this Ammonia local, double quality, Temperature tTarget) => local.UpdateXT(quality, tTarget);
    public static void UpdateTXExact(this Ammonia local, Temperature tTarget, double quality) => local.UpdateTXExact(tTarget, quality);
    public static void UpdateXTExact(this Ammonia local, double quality, Temperature tTarget) => local.UpdateXTExact(quality, tTarget);
    public static void UpdateTS(this Ammonia local, Temperature temperature, SpecificEntropy entropy) => local.UpdateTS(temperature, entropy);
    public static void UpdateHS(this Ammonia local, Enthalpy enthalpy, SpecificEntropy entropy) => local.UpdateHS(enthalpy, entropy);
    public static void UpdateDT(this Ammonia local, Density density, Temperature temperature) => local.UpdateDT(density, temperature);
    public static void UpdateDP(this Ammonia local, Density density, Pressure pressure) => local.UpdateDP(density, pressure);
    public static void UpdateDH(this Ammonia local, Density density, Enthalpy enthalpy) => local.UpdateDH(density, enthalpy);
    public static void UpdateDS(this Ammonia local, Density density, SpecificEntropy entropy) => local.UpdateDS(density, entropy);
}

namespace EngineeringFluids.Helmholtz.Solvers
{
    // The 0.1.4 signatures of the saturation solves (see Update above)
    public static partial class SaturationSolver
    {
        [EditorBrowsable(EditorBrowsableState.Never)]
        public static SatResult SolveAtT(this Ammonia local, Temperature T) => SolveAtT<AmmoniaModel>(local, T);

        [EditorBrowsable(EditorBrowsableState.Never)]
        public static SatResult SolveAtP(this Ammonia local, Pressure p) => SolveAtP<AmmoniaModel>(local, p);
    }
}
