#if NET10_0_OR_GREATER
// PROPOSAL - not part of the EngineeringFluids build. A drop-in replacement for SharpFluids'
// "SharpFluids files/FluidUpdatesEngineeringFluids.cs" that routes every fluid EngineeringFluids has (Ammonia, Water,
// ...) instead of Ammonia only. It needs EngineeringFluids with IEngineeringFluid / EngineeringFluid.TryCreate.
//
// What changes against the Ammonia-only version:
// - the fluid is found by name through EngineeringFluid.TryCreate (CoolProp's names and aliases), so a new fluid in
//   EngineeringFluids needs no change here - only a package update;
// - the cached EngineeringFluids state is IEngineeringFluid and is re-created when the Media changes;
// - the switch is per fluid: UseEngineeringFluidsFor holds the CoolProp names to route (Ammonia on by default, others
//   opt-in until their parity tests have run in your application); UseEngineeringFluidsForAmmonia is kept as a shim.
using EngineeringFluids.Fluids;
using EngineeringUnits;
using EngineeringUnits.Units;
using Newtonsoft.Json;
using Serilog;
using System;
using System.Collections.Generic;

namespace SharpFluids
{
    public partial class Fluid
    {
        /// <summary>
        /// CoolProp names (InternalName of a HEOS MediaType, any case) of the fluids the Update overloads taking
        /// EngineeringUnits.Fast quantities send to EngineeringFluids instead of CoolProp. A fluid EngineeringFluids does not
        /// have is ignored. If EngineeringFluids fails on a state, the update falls back to CoolProp and logs a warning.
        /// </summary>
        public static ISet<string> UseEngineeringFluidsFor { get; } = new HashSet<string>(StringComparer.OrdinalIgnoreCase) { "AMMONIA" };

        /// <summary>Shim for the Ammonia-only switch: adds or removes "AMMONIA" in <see cref="UseEngineeringFluidsFor"/></summary>
        public static bool UseEngineeringFluidsForAmmonia
        {
            get => UseEngineeringFluidsFor.Contains("AMMONIA");
            set { if (value) UseEngineeringFluidsFor.Add("AMMONIA"); else UseEngineeringFluidsFor.Remove("AMMONIA"); }
        }

        [JsonIgnore]
        private IEngineeringFluid? engineeringFluid;

        // The Media the cached engineeringFluid was created for
        [JsonIgnore]
        private string? engineeringFluidName;

        /// <summary>How many updates of this <see cref="Fluid"/> EngineeringFluids has done - lets the tests see which engine ran</summary>
        [JsonIgnore]
        internal int EngineeringFluidsUpdateCount { get; private set; }

        // Only the HEOS backend of a pure fluid: a REFPROP (or other) backend, a mixture or a brine was chosen on purpose
        private string? EngineeringFluidsName =>
            Media is { BackendType: "HEOS", Mix: MixType.None } && Media.InternalName is { } name && UseEngineeringFluidsFor.Contains(name)
                ? name
                : null;

        /// <summary>
        /// Runs <paramref name="update"/> on EngineeringFluids and copies the state into this <see cref="Fluid"/>.
        /// Returns <see langword="false"/> when EngineeringFluids should not or could not be used - the caller then does the CoolProp update.
        /// </summary>
        private bool TryUpdateWithEngineeringFluids(Action<IEngineeringFluid> update, string methodName)
        {
            if (EngineeringFluidsName is not { } name)
                return false;

            try
            {
                if (engineeringFluid is null || !string.Equals(engineeringFluidName, name, StringComparison.OrdinalIgnoreCase))
                {
                    if (!EngineeringFluid.TryCreate(name, out engineeringFluid))
                        return false;
                    engineeringFluidName = name;
                }

                update(engineeringFluid);
                UpdateValuesFromEngineeringFluids(engineeringFluid);
                EngineeringFluidsUpdateCount++;
                return true;
            }
            catch (Exception e)
            {
                //A failed update can leave the state half way - start from a new one next time
                engineeringFluid = null;
                Log.Warning($"SharpFluid -> {methodName} -> EngineeringFluids could not return your request, falling back to CoolProp: {e}");
                return false;
            }
        }

        /// <summary>
        /// The EngineeringFluids version of <see cref="UpdateValues"/>: sets the same properties, from <paramref name="state"/>, and builds
        /// the values with the same factories as the CoolProp wrapper (AbstractState)
        /// </summary>
        private void UpdateValuesFromEngineeringFluids(IEngineeringFluid state)
        {
            if (!double.IsFinite(state.Temperature.SI) || !double.IsFinite(state.Density.SI) ||
                !double.IsFinite(state.Pressure.SI) || !double.IsFinite(state.Enthalpy.SI))
                throw new InvalidOperationException($"EngineeringFluids returned a state that is not finite: T={state.Temperature}, D={state.Density}, P={state.Pressure}, H={state.Enthalpy}");

            //Removed cache values
            tsat_Cache = null;
            CacheMode = false;

            Phase = (Phases)(int)state.Phase;

            //CoolProp reports 0 where EngineeringFluids says NaN (between the saturation lines)
            SoundSpeed = double.IsNaN(state.SoundSpeed.SI) ? Speed.Zero : Speed.FromMeterPerSecond(state.SoundSpeed.SI);
            MolarMass = MolarMass.FromKilogramPerMole(state.MolarMass.SI);
            Compressibility = state.Compressibility;

            Quality = state.Quality;

            if (Phase is Phases.Twophase)
            {
                SurfaceTension = ForcePerLength.FromNewtonPerMeter(state.SurfaceTension.SI);

                //In two-phase the saturation temperature is the temperature - no need to ask CoolProp later
                tsat_Cache = Temperature.FromKelvins(state.Temperature.SI);
            }

            Enthalpy = SpecificEnergy.FromJoulePerKilogram(state.Enthalpy.SI);
            Temperature = Temperature.FromKelvins(state.Temperature.SI);
            Pressure = Pressure.From(state.Pressure.SI, PressureUnit.Pascal);

            //Not set here (the CoolProp wrapper returns 0 for all of them anyway): Tau, Delta, fugacity_coefficient, fugacity, gibbsmolar,
            //gibbsmolar_excess, Alpha0, AlphaR, AlphaR_dDelta, AlphaR_dTau, Alpha0_dTau. Nor the cache_* fields, which nothing reads
            umolar = state.MolarInternalEnergy.SI;
            rhomolar = state.Rhomolar.SI;

            Entropy = SpecificEntropy.FromJoulePerKilogramKelvin(state.Entropy.SI);
            Density = Density.FromKilogramPerCubicMeter(state.Density.SI);
            Cp = SpecificEntropy.FromJoulePerKilogramKelvin(state.Cp.SI);
            Cv = SpecificEntropy.FromJoulePerKilogramKelvin(state.Cv.SI);
            DynamicViscosity = DynamicViscosity.FromPascalSecond(state.DynamicViscosity.SI);
            Prandtl = state.Prandtl;

            InternalEnergy = SpecificEnergy.FromJoulePerKilogram(state.InternalEnergy.SI);
            Conductivity = ThermalConductivity.FromWattPerMeterKelvin(state.Conductivity.SI);
            FailState = false;
        }
    }
}
#endif
