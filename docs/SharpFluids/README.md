# Routing SharpFluids to EngineeringFluids

`FluidUpdatesEngineeringFluids.cs` here is a proposed drop-in replacement for SharpFluids' Ammonia-only
`SharpFluids files/FluidUpdatesEngineeringFluids.cs`. It routes every pure (HEOS) fluid EngineeringFluids has, found
by CoolProp name through `EngineeringFluid.TryCreate`, so adding a fluid to EngineeringFluids needs only a package
update in SharpFluids. Fluids are opt-in per name (`Fluid.UseEngineeringFluidsFor`, Ammonia on by default);
`UseEngineeringFluidsForAmmonia` stays as a shim.

The SharpFluids `FluidList` entries this covers today (HEOS `InternalName` in brackets): Ammonia / R717 (AMMONIA),
Water (WATER), CO2 (CARBONDIOXIDE), R134a (R134A), nPropane (N-PROPANE), R600 / nButane (N-BUTANE), R600a / IsoButane
(ISOBUTANE). Each has a parity suite against SharpFluids 3.0.510 in `TestProject/<Fluid>ParityTests.cs`, with the
CoolProp/SharpFluids defects it found pinned in `Known*` tests - check those before switching a fluid on.

## Brines (INCOMP MPG / MEG) - not in the proposal file yet

EngineeringFluids has propylene glycol - water (`PropyleneGlycolAqueous`, CoolProp `INCOMP::MPG`) and ethylene
glycol - water (`EthyleneGlycolAqueous`, `INCOMP::MEG`), bit-identical to CoolProp 6.4.2dev for UpdatePT. Routing them
needs:

1. Recognise them: `Media.BackendType == "INCOMP"`, `InternalName` `"MPG"` or `"MEG"`, `Mix == MixType.Mass`. Create
   the state in `SetFraction` with `EngineeringFluid.CreateBrine(Media.InternalName, fraction / 100)` and re-create it
   when the fraction changes.
2. Route only the Fast-typed `UpdatePT` / `UpdatePH` (the brine side of PlantSolver uses nothing else), behind its own
   switch (e.g. `UseEngineeringFluidsForBrines`).
3. Copy values with a brine-specific copier: Phase, T, P, H, S, U, D, Cp, Cv, viscosity, conductivity, Prandtl,
   T_freeze. The pure-fluid copier reads SoundSpeed, MolarMass, Compressibility, Rhomolar and MolarInternalEnergy,
   which a brine does not have (they throw `NotSupportedException`).
4. Leave Quality as SharpFluids reports it for INCOMP today (0); EngineeringFluids says -1.
5. An `ArgumentOutOfRangeException` (temperature below the freezing point, fraction outside 0-60 %) should set
   `FailState` directly: CoolProp would only fail again, slowly.
6. `UpdateFluidConstants` / `CheckFractionLimits` can keep using CoolProp; the values are the same.
