# EngineeringFluids

Fast, unit-typed thermodynamic and transport properties for engineering fluids in .NET.

Built on [EngineeringUnits.Fast](https://github.com/MadsKirkFoged/EngineeringUnits): every input and output is a
typed quantity (`Pressure`, `Temperature`, `Enthalpy`, ...), so there are no unit mix-ups and no conversions by hand.

Results match [CoolProp](http://www.coolprop.org/) / [SharpFluids](https://github.com/MadsKirkFoged/SharpFluids).

| Fluid | Class | Equation of state | Transport |
|---|---|---|---|
| Ammonia (R717) | `Ammonia` | Gao et al. (2020) | Fenghour viscosity, Tufeu conductivity |
| Water (R718) | `Water` | IAPWS-95 (Wagner and Pruss 2002) | IAPWS 2008 viscosity, IAPWS 2011 conductivity |
| Carbon dioxide (R744) | `CarbonDioxide` | Span and Wagner (1996) | Fenghour viscosity, Scalabrin conductivity |

## Install

```
dotnet add package EngineeringFluids
```

## Quick start

```csharp
using EngineeringFluids.Fluids;
using EngineeringUnits.Fast;

var nh3 = new Ammonia();

// Single-phase state from pressure and temperature
nh3.UpdatePT(Pressure.FromBar(10), Temperature.FromDegreeCelsius(50));

Console.WriteLine(nh3.Density.KilogramPerCubicMeter);
Console.WriteLine(nh3.Enthalpy.JoulePerKilogram);
Console.WriteLine(nh3.Cp.JoulePerKilogramKelvin);
Console.WriteLine(nh3.DynamicViscosity.PascalSecond);
Console.WriteLine(nh3.Phase);

// Two-phase state from pressure and vapor quality (0 = saturated liquid, 1 = saturated vapor)
nh3.UpdatePX(Pressure.FromBar(5), 0.3);

Console.WriteLine(nh3.Temperature.DegreeCelsius);   // saturation temperature
Console.WriteLine(nh3.Quality);

// Every fluid has the same API
var water = new Water();
water.UpdatePT(Pressure.FromBar(3), Temperature.FromDegreeCelsius(15));
Console.WriteLine(water.Conductivity.WattPerMeterKelvin);
```

When the fluid is only known at runtime, create it by name (CoolProp's name or a common alias, any case):

```csharp
IEngineeringFluid fluid = EngineeringFluid.Create("R718");   // or "Water", "H2O", "Ammonia", "R717", "NH3", "CarbonDioxide", "CO2", "R744"
fluid.UpdatePH(Pressure.FromBar(3), Enthalpy.FromKilojoulePerKilogram(63));
```

Code that knows its fluid should use the concrete class: its calls are direct, `IEngineeringFluid`'s go through an
interface.

## State updates

| Method | Inputs |
|---|---|
| `UpdatePT` | pressure, temperature (optionally a phase hint) |
| `UpdatePH` / `UpdatePHExact` | pressure, enthalpy |
| `UpdatePS` / `UpdatePSExact` | pressure, entropy |
| `UpdatePX` / `UpdatePXExact` | pressure, vapor quality |
| `UpdateTX` / `UpdateTXExact` | temperature, vapor quality |
| `UpdateTS` | temperature, entropy |
| `UpdateHS` | enthalpy, entropy |
| `UpdateDT` | density, temperature |
| `UpdateDP` | density, pressure |
| `UpdateDH` / `UpdateDS` | density, enthalpy / entropy |

The plain methods read the saturation dome from fast ancillary fits. The `Exact` variants solve the phase
equilibrium against the equation of state instead: a bit slower, but they agree with CoolProp to about 1e-10 and
work all the way up to the critical point. Use `Exact` when you need CoolProp-identical results.

Like CoolProp, `UpdatePT` rejects liquid states below a fluid's melting line (water's ice, CO2's dry ice), and water's `UpdateDP` returns the state above
the density maximum (about 4 C) where a liquid density occurs at two temperatures.

## Properties

Pressure, temperature, density, enthalpy, entropy, internal energy, Cp, Cv, speed of sound, viscosity, thermal
conductivity, Prandtl number, surface tension, fugacity, compressibility, phase, quality, saturation
temperature/pressure, critical and triple-point data, and validity limits.

All properties of a state are computed from a single cached equation-of-state evaluation, so reading many
properties costs about the same as reading one. Once a state is set, it can be read from multiple threads at the same time.

## How a fluid is defined

Each fluid is a `readonly struct` implementing `IHelmholtzModel<TSelf>` - its constants, its Helmholtz equation of
state, its saturation ancillaries and its transport models - and the fluid class is `HelmholtzFluid<TModel>` for
that model (`Ammonia : HelmholtzFluid<AmmoniaModel>`). The model's members are static abstract and the model is a
struct, so .NET compiles the state class and every solver separately per fluid with the model inlined: adding fluids
costs no speed.

- The equation-of-state terms are generic, data-driven classes (`EngineeringFluids.Helmholtz.Terms`): CoolProp's
  power, Gaussian and non-analytic residual terms and its ideal-gas terms, declared with the fluid's coefficients.
- The saturation ancillaries are generated from the fluid's own equation of state by `Tools/AncillaryGenerator`.
- Transport uses CoolProp's data-driven correlations (`EngineeringFluids.Transport`), or a hand port where CoolProp
  hard-codes the model (water, and ammonia's critical enhancement).

## Adding a fluid

A fluid CoolProp describes with the generic terms (power, Gaussian and non-analytic residual terms; lead, log-tau,
power, Planck-Einstein and enthalpy/entropy-offset ideal-gas terms; Simon or polynomial melting lines) is added by
machine, from the fluid file of the CoolProp version EngineeringFluids matches (6.4.2dev, as SharpFluids 3.0.510 ships
it). For n-butane, with the fluid files in `<json dir>`:

```
dotnet run Tools/TransportCodegen.cs -- <json dir> EngineeringFluids/Transport n-Butane:NButaneTransport
dotnet run Tools/FluidCodegen.cs -- <json dir> . n-Butane:NButane
dotnet run -c Release --project Tools/AncillaryGenerator -- nbutane EngineeringFluids/Helmholtz/Ancillary
dotnet run Tools/FluidCodegen.cs -- <json dir> . n-Butane:NButane
```

`FluidCodegen` writes `Fluids/NButane.cs` (`NButane : HelmholtzFluid<NButaneModel>`), registers the fluid's names in
`EngineeringFluid` and adds it to the `AncillaryGenerator`; the generator then fits the saturation tables to the new
equation of state's own dome, and the second `FluidCodegen` run wires them in. The tests are a `FluidParityTests`
definition against SharpFluids (see `CarbonDioxideParityTests`) and the fluid's line in `GenericEosTests`, which checks
the generic terms against CoolProp before the fluid is even generated.

## License

MIT
