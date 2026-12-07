using AncillaryGenerator;
using EngineeringFluids.Fluids;
using System.Globalization;

// AncillaryGenerator <fluid> <outdir> [--target-p 1e-10] [--target-rho 1e-10] [--target-t 1e-8] [--verbose]
//
// Traces the saturation dome of the fluid's EOS from the triple point to the critical point, fits the four ancillary
// tables of EngineeringFluids/Helmholtz/Ancillary to it, checks them, and writes <Prefix>Ancillary.cs,
// <Prefix>SaturationPressure.cs, <Prefix>SaturationTemperature.cs, <Prefix>BubbleDensity.cs and <Prefix>DewDensity.cs
// to <outdir>, with an accuracy report on stdout. --verbose adds the fit error of every octave and layout.

// The fluids: one line each. The command-line name is the model's name without "Model", lower-cased.
IFluid[] fluids =
[
    new Fluid<AmmoniaModel>(),
    new Fluid<WaterModel>(),
    new Fluid<CarbonDioxideModel>(),
    new Fluid<NButaneModel>(),
    new Fluid<R134aModel>(),
    new Fluid<NPropaneModel>(),
    new Fluid<IsoButaneModel>(),
    new Fluid<EthaneModel>(),
    new Fluid<NPentaneModel>(),
    new Fluid<EthyleneModel>(),
];

const string Usage = "[--target-p 1e-10] [--target-rho 1e-10] [--target-t 1e-8] [--verbose]";
if (args.Length < 2 || fluids.FirstOrDefault(x => x.Name == args[0].ToLowerInvariant()) is not { } fluid)
{
    Console.Error.WriteLine($"usage: AncillaryGenerator <{string.Join(" | ", fluids.Select(x => x.Name))}> <outdir> {Usage}");
    return 1;
}

var targets = Targets.Default;
bool verbose = false;
for (int i = 2; i < args.Length; i++)
{
    if (args[i] == "--verbose")
    {
        verbose = true;
        continue;
    }
    if (i + 1 == args.Length)
        throw new ArgumentException($"{args[i]} needs a value");
    double value = double.Parse(args[++i], CultureInfo.InvariantCulture);
    targets = args[i - 1] switch
    {
        "--target-p" => targets with { P = value },
        "--target-rho" => targets with { Rho = value },
        "--target-t" => targets with { T = value },
        _ => throw new ArgumentException($"unknown option {args[i - 1]}; options: {Usage}"),
    };
}

try
{
    fluid.Run(args[1], targets, Console.Out, verbose);
    return 0;
}
catch (NotImplementedException e)
{
    // A model whose EOS is still a stub
    Console.Error.WriteLine($"{fluid.Name}: the model is not implemented yet ({e.Message})");
    return 2;
}

namespace AncillaryGenerator
{
    internal interface IFluid
    {
        string Name { get; }
        void Run(string outDir, Targets targets, TextWriter log, bool verbose);
    }

    internal sealed class Fluid<TModel> : IFluid where TModel : struct, IHelmholtzModel<TModel>
    {
        public string Name => FluidInfo.Of<TModel>().Name;
        public void Run(string outDir, Targets targets, TextWriter log, bool verbose) => Generator<TModel>.Run(outDir, targets, log, verbose);
    }
}
