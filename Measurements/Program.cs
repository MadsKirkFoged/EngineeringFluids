using Benchmark;
using BenchmarkDotNet.Running;

// No arguments: the Ammonia suite, as before. With arguments (e.g. --filter *WaterBenchy*): BenchmarkDotNet's switcher.
if (args.Length == 0)
    BenchmarkRunner.Run<Benchy>();
else
    BenchmarkSwitcher.FromTypes([typeof(Benchy), typeof(WaterBenchy)]).Run(args);
