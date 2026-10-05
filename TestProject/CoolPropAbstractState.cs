using System;
using System.Runtime.InteropServices;

namespace TestProject;

// CoolProp 6.4.2dev's PropsSI, straight into the CoolProp64 library of the SharpFluids package
internal static class CoolPropFunctions
{
    [DllImport("CoolProp64", EntryPoint = "CSharp_PropsSI")]
    public static extern double PropsSI(string output, string name1, double value1, string name2, double value2, string fluid);
}

// CoolProp 6.4.2dev's AbstractState, called straight into the CoolProp64 library of the SharpFluids package: SharpFluids'
// AbstractState wrapper creates and updates the state (it turns CoolProp errors into exceptions), and the values its
// wrapper does not expose - the Helmholtz energy and its derivatives, the melting line - are read through the library's
// own exports. Never update it at the critical point itself, and never ask a phase of a (D, H) or (D, S) state: both
// can crash the native library.
internal sealed class CoolPropAbstractState : IDisposable
{
    private const string Lib = "CoolProp64";

    private static class Native
    {
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_p")] public static extern double P(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_hmass")] public static extern double Hmass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_smass")] public static extern double Smass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_umass")] public static extern double Umass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cvmass")] public static extern double Cvmass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_cpmass")] public static extern double Cpmass(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_speed_sound")] public static extern double SpeedSound(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_viscosity")] public static extern double Viscosity(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_conductivity")] public static extern double Conductivity(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_alpha0")] public static extern double Alpha0(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_dalpha0_dTau")] public static extern double Dalpha0_dTau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alpha0_dTau2")] public static extern double D2alpha0_dTau2(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_alphar")] public static extern double Alphar(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_dalphar_dDelta")] public static extern double Dalphar_dDelta(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_dalphar_dTau")] public static extern double Dalphar_dTau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alphar_dDelta2")] public static extern double D2alphar_dDelta2(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alphar_dTau2")] public static extern double D2alphar_dTau2(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_d2alphar_dDelta_dTau")] public static extern double D2alphar_dDelta_dTau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_tau")] public static extern double Tau(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_delta")] public static extern double Delta(IntPtr s);
        [DllImport(Lib, EntryPoint = "CSharp_AbstractState_melting_line")] public static extern double MeltingLine(IntPtr s, int of, int given, double value);
        [DllImport(Lib, EntryPoint = "CSharp_get_parameter_index")] public static extern int ParameterIndex(string name);
        // A string result comes back through SWIG's string callback, which SharpFluids registers when it creates a state
        [DllImport(Lib, EntryPoint = "CSharp_get_fluid_param_string")] public static extern string FluidParam(string fluid, string param);
    }

    private static readonly int iT = Native.ParameterIndex("T"), iP = Native.ParameterIndex("P");

    private readonly AbstractState _state;
    private IntPtr Handle => _state.swigCPtr.Handle;

    public CoolPropAbstractState(string fluid)
        => _state = AbstractState.factory("HEOS", fluid) ?? throw new InvalidOperationException($"CoolProp has no fluid {fluid}");

    /// <summary>The fluid file CoolProp loaded (its "JSON" fluid parameter)</summary>
    public static string FluidJson(string fluid)
    {
        using var warmUp = new CoolPropAbstractState(fluid); // registers SharpFluids' string callback
        return Native.FluidParam(fluid, "JSON");
    }

    /// <summary>Sets the state from molar density [mol/m3] and temperature [K]</summary>
    public void UpdateDmolarT(double rhomolar, double t) => _state.update(input_pairs.DmolarT_INPUTS, rhomolar, t);

    public double P => Native.P(Handle);
    public double Hmass => Native.Hmass(Handle);
    public double Smass => Native.Smass(Handle);
    public double Umass => Native.Umass(Handle);
    public double Cvmass => Native.Cvmass(Handle);
    public double Cpmass => Native.Cpmass(Handle);
    public double SpeedSound => Native.SpeedSound(Handle);
    public double Viscosity => Native.Viscosity(Handle);
    public double Conductivity => Native.Conductivity(Handle);
    public double Tau => Native.Tau(Handle);
    public double Delta => Native.Delta(Handle);
    public double Alpha0 => Native.Alpha0(Handle);
    public double Alpha0_dTau => Native.Dalpha0_dTau(Handle);
    public double Alpha0_dTau2 => Native.D2alpha0_dTau2(Handle);
    public double AlphaR => Native.Alphar(Handle);
    public double AlphaR_dDelta => Native.Dalphar_dDelta(Handle);
    public double AlphaR_dTau => Native.Dalphar_dTau(Handle);
    public double AlphaR_dDelta2 => Native.D2alphar_dDelta2(Handle);
    public double AlphaR_dTau2 => Native.D2alphar_dTau2(Handle);
    public double AlphaR_dDeltadTau => Native.D2alphar_dDelta_dTau(Handle);

    /// <summary>CoolProp's melting_line(iT, iP, p): the melting temperature [K] at p [Pa]; 0 where CoolProp fails</summary>
    public double MeltingTemperature(double p) => Native.MeltingLine(Handle, iT, iP, p);

    /// <summary>CoolProp's melting_line(iP, iT, T): the melting pressure [Pa] at T [K]; 0 where CoolProp fails</summary>
    public double MeltingPressure(double t) => Native.MeltingLine(Handle, iP, iT, t);

    public void Dispose() => _state.Dispose();
}
