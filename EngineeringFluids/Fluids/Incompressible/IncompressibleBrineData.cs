using System;

namespace EngineeringFluids.Fluids;

/// <summary>
/// One brine of CoolProp's incompressible backend (INCOMP): its fluid file (dev/incompressible_liquids/json/*.json of
/// CoolProp 6.4.2dev, the CoolProp SharpFluids 3.0.510 ships) and the arithmetic of CoolProp's IncompressibleFluid
/// and Polynomial2DFrac (src/Backends/Incompressible, src/PolyMath.cpp) that turns it into properties.
/// </summary>
/// <remarks>
/// Every property is a centred polynomial in temperature and mass fraction,
/// <c>f(T, x) = sum_i sum_j c[i, j] (T - Tbase)^i (x - xbase)^j</c> (rows are temperature, columns mass fraction).
/// CoolProp evaluates it as a Horner scheme in T whose coefficients are the rows evaluated at x by a Horner scheme
/// (Eigen's poly_eval). A brine state has a fixed x, so the rows are evaluated once, here, with the same operations:
/// the values are the same bits CoolProp computes on every call. Only the forms MPG, MEG and MPG2 use are ported
/// ("polynomial" and "exppolynomial"); CoolProp's "exponential", "logexponential" and "polyoffset" are 1-D forms of
/// other fluids.
/// </remarks>
internal sealed class IncompressibleBrineData
{
    public enum Form { Polynomial, ExpPolynomial }

    public required string Name { get; init; }
    public required string Description { get; init; }
    public required string Reference { get; init; }

    // The range CoolProp checks every state against (Tmin, Tmax in K; mass fractions in kg/kg)
    public required double Tmin { get; init; }
    public required double Tmax { get; init; }
    public required double MassFractionMin { get; init; }
    public required double MassFractionMax { get; init; }

    // The centres of the fits
    public required double Tbase { get; init; }
    public required double MassFractionBase { get; init; }

    /// <summary>kg/m3; polynomial (CoolProp has dρ/dT - used by h and s - only for this form)</summary>
    public required double[,] Density { get; init; }

    /// <summary>J/kg/K; polynomial (CoolProp integrates it for h and s)</summary>
    public required double[,] SpecificHeat { get; init; }

    /// <summary>W/m/K</summary>
    public required double[,] Conductivity { get; init; }
    public required Form ConductivityForm { get; init; }

    /// <summary>Pa s</summary>
    public required double[,] Viscosity { get; init; }
    public required Form ViscosityForm { get; init; }

    /// <summary>K; one row (CoolProp's rows are pressure here: one row means no pressure dependence), centred on 0 Pa</summary>
    public required double[,] FreezingTemperature { get; init; }
    public required Form FreezingTemperatureForm { get; init; }

    // ----------------------------------------------------------------------------------------
    // The temperature polynomials at a mass fraction - each the coefficients of a Horner scheme in (T - Tbase)
    // ----------------------------------------------------------------------------------------

    /// <summary>The rows of <paramref name="c"/> evaluated at the mass fraction: the temperature coefficients</summary>
    public double[] Rows(double[,] c, double massFraction)
    {
        int r = c.GetLength(0), n = c.GetLength(1);
        double[] rows = new double[r];
        double[] row = new double[n];
        for (int i = 0; i < r; i++)
        {
            for (int j = 0; j < n; j++)
                row[j] = c[i, j];
            rows[i] = PolyEval(row, massFraction - MassFractionBase);
        }
        return rows;
    }

    /// <summary>
    /// The temperature coefficients of ∂f/∂T: CoolProp's Polynomial2DFrac::deriveCoeffs (row i times i - the scaling
    /// done on the coefficients, before they are evaluated at x) followed by its evaluate with the lowest exponent -1,
    /// which drops row 0 (all zeros) and divides its zero by (T - Tbase).
    /// </summary>
    public double[] DerivativeRows(double[,] c, double massFraction)
    {
        int r = c.GetLength(0), n = c.GetLength(1);
        double[] rows = new double[r - 1];
        double[] row = new double[n];
        for (int i = 1; i < r; i++)
        {
            for (int j = 0; j < n; j++)
                row[j] = c[i, j] * ((double)i + 0.0);
            rows[i - 1] = PolyEval(row, massFraction - MassFractionBase);
        }
        return rows;
    }

    /// <summary>
    /// The temperature coefficients of ∫f dT: CoolProp's Polynomial2D::integrateCoeffs (a zero row 0, then row i
    /// divided by i + 1 - on the coefficients, before they are evaluated at x)
    /// </summary>
    public double[] IntegralRows(double[,] c, double massFraction)
    {
        int r = c.GetLength(0), n = c.GetLength(1);
        double[] rows = new double[r + 1];
        double[] row = new double[n];
        rows[0] = PolyEval(new double[n], massFraction - MassFractionBase);
        for (int i = 0; i < r; i++)
        {
            for (int j = 0; j < n; j++)
                row[j] = c[i, j] / (i + 1.0);
            rows[i + 1] = PolyEval(row, massFraction - MassFractionBase);
        }
        return rows;
    }

    /// <summary>The freezing temperature at the mass fraction (K)</summary>
    public double FreezingTemperatureAt(double massFraction)
    {
        if (FreezingTemperature.GetLength(0) != 1)
            throw new NotSupportedException($"{Name}: a pressure-dependent freezing temperature is not supported.");
        double value = Rows(FreezingTemperature, massFraction)[0];
        return FreezingTemperatureForm == Form.ExpPolynomial ? Math.Exp(value) : value;
    }

    /// <summary>Eigen's poly_eval (CoolProp's 1-D evaluate): Horner for |z| &lt;= 1, otherwise in 1/z, scaled back</summary>
    internal static double PolyEval(double[] c, double z)
    {
        int n = c.Length;
        if (z * z <= 1.0)
        {
            double v = c[n - 1];
            for (int i = n - 2; i >= 0; i--)
                v = v * z + c[i];
            return v;
        }
        else
        {
            double v = c[0];
            double invZ = 1.0 / z;
            for (int i = 1; i < n; i++)
                v = v * invZ + c[i];
            return Math.Pow(z, n - 1) * v;
        }
    }

    public void Validate()
    {
        if (Density.GetLength(0) < 2)
            throw new InvalidOperationException($"{Name}: the density needs a temperature dependence (dρ/dT enters h and s).");
        if (!(MassFractionMin >= 0 && MassFractionMax <= 1 && MassFractionMin <= MassFractionMax))
            throw new InvalidOperationException($"{Name}: invalid mass-fraction range [{MassFractionMin}, {MassFractionMax}].");
        if (!(Tmin > 0 && Tmax > Tmin))
            throw new InvalidOperationException($"{Name}: invalid temperature range [{Tmin}, {Tmax}] K.");
    }

    // ----------------------------------------------------------------------------------------
    // The data: CoolProp's MPG.json and MEG.json (Melinder 2010), identical in 6.4.2dev (c2bd2d99) and CoolProp 8.0.0, and
    // MPG2.json as CoolProp 8.0.0 has it.
    // The literals are the files' own, so they parse to the doubles CoolProp's JSON reader makes of them.
    // ----------------------------------------------------------------------------------------

    /// <summary>CoolProp's INCOMP::MPG: propylene glycol - water, by mass fraction (Melinder 2010)</summary>
    public static IncompressibleBrineData PropyleneGlycol { get; } = Validated(new IncompressibleBrineData
    {
        Name = "MPG",
        Description = "Propylene Glycol - aq",
        Reference = "Melinder2010",
        Tmin = 1.731500e+02,
        Tmax = 3.731500e+02,
        MassFractionMin = 0.000000e+00,
        MassFractionMax = 6.000000e-01,
        Tbase = 3.058583e+02,
        MassFractionBase = 3.070310e-01,
        Density = new double[,]
        {
            { 1.018000e+03, 7.604000e+01, -2.498000e+01, -1.550000e+02, -1.131000e+02, 2.342000e+02 },
            { -5.406000e-01, -9.450000e-01, 2.700000e-01, 2.829000e+00, -2.221000e+00, 0.000000e+00 },
            { -2.666000e-03, 5.541000e-03, -4.018000e-03, -7.175000e-03, 0.000000e+00, 0.000000e+00 },
            { 1.347000e-05, -1.343000e-05, 3.376000e-05, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        SpecificHeat = new double[,]
        {
            { 3.882000e+03, -1.304000e+03, -1.598000e+03, 3.539000e+02, 5.000000e+03, -4.959000e+03 },
            { 2.699000e+00, 5.070000e+00, 9.534000e-01, 3.102000e+01, -7.135000e+01, 0.000000e+00 },
            { -1.659000e-03, -4.752000e-03, 1.167000e-01, -2.950000e-01, 0.000000e+00, 0.000000e+00 },
            { -1.032000e-05, 1.522000e-04, -4.870000e-04, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        Conductivity = new double[,]
        {
            { 4.513000e-01, -4.795000e-01, 2.076000e-01, -9.083000e-02, -5.952000e-02, 2.104000e-01 },
            { 7.955000e-04, -1.678000e-03, 1.563000e-03, -2.518000e-03, -3.605000e-03, 0.000000e+00 },
            { 3.482000e-08, 8.941000e-06, -4.615000e-05, 6.543000e-05, 0.000000e+00, 0.000000e+00 },
            { -5.966000e-09, 1.493000e-08, 9.897000e-08, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ConductivityForm = Form.Polynomial,
        Viscosity = new double[,]
        {
            { -6.224055e+00, 3.328000e+00, 5.453000e-01, -3.900000e+00, -1.587000e+00, 3.564000e+01 },
            { -3.045000e-02, -3.984000e-02, -8.600000e-04, 1.054000e-01, 4.475000e-02, 0.000000e+00 },
            { 2.525000e-04, 4.332000e-04, -1.593000e-04, -1.589000e-03, 0.000000e+00, 0.000000e+00 },
            { -1.399000e-06, -1.860000e-06, -4.465000e-07, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ViscosityForm = Form.ExpPolynomial,
        FreezingTemperature = new double[,]
        {
            { 2.599000e+02, -6.631000e+01, -1.094000e+02, -2.283000e+02, -3.409000e+02, 1.465000e+02 },
        },
        FreezingTemperatureForm = Form.Polynomial,
    });

    /// <summary>CoolProp's INCOMP::MEG: ethylene glycol - water, by mass fraction (Melinder 2010)</summary>
    public static IncompressibleBrineData EthyleneGlycol { get; } = Validated(new IncompressibleBrineData
    {
        Name = "MEG",
        Description = "Ethylene Glycol - aq",
        Reference = "Melinder2010",
        Tmin = 1.731500e+02,
        Tmax = 3.731500e+02,
        MassFractionMin = 0.000000e+00,
        MassFractionMax = 6.000000e-01,
        Tbase = 3.048780e+02,
        MassFractionBase = 3.084620e-01,
        Density = new double[,]
        {
            { 1.034000e+03, 1.311000e+02, 7.490000e-01, -1.062000e+02, -9.623000e+01, 4.891000e+02 },
            { -4.781000e-01, -6.876000e-01, 7.855000e-01, 1.229000e+00, -7.211000e+00, 0.000000e+00 },
            { -2.692000e-03, 4.805000e-03, -3.995000e-03, -1.153000e-02, 0.000000e+00, 0.000000e+00 },
            { 4.725000e-06, 1.690000e-06, 4.982000e-05, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        SpecificHeat = new double[,]
        {
            { 3.737000e+03, -1.799000e+03, -9.933000e+02, 2.610000e+03, 1.537000e+03, -1.618000e+04 },
            { 2.930000e+00, 1.046000e+01, 3.516000e+00, -1.189000e+00, -4.272000e+01, 0.000000e+00 },
            { -4.675000e-03, -4.147000e-02, 5.109000e-02, -1.643000e-01, 0.000000e+00, 0.000000e+00 },
            { -1.389000e-05, 1.847000e-05, -7.138000e-04, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        Conductivity = new double[,]
        {
            { 4.720000e-01, -4.286000e-01, 1.747000e-01, 3.017000e-02, -1.322000e-01, 2.678000e-01 },
            { 8.903000e-04, -1.473000e-03, 6.814000e-04, -2.412000e-03, 2.555000e-03, 0.000000e+00 },
            { -1.058000e-06, 1.059000e-05, -3.612000e-05, 4.004000e-05, 0.000000e+00, 0.000000e+00 },
            { -2.789000e-09, -1.142000e-08, 2.365000e-08, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ConductivityForm = Form.Polynomial,
        Viscosity = new double[,]
        {
            { -6.437255e+00, 2.471000e+00, 3.328000e-02, 1.659000e+00, 3.089000e+00, -1.865000e+01 },
            { -2.550000e-02, -1.171000e-02, 1.086000e-02, 3.157000e-03, 1.831000e-02, 0.000000e+00 },
            { 1.782000e-04, 1.052000e-04, 1.051000e-04, 4.063000e-04, 0.000000e+00, 0.000000e+00 },
            { -7.669000e-07, -1.634000e-06, -6.475000e-06, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ViscosityForm = Form.ExpPolynomial,
        FreezingTemperature = new double[,]
        {
            { 2.579000e+02, -8.080000e+01, -1.334000e+02, -7.293000e+01, 1.006000e+02, 1.140000e+01 },
        },
        FreezingTemperatureForm = Form.Polynomial,
    });

    /// <summary>
    /// CoolProp's INCOMP::MPG2: propylene glycol - water, by mass fraction (Melinder 2010, fitted by Skovrup 2013) - another
    /// fit than MPG's, over 15 to 57 % and 228.15 to 313.15 K, with an exponential freezing-point fit. SharpFluids'
    /// MixMelinderPropyleneGlycol; COMP2.PlantSolver's "EOL Glycol (Internal)".
    /// </summary>
    /// <remarks>
    /// As CoolProp 8.0.0 (ae81610e) has it: its viscosity's constant term is -4.519263907, where CoolProp 6.4 had
    /// -6.821849, ln(10) less - CoolProp 6.4's MPG2 viscosity was a tenth of CoolProp 8's.
    /// </remarks>
    public static IncompressibleBrineData MelinderPropyleneGlycol { get; } = Validated(new IncompressibleBrineData
    {
        Name = "MPG2",
        Description = "Melinder, Propylene Glycol",
        Reference = "Melinder2010,Skovrup2013",
        Tmin = 2.281500e+02,
        Tmax = 3.131500e+02,
        MassFractionMin = 1.500000e-01,
        MassFractionMax = 5.700000e-01,
        Tbase = 2.706500e+02,
        MassFractionBase = 3.600000e-01,
        Density = new double[,]
        {
            { 1.039228e+03, 1.028391e+02, -1.235976e+02, 1.444155e+02, 1.100783e+03, -6.033000e+03 },
            { -3.643274e-01, -1.363253e+00, 2.190903e+00, 2.141699e+00, -2.915000e+01, 0.000000e+00 },
            { -3.519521e-03, 1.436973e-02, -5.431317e-02, -3.025999e-02, 0.000000e+00, 0.000000e+00 },
            { 3.065674e-06, -1.320439e-04, 1.153000e-03, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        SpecificHeat = new double[,]
        {
            { 3.800663e+03, -1.873360e+03, -1.929321e+03, 7.895204e+03, 7.505431e+03, -1.068000e+05 },
            { 4.621305e-01, 1.336663e+01, 1.929735e+00, -4.396823e+01, -9.049997e+00, 0.000000e+00 },
            { 2.279298e-02, -1.520443e-01, 8.836986e-02, 1.286000e+00, 0.000000e+00, 0.000000e+00 },
            { -4.755331e-05, 9.185510e-04, -3.148000e-03, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        Conductivity = new double[,]
        {
            { 4.017953e-01, -3.947097e-01, 2.673757e-01, -6.062051e-01, -3.928354e+00, 1.290000e+01 },
            { 6.835028e-04, -1.656349e-03, 2.689752e-03, -1.022471e-02, 1.437000e-02, 0.000000e+00 },
            { -3.579661e-07, 5.710679e-06, -7.138804e-05, 3.005000e-04, 0.000000e+00, 0.000000e+00 },
            { 3.744296e-09, -2.305978e-07, 1.271000e-06, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ConductivityForm = Form.Polynomial,
        Viscosity = new double[,]
        {
            { -4.519263907e+00, 5.137488e+00, -1.330753e+00, -5.819563e+00, 3.868910e+01, 1.092000e+02 },
            { -5.858686e-02, -6.918172e-02, 1.133354e-01, 3.009531e-03, -1.430000e+00, 0.000000e+00 },
            { 6.387540e-04, 5.412841e-04, -4.588068e-03, -1.212000e-03, 0.000000e+00, 0.000000e+00 },
            { -5.369558e-06, 3.294494e-07, 8.562000e-05, 0.000000e+00, 0.000000e+00, 0.000000e+00 },
        },
        ViscosityForm = Form.ExpPolynomial,
        FreezingTemperature = new double[,]
        {
            { 5.544413e+00, -3.076637e-01, -6.770462e-01, -2.554765e+00, -2.692079e+00, 1.483940e+01 },
        },
        FreezingTemperatureForm = Form.ExpPolynomial,
    });

    private static IncompressibleBrineData Validated(IncompressibleBrineData data)
    {
        data.Validate();
        return data;
    }
}
