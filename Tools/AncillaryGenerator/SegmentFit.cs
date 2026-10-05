namespace AncillaryGenerator;

/// <summary>
/// One table row: a degree-6 polynomial y = c0 + c1 f + ... + c6 f^6 in f = x*a + b, stored as [a, b, c0..c6] - the
/// layout and the arithmetic of the runtime's AncillaryTable.Polynomial, so the generator evaluates exactly what the
/// library will.
/// </summary>
internal static class SegmentFit
{
    public const int Degree = 6;
    public const int Stride = Degree + 3;

    public static double Evaluate(ReadOnlySpan<double> row, double x)
    {
        double f = Math.FusedMultiplyAdd(x, row[0], row[1]);
        double y = Math.FusedMultiplyAdd(row[8], f, row[7]);
        y = Math.FusedMultiplyAdd(y, f, row[6]);
        y = Math.FusedMultiplyAdd(y, f, row[5]);
        y = Math.FusedMultiplyAdd(y, f, row[4]);
        y = Math.FusedMultiplyAdd(y, f, row[3]);
        return Math.FusedMultiplyAdd(y, f, row[2]);
    }

    /// <summary>
    /// Fits the row for the segment [xl, xh] of the variable x to the points <paramref name="members"/>: (near) minimax in
    /// |y_fit - y_i| / scale_i over the members with <paramref name="fit"/> set. Returns the row and, over all members
    /// (fitted or not), the max of |y_fit - y_i| / scale_i. A segment with few fit points gets a lower degree.
    /// With <paramref name="c0"/> the value at xl is pinned to it (segment 0: the curve ends exactly at the critical point).
    /// </summary>
    public static double[] Fit(List<int> members, double[] x, double[] y, double[] scale, bool[] fit, double xl, double xh, out double maxRatio, double? c0 = null)
    {
        double a = 1 / (xh - xl), b = -xl * a;
        var row = new double[Stride];
        row[0] = a; row[1] = b;

        int m = 0;
        foreach (int i in members)
            if (fit[i]) m++;
        int degree = Math.Min(Degree, (m - 1) / 2);
        if (degree < 1)
        {
            maxRatio = double.PositiveInfinity;
            return row;
        }

        int first = c0.HasValue ? 1 : 0;   // the pinned c0 leaves the columns f^1..f^degree
        var A = new double[m, degree + 1 - first];
        var rhs = new double[m];
        int r = 0;
        foreach (int i in members)
        {
            if (!fit[i]) continue;
            double f = Math.FusedMultiplyAdd(x[i], a, b), w = 1 / scale[i], pw = first == 1 ? w * f : w;
            rhs[r] = (y[i] - (c0 ?? 0)) * w;
            for (int j = first; j <= degree; j++) { A[r, j - first] = pw; pw *= f; }
            r++;
        }
        double[] c = LeastSquares.Minimax(A, rhs, 40);
        Array.Copy(c, 0, row, 2 + first, degree + 1 - first);
        if (c0.HasValue) row[2] = c0.Value;

        maxRatio = 0;
        foreach (int i in members)
            maxRatio = Math.Max(maxRatio, Math.Abs(Evaluate(row, x[i]) - y[i]) / scale[i]);
        return row;
    }
}

/// <summary>Linear least squares by Householder QR, and Lawson's iteratively reweighted variant toward minimax.</summary>
internal static class LeastSquares
{
    /// <summary>min sum w_i (A x - b)_i^2, with the columns equilibrated for conditioning</summary>
    public static double[] Solve(double[,] A0, double[] b0, double[] w)
    {
        int m = A0.GetLength(0), n = A0.GetLength(1);
        var A = new double[m, n];
        var b = new double[m];
        for (int i = 0; i < m; i++)
        {
            double wi = Math.Sqrt(w[i]);
            b[i] = b0[i] * wi;
            for (int j = 0; j < n; j++) A[i, j] = A0[i, j] * wi;
        }
        var cs = new double[n];
        for (int j = 0; j < n; j++)
        {
            double s = 0;
            for (int i = 0; i < m; i++) s += A[i, j] * A[i, j];
            cs[j] = s > 0 ? 1 / Math.Sqrt(s) : 1;
            for (int i = 0; i < m; i++) A[i, j] *= cs[j];
        }
        var v = new double[m];
        for (int k = 0; k < n; k++)
        {
            double norm = 0;
            for (int i = k; i < m; i++) norm += A[i, k] * A[i, k];
            norm = Math.Sqrt(norm);
            double alpha = A[k, k] > 0 ? -norm : norm;
            for (int i = k; i < m; i++) v[i] = A[i, k];
            v[k] -= alpha;
            double vv = 0;
            for (int i = k; i < m; i++) vv += v[i] * v[i];
            if (vv == 0) continue;
            for (int j = k; j < n; j++)
            {
                double d = 0;
                for (int i = k; i < m; i++) d += v[i] * A[i, j];
                d = 2 * d / vv;
                for (int i = k; i < m; i++) A[i, j] -= d * v[i];
            }
            {
                double d = 0;
                for (int i = k; i < m; i++) d += v[i] * b[i];
                d = 2 * d / vv;
                for (int i = k; i < m; i++) b[i] -= d * v[i];
            }
        }
        var x = new double[n];
        for (int k = n - 1; k >= 0; k--)
        {
            double s = b[k];
            for (int j = k + 1; j < n; j++) s -= A[k, j] * x[j];
            x[k] = A[k, k] != 0 ? s / A[k, k] : 0;
        }
        for (int j = 0; j < n; j++) x[j] *= cs[j];
        return x;
    }

    /// <summary>Lawson's algorithm: reweight by |residual| to push the L2 fit toward minimax; the best iterate wins</summary>
    public static double[] Minimax(double[,] A, double[] b, int iterations)
    {
        int m = b.Length, n = A.GetLength(1);
        var w = new double[m];
        Array.Fill(w, 1.0 / m);
        double[] x = Solve(A, b, w), best = x;
        double bestMax = double.MaxValue;
        var r = new double[m];
        for (int it = 0; it < iterations; it++)
        {
            double max = 0, sum = 0;
            for (int i = 0; i < m; i++)
            {
                double s = 0;
                for (int j = 0; j < n; j++) s += A[i, j] * x[j];
                r[i] = Math.Abs(s - b[i]);
                max = Math.Max(max, r[i]);
            }
            if (max < bestMax) { bestMax = max; best = x; }
            for (int i = 0; i < m; i++) { w[i] *= r[i] + 1e-300; sum += w[i]; }
            for (int i = 0; i < m; i++) w[i] /= sum;
            x = Solve(A, b, w);
        }
        return best;
    }
}
