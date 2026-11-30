namespace TeamPitagorasProyecto.Services
{
    public record GaussSeidelIteration(
        int Iteration,
        double[] Values,
        double MaxError
    );

    public record GaussSeidelResult(
        bool Success,
        bool Converged,
        bool IsDiagonallyDominant,
        string? ErrorMessage,
        double[] Solution,
        int TotalIterations,
        List<GaussSeidelIteration> Iterations,
        List<string> Steps
    );
    public class MetodoGaussSeidelServices
    {
        private const double Epsilon = 1e-12;

        public GaussSeidelResult Solve(
            double[,] matrixA,
            double[] vectorB,
            double[] initialValues,
            double tolerance,
            int maxIterations)
        {
            int n = vectorB.Length;

            if (matrixA.GetLength(0) != n || matrixA.GetLength(1) != n || initialValues.Length != n || n < 2)
            {
                return new GaussSeidelResult(
                    false, false, false,
                    "La matriz A debe ser cuadrada y coincidir con el tamaño del vector b y las condiciones iniciales.",
                    Array.Empty<double>(), 0, new List<GaussSeidelIteration>(), new List<string>()
                );
            }

            if (tolerance <= 0 || maxIterations <= 0)
            {
                return new GaussSeidelResult(
                    false, false, false,
                    "La tolerancia y las iteraciones máximas deben ser mayores que cero.",
                    Array.Empty<double>(), 0, new List<GaussSeidelIteration>(), new List<string>()
                );
            }

            for (int i = 0; i < n; i++)
            {
                if (Math.Abs(matrixA[i, i]) < Epsilon)
                {
                    return new GaussSeidelResult(
                        false, false, false,
                        $"Hay un cero en la diagonal principal (posición [{i + 1},{i + 1}]). Usa el botón 'Reordenar filas' o revisa el sistema.",
                        Array.Empty<double>(), 0, new List<GaussSeidelIteration>(), new List<string>()
                    );
                }
            }

            bool isDominant = IsDiagonallyDominant(matrixA, n);
            double[] x = (double[])initialValues.Clone();
            var iterations = new List<GaussSeidelIteration>();
            var steps = new List<string>();
            string[] varNames = ["X", "Y", "Z", "W", "V"];

           
            steps.Add("Despeje de ecuaciones:");
            for (int i = 0; i < n; i++)
            {
                var terms = new List<string>();
                for (int j = 0; j < n; j++)
                {
                    if (j != i)
                    {
                        string vName = j < varNames.Length ? varNames[j] : $"X{j + 1}";
                        terms.Add($"({matrixA[i, j]:G6})*{vName}");
                    }
                }
                string targetVar = i < varNames.Length ? varNames[i] : $"X{i + 1}";
                steps.Add($"{targetVar} = [ {vectorB[i]:G6} - ({string.Join(" + ", terms)}) ] / {matrixA[i, i]:G6}");
            }

            double maxError = double.MaxValue;
            int iter = 0;

            
            while (maxError >= tolerance && iter < maxIterations)
            {
                iter++;
                maxError = 0;
                steps.Add($"\n--- Iteración {iter} ---");

                for (int i = 0; i < n; i++)
                {
                    double oldVal = x[i];
                    double sum = 0;
                    var subTerms = new List<string>();

                    for (int j = 0; j < n; j++)
                    {
                        if (j != i)
                        {
                            sum += matrixA[i, j] * x[j];
                            subTerms.Add($"({matrixA[i, j]:G6})*({x[j]:F4})");
                        }
                    }

                    x[i] = (vectorB[i] - sum) / matrixA[i, i];
                    string targetVar = i < varNames.Length ? varNames[i] : $"X{i + 1}";
                    steps.Add($"{targetVar}({iter}) = [ {vectorB[i]:G6} - ({string.Join(" + ", subTerms)}) ] / {matrixA[i, i]:G6} = {x[i]:F4}");

                    if (double.IsNaN(x[i]) || double.IsInfinity(x[i]))
                    {
                        return new GaussSeidelResult(
                            false, false, isDominant,
                            "El método divergió (valores infinitos). Intenta reordenar las filas para lograr dominancia diagonal.",
                            Array.Empty<double>(), iter, iterations, steps
                        );
                    }

                    double currentError = Math.Abs(x[i] - oldVal);
                    if (currentError > maxError)
                    {
                        maxError = currentError;
                    }
                }

                steps.Add($"Error máximo en iteración {iter}: {maxError:G6}");

                iterations.Add(new GaussSeidelIteration(
                    iter,
                    (double[])x.Clone(),
                    maxError
                ));
            }

            bool converged = maxError < tolerance;
            string? msg = converged
                ? null
                : $"No se alcanzó la convergencia después de {maxIterations} iteraciones (error final: {maxError:G6}).";

            return new GaussSeidelResult(
                true,
                converged,
                isDominant,
                msg,
                x,
                iter,
                iterations,
                steps
            );
        }

        public bool IsDiagonallyDominant(double[,] a, int n)
        {
            bool atLeastOneStrict = false;

            for (int i = 0; i < n; i++)
            {
                double diag = Math.Abs(a[i, i]);
                double sumOthers = 0;

                for (int j = 0; j < n; j++)
                {
                    if (i != j)
                        sumOthers += Math.Abs(a[i, j]);
                }

                if (diag < sumOthers)
                    return false;

                if (diag > sumOthers)
                    atLeastOneStrict = true;
            }

            return atLeastOneStrict;
        }

        public bool ReorderRows(double[,] a, double[] b, int n)
        {
            bool changed = false;

            for (int i = 0; i < n; i++)
            {
                int pivotRow = i;
                double maxVal = Math.Abs(a[i, i]);

                for (int k = i + 1; k < n; k++)
                {
                    if (Math.Abs(a[k, i]) > maxVal)
                    {
                        maxVal = Math.Abs(a[k, i]);
                        pivotRow = k;
                    }
                }

                if (pivotRow != i)
                {
                    changed = true;
                    for (int j = 0; j < n; j++)
                    {
                        (a[i, j], a[pivotRow, j]) = (a[pivotRow, j], a[i, j]);
                    }
                    (b[i], b[pivotRow]) = (b[pivotRow], b[i]);
                }
            }

            return changed;
        }
    }

}

