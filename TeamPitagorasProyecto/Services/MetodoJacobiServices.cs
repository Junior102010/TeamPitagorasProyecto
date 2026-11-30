namespace TeamPitagorasProyecto.Services
{
    public record JacobiMethodResult(
        bool Success,
        string? ErrorMessage,
        string? Warning,
        double[] Solution,
        int Iterations,
        double Error,
        bool IsDiagonallyDominant,
        List<string> Steps
    );

    public class MetodoJacobiServices
    {
        private const double Epsilon = 1e-12;

        public JacobiMethodResult Solve(
            double[,] matrixA,
            double[] vectorB,
            double[] initialValues,
            double tolerance,
            int maxIterations)
        {
            int n = vectorB.Length;

            if (n < 2 || matrixA.GetLength(0) != n || matrixA.GetLength(1) != n || initialValues.Length != n)
            {
                return Fail("La matriz A debe ser cuadrada y coincidir con el tamano del vector b y de X0.");
            }

            if (!(tolerance > 0))
            {
                return Fail("La tolerancia debe ser mayor que 0.");
            }

            if (maxIterations < 1)
            {
                return Fail("Las iteraciones maximas deben ser al menos 1.");
            }

            var steps = new List<string>();
            string? warning = null;

            // Copias para no modificar lo que escribio el usuario
            var a = (double[,])matrixA.Clone();
            var b = (double[])vectorB.Clone();

            // 1. Evitar ceros en la diagonal (reordenando filas)
            bool hasZeroDiagonal = false;
            for (int i = 0; i < n; i++)
            {
                if (Math.Abs(a[i, i]) < Epsilon) hasZeroDiagonal = true;
            }

            if (hasZeroDiagonal)
            {
                int[]? perm = FindRowPermutation(a, n);

                if (perm is null)
                {
                    return Fail("No se puede aplicar Jacobi: hay ceros en la diagonal y ningun reordenamiento de filas los elimina (matriz posiblemente singular).");
                }

                var newA = new double[n, n];
                var newB = new double[n];
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < n; j++) newA[i, j] = a[perm[i], j];
                    newB[i] = b[perm[i]];
                }
                a = newA;
                b = newB;

                warning = "Se reordenaron las filas para evitar ceros en la diagonal principal.";
                steps.Add("Se reordenaron las filas de A y b para que la diagonal no tenga ceros.");
            }

            // 2. Dominancia diagonal
            bool dominant = IsDiagonallyDominant(a, n);
            steps.Add(dominant
                ? "La matriz es diagonalmente dominante: la convergencia esta garantizada."
                : "La matriz NO es diagonalmente dominante: la convergencia no esta garantizada.");

            if (!dominant)
            {
                warning = string.IsNullOrEmpty(warning)
                    ? "La matriz no es diagonalmente dominante: Jacobi podria no converger."
                    : warning + " Ademas, la matriz no es diagonalmente dominante: Jacobi podria no converger.";
            }

            // 3. Formulas despejadas
            steps.Add("Se despeja cada variable de su ecuacion:");
            for (int i = 0; i < n; i++)
            {
                var terms = new List<string>();
                for (int j = 0; j < n; j++)
                {
                    if (j != i) terms.Add($"({a[i, j]:G6})*x{j + 1}");
                }
                steps.Add($"x{i + 1} = ({b[i]:G6} - {string.Join(" - ", terms)}) / {a[i, i]:G6}");
            }

            // 4. Iteraciones
            var x = (double[])initialValues.Clone();
            steps.Add($"Tolerancia = {tolerance:G6} | Iteraciones maximas = {maxIterations}");
            steps.Add(FormatIteration(0, x, null));

            double error = double.PositiveInfinity;
            int k = 0;
            bool converged = false;

            while (k < maxIterations)
            {
                k++;
                var next = new double[n];

                for (int i = 0; i < n; i++)
                {
                    double sum = 0;
                    for (int j = 0; j < n; j++)
                    {
                        if (j != i) sum += a[i, j] * x[j];
                    }
                    next[i] = (b[i] - sum) / a[i, i];
                }

                error = 0;
                for (int i = 0; i < n; i++)
                {
                    error = Math.Max(error, Math.Abs(next[i] - x[i]));
                }

                x = next;

                if (x.Any(v => double.IsNaN(v) || double.IsInfinity(v)))
                {
                    steps.Add($"Iteracion {k}: los valores se salieron de rango.");
                    return new JacobiMethodResult(
                        false,
                        $"El metodo diverge (valores fuera de rango en la iteracion {k}).",
                        warning,
                        Array.Empty<double>(),
                        k,
                        double.PositiveInfinity,
                        dominant,
                        steps
                    );
                }

                steps.Add(FormatIteration(k, x, error));

                if (error < tolerance)
                {
                    converged = true;
                    break;
                }
            }

            if (!converged)
            {
                return new JacobiMethodResult(
                    false,
                    $"No se alcanzo la tolerancia en {maxIterations} iteraciones (error = {error:E3}). Aumenta las iteraciones o revisa que el sistema converja.",
                    warning,
                    Array.Empty<double>(),
                    k,
                    error,
                    dominant,
                    steps
                );
            }

            steps.Add($"Convergio en {k} iteraciones con error = {error:E3}.");

            return new JacobiMethodResult(
                true,
                null,
                warning,
                x,
                k,
                error,
                dominant,
                steps
            );
        }

        private static JacobiMethodResult Fail(string message)
        {
            return new JacobiMethodResult(
                false,
                message,
                null,
                Array.Empty<double>(),
                0,
                0,
                false,
                new List<string>()
            );
        }

        private static string FormatIteration(int k, double[] x, double? error)
        {
            var values = string.Join(" | ", x.Select((v, i) => $"x{i + 1} = {v:G6}"));
            string err = error is null ? "-" : error.Value.ToString("E3");
            return $"k = {k}  ->  {values}  |  Error = {err}";
        }

        private static bool IsDiagonallyDominant(double[,] a, int n)
        {
            for (int i = 0; i < n; i++)
            {
                double sum = 0;
                for (int j = 0; j < n; j++)
                {
                    if (j != i) sum += Math.Abs(a[i, j]);
                }
                if (Math.Abs(a[i, i]) <= sum) return false;
            }
            return true;
        }

        /// <summary>
        /// Busca un orden de filas sin ceros en la diagonal (prefiere pivotes grandes).
        /// Devuelve null si no existe.
        /// </summary>
        private static int[]? FindRowPermutation(double[,] a, int n)
        {
            var perm = new int[n];
            var used = new bool[n];

            bool Search(int col)
            {
                if (col == n) return true;

                var candidates = Enumerable.Range(0, n)
                    .Where(r => !used[r] && Math.Abs(a[r, col]) >= Epsilon)
                    .OrderByDescending(r => Math.Abs(a[r, col]));

                foreach (var r in candidates)
                {
                    used[r] = true;
                    perm[col] = r;
                    if (Search(col + 1)) return true;
                    used[r] = false;
                }
                return false;
            }

            return Search(0) ? perm : null;
        }
    }
}