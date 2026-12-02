namespace TeamPitagorasProyecto.Services
{

    public record ResultadoMetodoGauss(
        bool Success,
        string? ErrorMessage,
        double[] Solution,
        double Determinant,
        double[,] TriangularMatrix,
        List<string> Steps
    );

    public class ServicioEliminacionGauss
    {
        private const double Epsilon = 1e-12;

        private string DescribirSingular(double[,] a, double[] b)
        {
            int n = b.Length;

            // Caso especial: todos los coeficientes y terminos independientes son 0
            bool todoCero = true;
            for (int i = 0; i < n && todoCero; i++)
            {
                if (Math.Abs(b[i]) > Epsilon) todoCero = false;
                for (int j = 0; j < n && todoCero; j++)
                    if (Math.Abs(a[i, j]) > Epsilon) todoCero = false;
            }

            if (todoCero)
                return "No se ingresaron valores: todos los coeficientes y terminos independientes son 0. " +
                       "Ingresa las ecuaciones del sistema para poder resolverlo.";

            var aug = new double[n, n + 1];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++) aug[i, j] = a[i, j];
                aug[i, n] = b[i];
            }

            int rangoA = Rango(aug, n, n);        // solo coeficientes
            int rangoAumentada = Rango(aug, n, n + 1);  // coeficientes + terminos independientes

            if (rangoAumentada > rangoA)
                return "El sistema no tiene solucion: las ecuaciones se contradicen entre si.";

            return "El sistema tiene infinitas soluciones: hay ecuaciones repetidas o que dependen de otras.";
        }

        private int Rango(double[,] source, int rows, int cols)
        {
            var m = (double[,])source.Clone();
            int rank = 0;

            for (int col = 0; col < cols && rank < rows; col++)
            {
                int pivotRow = rank;
                for (int r = rank + 1; r < rows; r++)
                    if (Math.Abs(m[r, col]) > Math.Abs(m[pivotRow, col])) pivotRow = r;

                if (Math.Abs(m[pivotRow, col]) < Epsilon) continue;

                for (int k = 0; k < m.GetLength(1); k++)
                    (m[rank, k], m[pivotRow, k]) = (m[pivotRow, k], m[rank, k]);

                for (int r = rank + 1; r < rows; r++)
                {
                    double f = m[r, col] / m[rank, col];
                    for (int k = col; k < m.GetLength(1); k++)
                        m[r, k] -= f * m[rank, k];
                }
                rank++;
            }
            return rank;
        }

        public ResultadoMetodoGauss Resolver(double[,] matrixA, double[] vectorB)
        {
            int n = vectorB.Length;

            if (matrixA.GetLength(0) != n || matrixA.GetLength(1) != n || n < 2)
            {
                return new ResultadoMetodoGauss(
                    false,
                    "La matriz A debe ser cuadrada y coincidir con el tamano del vector b.",
                    Array.Empty<double>(),
                    0,
                    new double[0, 0],
                    new List<string>()
                );
            }

            var steps = new List<string>();

            // Matriz aumentada [A | b]
            var aug = new double[n, n + 1];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    aug[i, j] = matrixA[i, j];
                }
                aug[i, n] = vectorB[i];
            }

            steps.Add("Se construye la matriz aumentada [A | b].");
            steps.Add($"Matriz inicial:\n{FormatearMatriz(aug, n)}");

            // Fase 1: Eliminacion hacia adelante (con pivoteo parcial)
            double det = 1;
            int sign = 1;

            for (int col = 0; col < n; col++)
            {
                int pivotRow = col;
                double maxVal = Math.Abs(aug[col, col]);

                for (int row = col + 1; row < n; row++)
                {
                    double val = Math.Abs(aug[row, col]);
                    if (val > maxVal)
                    {
                        maxVal = val;
                        pivotRow = row;
                    }
                }

                if (maxVal < Epsilon)
                {
                    steps.Add($"No se encontro pivote valido en la columna {col + 1}.");
                    return new ResultadoMetodoGauss(
                        false,
                        DescribirSingular(matrixA, vectorB),
                        Array.Empty<double>(),
                        0,
                        aug,
                        steps
                    );
                }

                if (pivotRow != col)
                {
                    for (int k = 0; k <= n; k++)
                    {
                        (aug[col, k], aug[pivotRow, k]) = (aug[pivotRow, k], aug[col, k]);
                    }
                    sign = -sign;
                    steps.Add($"Intercambio de fila {col + 1} con fila {pivotRow + 1}.");
                }

                double pivot = aug[col, col];
                det *= pivot;

                for (int row = col + 1; row < n; row++)
                {
                    double factor = aug[row, col] / pivot;
                    if (Math.Abs(factor) < Epsilon) continue;

                    for (int k = col; k <= n; k++)
                    {
                        aug[row, k] -= factor * aug[col, k];
                    }

                    // Se fuerza a cero el elemento eliminado para evitar ruido numerico
                    aug[row, col] = 0;

                    steps.Add($"F{row + 1} = F{row + 1} - ({factor:G6}) * F{col + 1}");
                }

                steps.Add($"Matriz despues de eliminar la columna {col + 1}:\n{FormatearMatriz(aug, n)}");
            }

            det *= sign;
            steps.Add($"Determinante de A: det(A) = {det:G6}");

            // Fase 2: Sustitucion hacia atras
            double[] solution = SustitucionHaciaAtras(aug, n, steps);

            return new ResultadoMetodoGauss(
                true,
                null,
                solution,
                det,
                aug,
                steps
            );
        }

        private double[] SustitucionHaciaAtras(double[,] aug, int n, List<string> steps)
        {
            var x = new double[n];
            steps.Add("Sustitucion hacia atras:");

            for (int i = n - 1; i >= 0; i--)
            {
                double sum = aug[i, n];
                var terms = new List<string>();

                for (int j = i + 1; j < n; j++)
                {
                    sum -= aug[i, j] * x[j];
                    terms.Add($"({aug[i, j]:G6})*({x[j]:G6})");
                }

                x[i] = sum / aug[i, i];
                if (Math.Abs(x[i]) < Epsilon) x[i] = 0;

                string numerator = terms.Count == 0
                    ? $"{aug[i, n]:G6}"
                    : $"{aug[i, n]:G6} - {string.Join(" - ", terms)}";

                steps.Add($"x{i + 1} = ({numerator}) / ({aug[i, i]:G6}) = {x[i]:G6}");
            }

            return x;
        }

        private string FormatearMatriz(double[,] m, int n)
        {
            var rows = new List<string>();
            for (int i = 0; i < n; i++)
            {
                var cols = new List<string>();
                for (int j = 0; j < n; j++)
                {
                    double val = Math.Abs(m[i, j]) < Epsilon ? 0 : m[i, j];
                    cols.Add($"{val,10:G6}");
                }

                double b = Math.Abs(m[i, n]) < Epsilon ? 0 : m[i, n];
                rows.Add($"[ {string.Join("  ", cols)} | {b,10:G6} ]");
            }
            return string.Join("\n", rows);
        }


    }

}
