/*
 * Software: genestrip, module gdist
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.gdist.fit;


/**
 * Solves the non-negative least-squares problem {@code min ||A b - d||^2_W} subject to {@code b >= 0} by
 * the active-set algorithm of Lawson and Hanson (1974), which terminates finitely. The problem is given
 * by its normal equations rather than by {@code A} itself, since
 * {@code ||A b - d||^2_W = b^T G b - 2 c^T b + const} with {@code G = A^T W A} and {@code c = A^T W d}:
 * the caller forms those once, and the solver needs nothing else. For a system of many more equations
 * than unknowns, which a tree of genomes gives, that is also much the smaller object.
 * <p>
 * The algorithm keeps a set of unknowns held at zero and a set free to move. It frees, in turn, the
 * unknown whose gradient says it would most reduce the error, solves the unconstrained problem over the
 * free ones, and where that solution has a negative component moves back towards the feasible region
 * until one of them reaches zero, which is then held again. It stops when no held unknown would reduce
 * the error by moving.
 */
public class NonNegativeLeastSquares {
    private final double tolerance;
    private final int maxIterations;

    /**
     * Creates a solver with a tolerance of {@code 1e-10} and a generous bound on the iterations.
     */
    public NonNegativeLeastSquares() {
        this(1e-10, 0);
    }

    /**
     * Creates a solver.
     *
     * @param tolerance     the gradient below which a held unknown is left alone
     * @param maxIterations the most iterations of the outer loop, or nought for three times the number
     *                      of unknowns, which the algorithm cannot exceed by itself
     */
    public NonNegativeLeastSquares(double tolerance, int maxIterations) {
        this.tolerance = tolerance;
        this.maxIterations = maxIterations;
    }

    /**
     * Solves the problem.
     *
     * @param g the normal matrix {@code A^T W A}, symmetric and positive semi-definite; not changed
     * @param c the right-hand side {@code A^T W d}; not changed
     * @return the solution, every component at least nought
     */
    public double[] solve(double[][] g, double[] c) {
        int n = c.length;
        double[] x = new double[n];
        boolean[] free = new boolean[n];
        double[] w = c.clone();
        int limit = maxIterations > 0 ? maxIterations : 3 * n + 10;
        for (int iteration = 0; iteration < limit; iteration++) {
            int best = -1;
            double bestW = tolerance;
            for (int i = 0; i < n; i++) {
                if (!free[i] && w[i] > bestW) {
                    bestW = w[i];
                    best = i;
                }
            }
            if (best < 0) {
                break;
            }
            free[best] = true;
            // Towards the unconstrained solution over the free unknowns, holding the rest at nought, and
            // no further than the feasible region reaches.
            for (int inner = 0; inner <= n; inner++) {
                double[] s = solveFree(g, c, free);
                double least = Double.POSITIVE_INFINITY;
                for (int i = 0; i < n; i++) {
                    if (free[i]) {
                        least = Math.min(least, s[i]);
                    }
                }
                if (least > 0) {
                    x = s;
                    break;
                }
                double alpha = 1;
                for (int i = 0; i < n; i++) {
                    if (free[i] && s[i] <= 0) {
                        alpha = Math.min(alpha, x[i] / (x[i] - s[i]));
                    }
                }
                for (int i = 0; i < n; i++) {
                    if (free[i]) {
                        x[i] += alpha * (s[i] - x[i]);
                        if (x[i] <= 0) {
                            x[i] = 0;
                            free[i] = false;
                        }
                    }
                }
            }
            for (int i = 0; i < n; i++) {
                double sum = 0;
                for (int j = 0; j < n; j++) {
                    sum += g[i][j] * x[j];
                }
                w[i] = c[i] - sum;
            }
        }
        return x;
    }

    /**
     * Returns the unconstrained least-squares solution over the free unknowns, the rest held at nought:
     * the solution of {@code G_PP s_P = c_P} by Cholesky decomposition. A tree with unidentifiable edges
     * makes {@code G_PP} singular --- a chain of nodes of degree two, whose lengths only sum --- so the
     * diagonal carries a small ridge, which picks the least solution of the many there are rather than
     * failing.
     *
     * @param g    the normal matrix
     * @param c    the right-hand side
     * @param free which unknowns are free to move
     * @return the solution, nought for every unknown held
     */
    protected double[] solveFree(double[][] g, double[] c, boolean[] free) {
        int n = c.length;
        int[] index = new int[n];
        int m = 0;
        for (int i = 0; i < n; i++) {
            if (free[i]) {
                index[m++] = i;
            }
        }
        double[][] a = new double[m][m];
        double[] b = new double[m];
        double scale = 0;
        for (int i = 0; i < m; i++) {
            b[i] = c[index[i]];
            for (int j = 0; j < m; j++) {
                a[i][j] = g[index[i]][index[j]];
            }
            scale = Math.max(scale, Math.abs(a[i][i]));
        }
        double ridge = scale * 1e-9;
        for (int i = 0; i < m; i++) {
            a[i][i] += ridge;
        }
        double[] solution = cholesky(a, b);
        double[] res = new double[n];
        for (int i = 0; i < m; i++) {
            res[index[i]] = solution[i];
        }
        return res;
    }

    // Solves a x = b for a symmetric positive definite a, by Cholesky decomposition in place.
    private double[] cholesky(double[][] a, double[] b) {
        int m = b.length;
        for (int i = 0; i < m; i++) {
            for (int j = 0; j <= i; j++) {
                double sum = a[i][j];
                for (int k = 0; k < j; k++) {
                    sum -= a[i][k] * a[j][k];
                }
                if (i == j) {
                    a[i][i] = Math.sqrt(Math.max(sum, Double.MIN_NORMAL));
                } else {
                    a[i][j] = sum / a[j][j];
                }
            }
        }
        double[] y = new double[m];
        for (int i = 0; i < m; i++) {
            double sum = b[i];
            for (int k = 0; k < i; k++) {
                sum -= a[i][k] * y[k];
            }
            y[i] = sum / a[i][i];
        }
        double[] x = new double[m];
        for (int i = m - 1; i >= 0; i--) {
            double sum = y[i];
            for (int k = i + 1; k < m; k++) {
                sum -= a[k][i] * x[k];
            }
            x[i] = sum / a[i][i];
        }
        return x;
    }

    @Override
    public String toString() {
        return "NNLS at a tolerance of " + tolerance;
    }
}
