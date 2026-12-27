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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

public class NonNegativeLeastSquaresTest {
    // The normal equations of the system A b = d, i.e. G = A^T A and c = A^T d.
    private static double[][] normalMatrix(double[][] a) {
        int n = a[0].length;
        double[][] res = new double[n][n];
        for (double[] row : a) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    res[i][j] += row[i] * row[j];
                }
            }
        }
        return res;
    }

    private static double[] rightHandSide(double[][] a, double[] d) {
        double[] res = new double[a[0].length];
        for (int row = 0; row < a.length; row++) {
            for (int i = 0; i < res.length; i++) {
                res[i] += a[row][i] * d[row];
            }
        }
        return res;
    }

    /**
     * Where the unconstrained solution is already non-negative the constraint does nothing, so a system
     * whose right-hand side was made from a non-negative solution must return that solution.
     */
    @Test
    public void testAnAttainableSolutionIsFoundExactly() {
        double[][] a = { { 1, 0, 1 }, { 0, 1, 1 }, { 1, 1, 0 }, { 1, 1, 1 } };
        double[] b = { 0.25, 0.50, 0.75 };
        double[] d = new double[a.length];
        for (int row = 0; row < a.length; row++) {
            for (int i = 0; i < b.length; i++) {
                d[row] += a[row][i] * b[i];
            }
        }
        double[] fitted = new NonNegativeLeastSquares().solve(normalMatrix(a), rightHandSide(a, d));
        for (int i = 0; i < b.length; i++) {
            assertEquals(b[i], fitted[i], 1e-7);
        }
    }

    /**
     * The unconstrained solution of this system is {@code (1, -1)}, so the constraint bites: the second
     * unknown is held at nought and the first becomes the best value it can take alone, which is
     * {@code 0.5}.
     */
    @Test
    public void testANegativeUnknownIsHeldAtNought() {
        double[][] a = { { 1, 0 }, { 0, 1 }, { 1, 1 } };
        double[] d = { 1, -1, 0 };
        double[] fitted = new NonNegativeLeastSquares().solve(normalMatrix(a), rightHandSide(a, d));
        assertEquals(0.5, fitted[0], 1e-7);
        assertEquals(0.0, fitted[1], 1e-7);
    }

    /**
     * No component of the solution may be negative, whatever the data, and the error at the solution may
     * not exceed the error at nought, which is always feasible.
     */
    @Test
    public void testTheSolutionIsFeasibleAndNoWorseThanNought() {
        double[][] a = { { 1, 0, 1 }, { 0, 1, 1 }, { 1, 1, 0 }, { 2, 0, 1 }, { 0, 2, 1 } };
        double[] d = { -3, 2, 1, -2, 4 };
        double[][] g = normalMatrix(a);
        double[] c = rightHandSide(a, d);
        double[] fitted = new NonNegativeLeastSquares().solve(g, c);
        for (double value : fitted) {
            assertTrue("no length may be negative, but one is " + value, value >= 0);
        }
        assertTrue("the fit must not be worse than holding everything at nought",
                error(g, c, fitted) <= error(g, c, new double[c.length]) + 1e-9);
    }

    // b^T G b - 2 c^T b, the error up to the constant the data contributes.
    private double error(double[][] g, double[] c, double[] b) {
        double res = 0;
        for (int i = 0; i < b.length; i++) {
            res -= 2 * c[i] * b[i];
            for (int j = 0; j < b.length; j++) {
                res += b[i] * g[i][j] * b[j];
            }
        }
        return res;
    }
}
