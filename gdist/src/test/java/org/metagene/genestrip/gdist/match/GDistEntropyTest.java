/*
 * 
 * “Commons Clause” License Condition v1.0
 * 
 * The Software is provided to you by the Licensor under the License, 
 * as defined below, subject to the following condition.
 * 
 * Without limiting other conditions in the License, the grant of rights under the License 
 * will not include, and the License does not grant to you, the right to Sell the Software.
 * 
 * For purposes of the foregoing, “Sell” means practicing any or all of the rights granted 
 * to you under the License to provide to third parties, for a fee or other consideration 
 * (including without limitation fees for hosting or consulting/ support services related to 
 * the Software), a product or service whose value derives, entirely or substantially, from the 
 * functionality of the Software. Any license notice or attribution required by the License 
 * must also include this Commons Clause License Condition notice.
 * 
 * Software: genestrip
 * 
 * License: Apache 2.0
 * 
 * Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de)
 * 
 */
package org.metagene.genestrip.gdist.match;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Random;

import org.junit.Test;

public class GDistEntropyTest {
    @Test
    public void testExpectedEntropyExactCases() {
        long[] uniform = new long[240];
        Arrays.fill(uniform, 7);
        assertEquals(0, expectedEntropy(1, uniform), 1e-12);
        // Two reads: entropy ln 2 unless both hit the same part.
        assertEquals(239d / 240 * Math.log(2), expectedEntropy(2, uniform), 1e-9);
        // Many reads: close to ln 240 less the Miller-Madow bias (B - 1) / (2n).
        assertEquals(Math.log(240) - 239d / (2 * 1_000_000), expectedEntropy(1_000_000, uniform), 1e-6);
    }

    @Test
    public void testExpectedEntropyBySimulation() {
        Random rnd = new Random(1);
        long[] expected = new long[240];
        for (int i = 0; i < expected.length; i++) {
            expected[i] = i % 3 == 0 ? 0 : 1 + rnd.nextInt(50);
        }
        long total = Arrays.stream(expected).sum();
        for (int n : new int[] { 5, 50, 500 }) {
            double sum = 0;
            int reps = 20000;
            for (int r = 0; r < reps; r++) {
                sum += entropy(draw(rnd, expected, total, n));
            }
            assertEquals("n = " + n, sum / reps, expectedEntropy(n, expected), 0.01);
        }
    }

    @Test
    public void testEvenAndClustered() {
        Random rnd = new Random(2);
        long[] expected = new long[240];
        Arrays.fill(expected, 100);
        long[] even = draw(rnd, expected, 24000, 3000);
        assertEquals(1, of(even, expected).getEntropyRatio(), 0.02);
        assertTrue(of(even, expected).getGTestPValue() > 0.001);

        long[] clustered = new long[240];
        clustered[10] = 1500;
        clustered[11] = 1500;
        assertTrue(of(clustered, expected).getEntropyRatio() < 0.02);
        assertEquals(0, of(clustered, expected).getGTestPValue(), 1e-12);
    }

    @Test
    public void testUndefined() {
        long[] expected = new long[4];
        expected[0] = 1;
        assertTrue(Double.isNaN(of(new long[4], expected).getEntropyRatio()));
        // A single part holding k-mers leaves no degree of freedom.
        assertTrue(Double.isNaN(of(new long[] { 3, 0, 0, 0 }, expected).getGTestPValue()));
        // A read in a part without k-mers contradicts the k-mers per part.
        assertTrue(Double.isNaN(of(new long[] { 3, 1, 0, 0 }, new long[] { 1, 0, 1, 0 }).getGTestPValue()));
    }

    @Test
    public void testCoarsen() {
        long[] counts = new long[240];
        for (int i = 0; i < counts.length; i++) {
            counts[i] = i;
        }
        long[] coarse = GDistEntropy.coarsen(counts, 24);
        assertEquals(24, coarse.length);
        // Part j holds the parts 10 j .. 10 j + 9.
        assertEquals(45, coarse[0]);
        assertEquals(10 * 230 + 45, coarse[23]);
        assertEquals(Arrays.stream(counts).sum(), Arrays.stream(coarse).sum());
        // Parts that do not divide: every part still lands in one coarse part.
        assertEquals(Arrays.stream(counts).sum(), Arrays.stream(GDistEntropy.coarsen(counts, 7)).sum());
    }

    @Test
    public void testRho() {
        Random rnd = new Random(3);
        long[] expected = new long[240];
        Arrays.fill(expected, 100);
        // Many reads spread as the k-mers are: rho close to one.
        assertEquals(1, of(draw(rnd, expected, 24000, 5000), expected).getRho(24), 0.01);
        // A few reads cannot cover more than their number of parts: rho at most 3 / 24.
        long[] few = draw(rnd, expected, 24000, 3);
        assertTrue(of(few, expected).getRho(24) <= 3d / 24 + 1e-9);
        // Many reads in one region: small, however many.
        long[] local = new long[240];
        local[100] = 2500;
        local[101] = 2500;
        assertEquals(1d / 24, of(local, expected).getRho(24), 1e-9);
        // Measured against the node's own k-mers: a node whose k-mers sit in half of its genome.
        long[] half = new long[240];
        for (int i = 0; i < 120; i++) {
            half[i] = 100;
        }
        assertEquals(1, of(draw(rnd, half, 12000, 5000), half).getRho(24), 0.01);
        assertTrue(Double.isNaN(of(new long[240], expected).getRho(24)));
    }

    // The measures of a histogram against the given k-mers per part.
    private static GDistEntropy of(long[] histogram, long[] expected) {
        return new GDistEntropy(histogram, expected);
    }

    // The expected entropy for n reads drawn from the given k-mers per part.
    private static double expectedEntropy(long n, long[] expected) {
        long[] h = new long[expected.length];
        h[0] = n;
        return of(h, expected).getExpectedEntropy();
    }

    private static double entropy(long[] histogram) {
        return of(histogram, histogram).getEntropy();
    }

    private static long[] draw(Random rnd, long[] expected, long total, int n) {
        long[] h = new long[expected.length];
        for (int i = 0; i < n; i++) {
            long u = (long) (rnd.nextDouble() * total);
            int b = 0;
            while (u >= expected[b]) {
                u -= expected[b];
                b++;
            }
            h[b]++;
        }
        return h;
    }
}
