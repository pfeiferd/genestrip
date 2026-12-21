/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu.sim;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.util.CGAT;

public class ReadSimulatorTest {
    private static final int K = 31;

    @Test
    public void testErrorKMers() {
        SimulatedRead read = new SimulatedRead(8);
        // 100 bases, a substitution at index 50: the 31 k-mers that hold it.
        fill(read, 100, 50, -1, -1);
        assertEquals(70, read.getKMers(K));
        assertEquals(31, read.getErrorKMers(K));
        // A substitution at index 3: only the k-mers starting at 0 to 3 hold it.
        fill(read, 100, 3, -1, -1);
        assertEquals(4, read.getErrorKMers(K));
        // At the last base: only the last k-mer.
        fill(read, 100, 99, -1, -1);
        assertEquals(1, read.getErrorKMers(K));
        // A deletion before index 50: the 30 k-mers that span the gap.
        fill(read, 100, -1, 50, -1);
        assertEquals(30, read.getErrorKMers(K));
        // A deletion before the first base changes no k-mer.
        fill(read, 100, -1, 0, -1);
        assertEquals(0, read.getErrorKMers(K));
        // An inserted base at index 50, as a substitution.
        fill(read, 100, -1, -1, 50);
        assertEquals(31, read.getErrorKMers(K));
        // Two errors ten bases apart: their k-mers overlap and count once.
        read.clear();
        for (int i = 0; i < 100; i++) {
            if (i == 50 || i == 60) {
                read.appendSubstituted((byte) 'A');
            } else {
                read.append((byte) 'C');
            }
        }
        assertEquals(41, read.getErrorKMers(K));
        // A read shorter than a k-mer has none.
        fill(read, 20, 5, -1, -1);
        assertEquals(0, read.getKMers(K));
        assertEquals(0, read.getErrorKMers(K));
    }

    @Test
    public void testNoErrors() {
        Random rnd = new Random(1);
        byte[] genome = genome(rnd, 5000);
        ReadSimulator sim = new ReadSimulator(new ReadErrorModel(0, 1, 0, 0), new ReadLengthModel(150, 0, K), K, rnd);
        int[] strands = new int[2];
        SimulationStats stats = sim.simulate(Collections.singletonList(genome), 10d, (read, contig, pos, reverse) -> {
            byte[] expected = Arrays.copyOfRange(genome, pos, pos + read.getLength());
            if (reverse) {
                reverseComplement(expected);
            }
            assertArrayEquals(expected, read.toBases());
            strands[reverse ? 1 : 0]++;
        });
        // Depth ten on 5000 bases with reads of 150.
        assertEquals(333, stats.getReads());
        assertEquals(0, stats.getErrorKMers());
        assertTrue(stats.getBases() <= 333 * 150);
        assertTrue(stats.getBases() > 0.95 * 333 * 150);
        assertTrue(strands[0] > 100 && strands[1] > 100);
    }

    @Test
    public void testSubstitutions() {
        Random rnd = new Random(2);
        byte[] genome = genome(rnd, 200000);
        double eps = 0.01;
        ReadSimulator sim = new ReadSimulator(new ReadErrorModel(eps, 1, 0, 0), new ReadLengthModel(150, 0, K), K, rnd);
        long[] diff = new long[1];
        SimulationStats stats = sim.simulate(Collections.singletonList(genome), 20d, (read, contig, pos, reverse) -> {
            byte[] expected = Arrays.copyOfRange(genome, pos, pos + read.getLength());
            if (reverse) {
                reverseComplement(expected);
            }
            byte[] bases = read.toBases();
            int d = 0;
            for (int i = 0; i < bases.length; i++) {
                if (bases[i] != expected[i]) {
                    d++;
                }
            }
            // A substitution always changes the base.
            assertEquals(read.getSubstitutions(), d);
            diff[0] += d;
        });
        assertEquals(eps, (double) diff[0] / stats.getBases(), 0.001);
        assertEquals(0, stats.getDeletions() + stats.getInsertions());
        // The share of k-mers with an error is that of independent errors.
        assertEquals(1 - Math.pow(1 - eps, K), stats.getErrorKMerShare(), 0.01);
    }

    @Test
    public void testIndels() {
        Random rnd = new Random(3);
        byte[] genome = genome(rnd, 200000);
        double eps = 0.02;
        ReadSimulator sim = new ReadSimulator(new ReadErrorModel(eps, 0.5, 0.3, 0.2), new ReadLengthModel(1000, 200, K), K, rnd);
        long[] lengths = new long[2];
        SimulationStats stats = sim.simulate(Collections.singletonList(genome), 10d, (read, contig, pos, reverse) -> {
            assertTrue(read.getLength() >= K);
            lengths[0] += read.getLength();
            lengths[1]++;
        });
        long errors = stats.getSubstitutions() + stats.getDeletions() + stats.getInsertions();
        // Errors per base of the sequence; an inserted base uses none up, a deleted one adds none to the read.
        double sequenceBases = stats.getBases() + stats.getDeletions() - stats.getInsertions();
        assertEquals(eps, errors / (sequenceBases + stats.getInsertions()), 0.002);
        assertEquals(0.5, (double) stats.getSubstitutions() / errors, 0.02);
        assertEquals(0.3, (double) stats.getDeletions() / errors, 0.02);
        assertEquals(0.2, (double) stats.getInsertions() / errors, 0.02);
        // A deletion is in one k-mer less than a substitution, so the share is a little below that of
        // independent base errors, and well above half of it.
        double independent = 1 - Math.pow(1 - eps, K);
        assertTrue(stats.getErrorKMerShare() < independent + 0.01);
        assertTrue(stats.getErrorKMerShare() > 0.9 * independent);
        assertEquals(1000, (double) lengths[0] / lengths[1], 40);
    }

    @Test
    public void testContigsAndDepth() {
        Random rnd = new Random(4);
        List<byte[]> contigs = Arrays.asList(genome(rnd, 30000), genome(rnd, 10000), new byte[0], genome(rnd, 20));
        ReadSimulator sim = new ReadSimulator(new ReadErrorModel(0, 1, 0, 0), new ReadLengthModel(100, 0, K), K, rnd);
        long[] perContig = new long[4];
        SimulationStats stats = sim.simulate(contigs, 50d, (read, contig, pos, reverse) -> perContig[contig]++);
        assertEquals(stats.getReads(), perContig[0] + perContig[1]);
        // The reads fall on the contigs by their length; the contig shorter than a k-mer gets none.
        assertEquals(3, (double) perContig[0] / perContig[1], 0.2);
        assertEquals(0, perContig[2] + perContig[3]);
        assertEquals(50, stats.getBases() / 40020d, 2);
    }

    private static void fill(SimulatedRead read, int length, int substituted, int deletedBefore, int inserted) {
        read.clear();
        for (int i = 0; i < length; i++) {
            if (i == deletedBefore) {
                read.deleted();
            }
            if (i == substituted) {
                read.appendSubstituted((byte) 'A');
            } else if (i == inserted) {
                read.appendInserted((byte) 'A');
            } else {
                read.append((byte) 'C');
            }
        }
    }

    private static byte[] genome(Random rnd, int length) {
        byte[] bases = {'A', 'C', 'G', 'T'};
        byte[] res = new byte[length];
        for (int i = 0; i < length; i++) {
            res[i] = bases[rnd.nextInt(4)];
        }
        return res;
    }

    // CGAT.reverse reverses and complements in one.
    private static void reverseComplement(byte[] seq) {
        CGAT.reverse(seq);
    }
}
