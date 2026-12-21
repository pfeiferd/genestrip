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

import java.util.List;
import java.util.Random;

import org.metagene.genestrip.util.CGAT;

/**
 * Draws reads from a genome at a given depth.
 * <p>
 * A read starts at a base drawn evenly over the contigs of the genome, on either strand alike, and
 * runs to its length or to the end of the contig. A read shorter than a k-mer is drawn anew. The
 * errors are those of the {@link ReadErrorModel}, the lengths those of the {@link ReadLengthModel}.
 * The number of reads is the depth times the bases of the genome over the mean length of a read, so
 * the depth is that of the bases read, before errors.
 */
public class ReadSimulator {
    private static final int MAX_TRIES = 1000;

    private final ReadErrorModel errorModel;
    private final ReadLengthModel lengthModel;
    private final int k;
    private final Random random;
    private final SimulatedRead read;
    private byte[] window;

    /**
     * Creates a simulator.
     *
     * @param errorModel  the errors of a read
     * @param lengthModel the lengths of the reads
     * @param k           the length of a k-mer, the least length of a read
     * @param random      the source of chance
     */
    public ReadSimulator(ReadErrorModel errorModel, ReadLengthModel lengthModel, int k, Random random) {
        this.errorModel = errorModel;
        this.lengthModel = lengthModel;
        this.k = k;
        this.random = random;
        read = new SimulatedRead((int) (2 * lengthModel.getMean()));
        window = new byte[0];
    }

    /**
     * Returns the number of reads that give the depth on a genome of the given size.
     *
     * @param genomeBases the bases of the genome
     * @param depth       the depth
     * @return the reads
     */
    public long readsForDepth(long genomeBases, double depth) {
        return Math.round(depth * genomeBases / lengthModel.getMean());
    }

    /**
     * Draws the reads of a genome at the given depth.
     *
     * @param contigs  the contigs of the genome
     * @param depth    the depth
     * @param consumer takes the reads
     * @return what was drawn
     */
    public SimulationStats simulate(List<byte[]> contigs, double depth, ReadConsumer consumer) {
        long total = 0;
        for (byte[] contig : contigs) {
            total += contig.length;
        }
        return simulate(contigs, readsForDepth(total, depth), consumer);
    }

    /**
     * Draws a number of reads of a genome.
     *
     * @param contigs  the contigs of the genome
     * @param reads    the number of reads
     * @param consumer takes the reads
     * @return what was drawn
     */
    public SimulationStats simulate(List<byte[]> contigs, long reads, ReadConsumer consumer) {
        long[] ends = new long[contigs.size()];
        long total = 0;
        for (int i = 0; i < ends.length; i++) {
            total += contigs.get(i).length;
            ends[i] = total;
        }
        SimulationStats stats = new SimulationStats();
        if (total == 0) {
            return stats;
        }
        for (long r = 0; r < reads; r++) {
            for (int t = 0; t < MAX_TRIES; t++) {
                long at = nextLong(total);
                int c = 0;
                while (ends[c] <= at) {
                    c++;
                }
                int pos = (int) (at - (c == 0 ? 0 : ends[c - 1]));
                boolean reverse = random.nextBoolean();
                int first = readAt(contigs.get(c), pos, reverse, lengthModel.next(random));
                if (read.getLength() >= k) {
                    stats.add(read, k);
                    consumer.read(read, c, first, reverse);
                    break;
                }
            }
        }
        return stats;
    }

    /**
     * Fills the read from a contig. On the forward strand the read starts at the given base and runs
     * on. On the reverse strand it starts at the given base and runs back, read as the reverse
     * complement.
     *
     * @param contig  the contig
     * @param pos     the base the read starts at
     * @param reverse whether the read is from the reverse strand
     * @param length  the bases the read is to have
     * @return the first base of the contig the read covers on the forward strand
     */
    protected int readAt(byte[] contig, int pos, boolean reverse, int length) {
        if (!reverse) {
            errorModel.read(contig, pos, contig.length, length, read, random);
            return pos;
        }
        // Deletions use up more bases of the sequence than the read has, so the window is wider.
        int size = Math.min(pos + 1, 2 * length + 16);
        if (window.length < size) {
            window = new byte[size];
        }
        for (int i = 0; i < size; i++) {
            byte c = CGAT.toComplement(contig[pos - i]);
            window[i] = c < 0 ? (byte) 'N' : c;
        }
        return pos + 1 - errorModel.read(window, 0, size, length, read, random);
    }

    // A long drawn evenly from [0, bound).
    private long nextLong(long bound) {
        if (bound <= Integer.MAX_VALUE) {
            return random.nextInt((int) bound);
        }
        long bits;
        long val;
        do {
            bits = random.nextLong() >>> 1;
            val = bits % bound;
        } while (bits - val + (bound - 1) < 0);
        return val;
    }
}
