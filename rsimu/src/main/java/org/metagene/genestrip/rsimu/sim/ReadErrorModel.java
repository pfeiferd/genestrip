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

import java.util.Random;

/**
 * Sequencing errors of a read: one error rate per base and, where an error falls, one of three
 * operations with given shares.
 * <p>
 * At every base of the sequence an error occurs with the error rate. The error is a substitution, by
 * one of the three other bases, a deletion, which leaves the base out, or an insertion, which puts a
 * base drawn evenly before it. No technology is assumed: the rate does not depend on the place in the
 * read or on the bases around it.
 */
public class ReadErrorModel {
    private static final byte[] BASES = {'A', 'C', 'G', 'T'};

    private final double errorRate;
    private final double substitution;
    private final double deletion;

    /**
     * Creates the model.
     *
     * @param errorRate    the chance of an error at a base, in {@code [0, 1)}
     * @param substitution the share of the errors that replace the base
     * @param deletion     the share of the errors that leave the base out
     * @param insertion    the share of the errors that insert a base; the three shares sum to one
     */
    public ReadErrorModel(double errorRate, double substitution, double deletion, double insertion) {
        if (!(errorRate >= 0 && errorRate < 1)) {
            throw new IllegalArgumentException("Error rate not in [0, 1): " + errorRate);
        }
        if (substitution < 0 || deletion < 0 || insertion < 0
                || Math.abs(substitution + deletion + insertion - 1) > 1e-9) {
            throw new IllegalArgumentException("Shares of the operations must be non-negative and sum to one: "
                    + substitution + ", " + deletion + ", " + insertion);
        }
        this.errorRate = errorRate;
        this.substitution = substitution;
        this.deletion = deletion;
    }

    /**
     * Returns the chance of an error at a base.
     *
     * @return the error rate
     */
    public double getErrorRate() {
        return errorRate;
    }

    /**
     * Reads a stretch of a sequence with errors. The read ends when it has the given number of bases
     * or the stretch is used up, whichever comes first, so a read near the end of the stretch is
     * shorter.
     *
     * @param sequence the sequence
     * @param start    the first base of the stretch
     * @param end      the end of the stretch, exclusive
     * @param length   the bases the read is to have
     * @param read     the read to fill; it is cleared first
     * @param random   the source of chance
     * @return the bases of the stretch that were used up
     */
    public int read(byte[] sequence, int start, int end, int length, SimulatedRead read, Random random) {
        read.clear();
        int pos = start;
        while (read.getLength() < length && pos < end) {
            if (errorRate > 0 && random.nextDouble() < errorRate) {
                double op = random.nextDouble();
                if (op < substitution) {
                    read.appendSubstituted(otherBase(sequence[pos++], random));
                } else if (op < substitution + deletion) {
                    read.deleted();
                    pos++;
                } else {
                    read.appendInserted(BASES[random.nextInt(4)]);
                }
            } else {
                read.append(sequence[pos++]);
            }
        }
        return pos - start;
    }

    /**
     * Draws a base other than the given one, each of the three alike. For a letter that is no base, any
     * of the four is drawn.
     *
     * @param base   the base to replace
     * @param random the source of chance
     * @return the base read instead
     */
    protected byte otherBase(byte base, Random random) {
        int own = -1;
        for (int i = 0; i < 4; i++) {
            if (BASES[i] == base || BASES[i] == base - 32) {
                own = i;
            }
        }
        if (own < 0) {
            return BASES[random.nextInt(4)];
        }
        return BASES[(own + 1 + random.nextInt(3)) % 4];
    }
}
