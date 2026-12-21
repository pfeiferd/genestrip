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

/**
 * One simulated read: its bases and where it differs from the sequence it was read from.
 * <p>
 * A read is filled by {@link ReadErrorModel#read}. Each error is kept with the index in the read it
 * falls at: a substituted or an inserted base at its own index, a deletion at the index of the base
 * that follows the gap. From these the k-mers of the read that hold an error are counted, which is the
 * truth the error share of a sample is checked against. An instance is reused from read to read.
 */
public class SimulatedRead {
    private byte[] bases;
    private int length;
    private int[] errorIndex;
    private boolean[] errorIsGap;
    private int errors;
    private int substitutions;
    private int deletions;
    private int insertions;

    /**
     * Creates a read that can hold the given number of bases; it grows where a read is longer.
     *
     * @param capacity the bases the read can hold at first
     */
    public SimulatedRead(int capacity) {
        bases = new byte[Math.max(1, capacity)];
        errorIndex = new int[16];
        errorIsGap = new boolean[16];
    }

    /**
     * Empties the read for the next one.
     */
    public void clear() {
        length = 0;
        errors = 0;
        substitutions = 0;
        deletions = 0;
        insertions = 0;
    }

    /**
     * Appends a base as it is in the sequence.
     *
     * @param base the base
     */
    public void append(byte base) {
        if (length == bases.length) {
            bases = java.util.Arrays.copyOf(bases, 2 * bases.length);
        }
        bases[length++] = base;
    }

    /**
     * Appends a base that replaces the base of the sequence.
     *
     * @param base the base read instead
     */
    public void appendSubstituted(byte base) {
        addError(length, false);
        substitutions++;
        append(base);
    }

    /**
     * Appends a base that the sequence does not hold.
     *
     * @param base the base inserted
     */
    public void appendInserted(byte base) {
        addError(length, false);
        insertions++;
        append(base);
    }

    /**
     * Notes that a base of the sequence was left out before the next base of the read.
     */
    public void deleted() {
        addError(length, true);
        deletions++;
    }

    private void addError(int index, boolean gap) {
        if (errors == errorIndex.length) {
            errorIndex = java.util.Arrays.copyOf(errorIndex, 2 * errors);
            errorIsGap = java.util.Arrays.copyOf(errorIsGap, 2 * errors);
        }
        errorIndex[errors] = index;
        errorIsGap[errors++] = gap;
    }

    /**
     * Returns the array holding the bases; only the first {@link #getLength()} are the read.
     *
     * @return the bases
     */
    public byte[] getBases() {
        return bases;
    }

    /**
     * Returns the number of bases of the read.
     *
     * @return the length
     */
    public int getLength() {
        return length;
    }

    /**
     * Returns the bases of the read as an array of their own.
     *
     * @return a copy of the bases
     */
    public byte[] toBases() {
        return java.util.Arrays.copyOf(bases, length);
    }

    /**
     * Returns the number of bases replaced.
     *
     * @return the substitutions
     */
    public int getSubstitutions() {
        return substitutions;
    }

    /**
     * Returns the number of bases of the sequence left out.
     *
     * @return the deletions
     */
    public int getDeletions() {
        return deletions;
    }

    /**
     * Returns the number of bases inserted.
     *
     * @return the insertions
     */
    public int getInsertions() {
        return insertions;
    }

    /**
     * Returns the number of k-mers of the read.
     *
     * @param k the length of a k-mer
     * @return {@code length - k + 1}, or zero for a shorter read
     */
    public int getKMers(int k) {
        return Math.max(0, length - k + 1);
    }

    /**
     * Counts the k-mers of the read that hold an error. A substituted or an inserted base is in up to
     * {@code k} k-mers, those that hold it. A deletion is in up to {@code k - 1}, those that span the
     * gap. A deletion before the first or after the last base of the read changes no k-mer.
     *
     * @param k the length of a k-mer
     * @return the k-mers with at least one error
     */
    public int getErrorKMers(int k) {
        int kmers = getKMers(k);
        if (kmers == 0 || errors == 0) {
            return 0;
        }
        // The errors are in the order of the read, so the ranges of k-mer starts are too.
        int res = 0;
        int covered = 0;
        for (int i = 0; i < errors; i++) {
            int from = Math.max(covered, errorIndex[i] - k + 1);
            int to = Math.min(kmers - 1, errorIsGap[i] ? errorIndex[i] - 1 : errorIndex[i]);
            if (to >= from) {
                res += to - from + 1;
                covered = to + 1;
            }
        }
        return res;
    }
}
