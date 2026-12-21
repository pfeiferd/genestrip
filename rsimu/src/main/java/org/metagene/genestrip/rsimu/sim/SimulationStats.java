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
 * What was drawn from one genome: the truth a match of the reads is checked against.
 */
public class SimulationStats {
    private long reads;
    private long bases;
    private long kmers;
    private long errorKMers;
    private long substitutions;
    private long deletions;
    private long insertions;

    /**
     * Adds a read.
     *
     * @param read the read
     * @param k    the length of a k-mer
     */
    public void add(SimulatedRead read, int k) {
        reads++;
        bases += read.getLength();
        kmers += read.getKMers(k);
        errorKMers += read.getErrorKMers(k);
        substitutions += read.getSubstitutions();
        deletions += read.getDeletions();
        insertions += read.getInsertions();
    }

    /**
     * Returns the number of reads.
     *
     * @return the reads
     */
    public long getReads() {
        return reads;
    }

    /**
     * Returns the number of bases of the reads.
     *
     * @return the bases
     */
    public long getBases() {
        return bases;
    }

    /**
     * Returns the number of k-mers of the reads.
     *
     * @return the k-mers
     */
    public long getKMers() {
        return kmers;
    }

    /**
     * Returns the number of k-mers of the reads that hold an error.
     *
     * @return the k-mers with an error
     */
    public long getErrorKMers() {
        return errorKMers;
    }

    /**
     * Returns the share of the k-mers of the reads that hold an error.
     *
     * @return the share, zero without k-mers
     */
    public double getErrorKMerShare() {
        return kmers == 0 ? 0 : (double) errorKMers / kmers;
    }

    /**
     * Returns the number of bases replaced.
     *
     * @return the substitutions
     */
    public long getSubstitutions() {
        return substitutions;
    }

    /**
     * Returns the number of bases left out.
     *
     * @return the deletions
     */
    public long getDeletions() {
        return deletions;
    }

    /**
     * Returns the number of bases inserted.
     *
     * @return the insertions
     */
    public long getInsertions() {
        return insertions;
    }
}
