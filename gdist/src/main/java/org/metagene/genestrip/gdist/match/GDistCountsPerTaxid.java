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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.match.CountsPerTaxid;

/**
 * The counts of a tax id with, for a node the genome distribution is measured at, the reads per part of
 * its genome (see {@link GDistCounter}). Reads without a k-mer with a position, or with an ambiguous one
 * only, are counted apart.
 * <p>
 * The histogram is only allocated once a read is counted, as most tax ids get none.
 */
public class GDistCountsPerTaxid extends CountsPerTaxid {
    private static final long serialVersionUID = 1L;

    /** The number of parts a genome is divided into. */
    private final int bins;
    /** The reads per part of the genome, {@code null} until a read is counted. */
    private long[] histogram;
    /** The reads without a k-mer with a position. */
    private long withoutPosition;
    /** The reads whose k-mers with a position are all ambiguous. */
    private long ambiguous;
    /** The node's k-mers per part of the genome, the expected distribution of the reads. */
    private long[] expected;
    /** The tax id of the node the genome measured on is from, for a node the distribution is measured at. */
    private String source;
    /** The shared fraction with that genome. */
    private double speciesSharedFraction = Double.NaN;
    /** The lower bound of {@link #speciesSharedFraction}. */
    private double speciesSharedFractionLow = Double.NaN;
    /** The upper bound of {@link #speciesSharedFraction}. */
    private double speciesSharedFractionHigh = Double.NaN;
    /** The evolutionary distance from that genome. */
    private double speciesEvoDistance = Double.NaN;
    /** The lower bound of {@link #speciesEvoDistance}. */
    private double speciesEvoDistanceLow = Double.NaN;
    /** The upper bound of {@link #speciesEvoDistance}. */
    private double speciesEvoDistanceHigh = Double.NaN;

    /**
     * Creates the counts; see {@link CountsPerTaxid#CountsPerTaxid(int, String, int)}.
     *
     * @param level            the level of the tax id in the tree
     * @param taxid            the tax id
     * @param maxReadSizeBytes the largest read size in bytes
     * @param bins             the number of parts a genome is divided into
     */
    public GDistCountsPerTaxid(int level, String taxid, int maxReadSizeBytes, int bins) {
        super(level, taxid, maxReadSizeBytes);
        this.bins = bins;
    }

    /**
     * Counts a read by the value its k-mer has in the positions.
     *
     * @param value {@link GDistPositions#NONE}, {@code 1..bins} for a part, or {@link GDistPositions#AMBIGUOUS}
     */
    public synchronized void countRead(int value) {
        if (value == GDistPositions.NONE) {
            withoutPosition++;
        } else if (value == GDistPositions.AMBIGUOUS) {
            ambiguous++;
        } else {
            if (histogram == null) {
                histogram = new long[bins];
            }
            histogram[value - 1]++;
        }
    }

    /**
     * Adds counts made elsewhere, by a {@link GDistCounter} for this tax id.
     *
     * @param histogram       the reads per part, {@code bins} long
     * @param withoutPosition the reads without a k-mer with a position
     * @param ambiguous       the reads with a k-mer with an ambiguous position only
     */
    public synchronized void addCounts(long[] histogram, long withoutPosition, long ambiguous) {
        if (histogram.length != bins) {
            throw new IllegalArgumentException("Expected " + bins + " parts, got " + histogram.length);
        }
        boolean any = false;
        for (long c : histogram) {
            any |= c > 0;
        }
        if (any) {
            if (this.histogram == null) {
                this.histogram = new long[bins];
            }
            for (int i = 0; i < bins; i++) {
                this.histogram[i] += histogram[i];
            }
        }
        this.withoutPosition += withoutPosition;
        this.ambiguous += ambiguous;
    }

    /**
     * Returns the reads per part of the genome.
     *
     * @return a copy of the histogram, or {@code null} if no read was counted in a part
     */
    public synchronized long[] getHistogram() {
        return histogram == null ? null : histogram.clone();
    }

    /**
     * Sets the k-mers the database stores at this node per part of the genome: the distribution its
     * histogram should follow if the reads come evenly from the whole genome, since a read counts in
     * the part of its k-mer at this node.
     *
     * @param expected the k-mers per part, {@code bins} long, or {@code null} if not known
     */
    public synchronized void setExpected(long[] expected) {
        if (expected != null && expected.length != bins) {
            throw new IllegalArgumentException("Expected " + bins + " parts, got " + expected.length);
        }
        this.expected = expected;
    }

    /**
     * Returns the k-mers the database stores at this node per part of the genome.
     *
     * @return the k-mers per part, or {@code null} if not known
     */
    public synchronized long[] getExpected() {
        return expected;
    }

    /**
     * Sets the tax id of the node the genome measured on is from: the genome laid out for this node, at
     * its genome node or the data node of its taxon.
     *
     * @param source the tax id, or {@code null}
     */
    public synchronized void setSource(String source) {
        this.source = source;
    }

    /**
     * Returns the tax id of the node the genome measured on is from.
     *
     * @return the tax id, or {@code null} if this node is not measured at
     */
    public synchronized String getSource() {
        return source;
    }

    /**
     * Sets the shared fraction of the sample with the genome measured on and the evolutionary distance
     * from it, each with its confidence interval.
     *
     * @param sharedFraction the estimate, the lower and the upper bound, any of them {@code NaN}
     * @param distance       the distance, its lower and its upper bound, any of them {@code NaN}
     */
    public synchronized void setSpeciesEstimate(double[] sharedFraction, double[] distance) {
        speciesSharedFraction = sharedFraction[0];
        speciesSharedFractionLow = sharedFraction[1];
        speciesSharedFractionHigh = sharedFraction[2];
        speciesEvoDistance = distance[0];
        speciesEvoDistanceLow = distance[1];
        speciesEvoDistanceHigh = distance[2];
    }

    /**
     * Returns the evolutionary distance of the sample from the genome measured on and its confidence
     * interval.
     *
     * @return the distance, its lower and its upper bound, any of them {@code NaN}
     */
    public synchronized double[] getSpeciesEvoDistance() {
        return new double[] { speciesEvoDistance, speciesEvoDistanceLow, speciesEvoDistanceHigh };
    }

    /**
     * Returns the shared fraction of the sample with the genome measured on and its confidence interval.
     *
     * @return the estimate, the lower and the upper bound, any of them {@code NaN}
     */
    public synchronized double[] getSpeciesSharedFraction() {
        return new double[] { speciesSharedFraction, speciesSharedFractionLow, speciesSharedFractionHigh };
    }

    /**
     * Returns the reads counted whose k-mer had no position.
     *
     * @return the number of reads without a position
     */
    public synchronized long getWithoutPosition() {
        return withoutPosition;
    }

    /**
     * Returns the reads counted whose k-mer had an ambiguous position.
     *
     * @return the number of reads with an ambiguous position
     */
    public synchronized long getAmbiguous() {
        return ambiguous;
    }
}
