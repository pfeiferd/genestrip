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

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.match.CountsPerTaxid;

/**
 * The counts of a tax id with, for a data or genome node, the reads per part of its genome: a read
 * counts here if it is the deepest node of the read's k-mers (see {@link GDistCounter}), in the part
 * its k-mer lies in. Reads whose k-mer has no position, or an ambiguous one, are counted apart.
 * <p>
 * The histogram is only allocated once a read is counted, as most tax ids get none.
 */
public class GDistCountsPerTaxid extends CountsPerTaxid {
    private static final long serialVersionUID = 1L;

    private final int bins;
    private long[] histogram;
    private long withoutPosition;
    private long ambiguous;

    /**
     * Creates the counts; see {@link CountsPerTaxid#CountsPerTaxid(int, String, int)}.
     *
     * @param bins the number of parts a genome is divided into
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
     * Returns the reads per part of the genome.
     *
     * @return a copy of the histogram, or {@code null} if no read was counted in a part
     */
    public synchronized long[] getHistogram() {
        return histogram == null ? null : histogram.clone();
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
