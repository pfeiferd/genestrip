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
package org.metagene.genestrip.refseq;

import java.io.File;
import java.util.Set;

import org.metagene.genestrip.probfilter.BloomFilter;

/**
 * Leaves out the k-mers of an isolate's reads that occur only once in the file: most of the k-mers a
 * sequencing error makes are met once, the isolate's own k-mers as often as the coverage. A k-mer is
 * passed on only when the Bloom filter holds it already; otherwise it is entered there. The filter is
 * emptied at the start of every file. FASTA files, and the files of no isolate line, pass unfiltered.
 * <p>
 * One instance per reader, as {@link StoreKMerFilter} wants it; the Bloom filter is made at the first
 * isolate file the reader meets and kept for the next.
 */
public class IsolateKMerFilter implements StoreKMerFilter {
    private final Set<File> files;
    private final long capacity;
    private final double fpp;
    private BloomFilter seen;
    private boolean active;

    /**
     * Creates the filter.
     *
     * @param files    the files of the isolate lines
     * @param capacity the distinct k-mers of the largest isolate file, for which the Bloom filter is sized
     * @param fpp      the false positive probability of the Bloom filter: the share of the k-mers met once
     *                 that pass nonetheless
     */
    public IsolateKMerFilter(Set<File> files, long capacity, double fpp) {
        this.files = files;
        this.capacity = Math.max(1, capacity);
        this.fpp = fpp;
    }

    @Override
    public void startFile(File file, boolean fastq) {
        active = fastq && file != null && (files.contains(file) || files.contains(file.getAbsoluteFile()));
        if (active) {
            if (seen == null) {
                seen = new BloomFilter(fpp, capacity);
            } else {
                seen.clear();
            }
        }
    }

    @Override
    public boolean exclude(long kmer) {
        // Entered and left out at its first occurrence, passed at every later one.
        return active && seen.putLong(kmer);
    }
}
