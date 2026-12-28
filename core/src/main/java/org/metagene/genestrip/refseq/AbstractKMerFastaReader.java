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
import java.io.IOException;

import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;
import org.metagene.genestrip.util.KMerSampling;

/**
 * Reads the k-mers of a fasta or FASTQ file as a database of Genestrip reads them, and hands each one on
 * to {@link #handleKMer(long)}: canonical, with the sampling ({@code kMerSampling}), the dust filter
 * ({@code maxDust}), the adapter k-mers left out and, where one is set, the filter against sequencing
 * errors. It is the per-k-mer half of {@link AbstractStoreFastaReader} without the half that walks the
 * RefSeq release --- for a pass that reads a file it has in hand rather than the collection, and is to
 * read it exactly as the database was read.
 * <p>
 * {@link AbstractStoreFastaReader} does not derive from this class, Java granting one superclass and that
 * one being taken by the reader of the RefSeq release; the two therefore carry the same loop, which is
 * worth knowing before either is changed.
 */
public abstract class AbstractKMerFastaReader extends AbstractFastaReader {
    /** The ring buffer accumulating bases into k-mers. */
    protected final CGATLongBuffer byteRingBuffer;
    /** The number of all filled k-mers, those the sampling left out included. */
    protected long allKmers;
    /** The number of filled k-mers the sampling kept, whatever became of them after. */
    protected long totalKmers;
    /** The number of k-mers dropped as low-complexity (DUST). */
    protected long dustCounter;
    /** The number of k-mers dropped as adapter k-mers. */
    protected long adapterCounter;
    /** The number of k-mers left out by the {@link StoreKMerFilter}. */
    protected long excludedCounter;

    private final long samplingThreshold;
    private final boolean enableLowerCaseBases;
    private AdapterKMers adapterKMers;
    private StoreKMerFilter kMerFilter;
    // The file being read, which the filter against sequencing errors is told about.
    private File readFile;

    /**
     * Creates the reader.
     *
     * @param bufferSize           the size of the line buffer
     * @param k                    the length of the k-mers
     * @param maxDust              the dust filter, as {@code maxDust} has it
     * @param kMerSampling         the sampling, as {@code kMerSampling} has it
     * @param enableLowerCaseBases whether lower case bases count as bases
     */
    public AbstractKMerFastaReader(int bufferSize, int k, int maxDust, int kMerSampling,
                                   boolean enableLowerCaseBases) {
        super(bufferSize);
        byteRingBuffer = new CGATLongBuffer(k, maxDust);
        samplingThreshold = KMerSampling.thresholdForOneIn(kMerSampling);
        this.enableLowerCaseBases = enableLowerCaseBases;
    }

    /**
     * Sets the adapter k-mers to leave out.
     *
     * @param adapterKMers the adapter k-mers, or {@code null} for none
     */
    public void setAdapterKMers(AdapterKMers adapterKMers) {
        this.adapterKMers = adapterKMers;
    }

    /**
     * Sets the filter against sequencing errors to leave out, which a file of reads needs and a sequence
     * does not.
     *
     * @param kMerFilter the filter, or {@code null} for none
     */
    public void setStoreKMerFilter(StoreKMerFilter kMerFilter) {
        this.kMerFilter = kMerFilter;
    }

    /**
     * Returns whether a k-mer is one of the adapter k-mers.
     *
     * @param kmer the k-mer
     * @return whether it is
     */
    protected final boolean isAdapter(long kmer) {
        return adapterKMers != null && adapterKMers.contains(kmer);
    }

    /**
     * Returns the number of all filled k-mers read, those the sampling left out included.
     *
     * @return their number
     */
    public long getAllKmers() {
        return allKmers;
    }

    /**
     * Returns the number of k-mers dropped before {@link #handleKMer(long)} saw them: by the dust filter,
     * as adapters, by the filter against sequencing errors, or by the sampling.
     *
     * @return their number
     */
    public long getDroppedKmers() {
        return allKmers - totalKmers + dustCounter + adapterCounter + excludedCounter;
    }

    @Override
    public void readFasta(File file) throws IOException {
        readFile = file;
        try {
            super.readFasta(file);
        } finally {
            readFile = null;
        }
    }

    @Override
    protected void start() {
        super.start();
        if (kMerFilter != null) {
            kMerFilter.startFile(readFile, isFastq());
        }
    }

    @Override
    protected void infoLine() {
        byteRingBuffer.reset();
    }

    @Override
    protected void startRead() {
        byteRingBuffer.reset();
    }

    /**
     * Returns whether the k-mers of the lines now being read are wanted at all. Yes by default; a
     * subclass that reads a file selectively says otherwise.
     *
     * @return whether they are
     */
    protected boolean isIncludeKMers() {
        return true;
    }

    @Override
    protected void dataLine() {
        if (!isIncludeKMers()) {
            return;
        }
        // Strip the trailing line terminator(s) the reader includes in 'size': a single '\n', or '\r\n'
        // for CRLF files. A final line without a trailing newline keeps all bytes.
        int end = size;
        while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
            end--;
        }
        for (int i = 0; i < end; i++) {
            byteRingBuffer.put(enableLowerCaseBases ? CGAT.cgatToUpperCase(target[i]) : target[i]);
            if (byteRingBuffer.isFilled()) {
                // Which k-mers are kept follows from the k-mer, not from where in the contig it sits, so a
                // k-mer is kept in every genome it occurs in or in none - see KMerSampling.
                long kmer = byteRingBuffer.getStandardKMer();
                allKmers++;
                if (KMerSampling.isSampled(kmer, samplingThreshold)) {
                    if (byteRingBuffer.isDust()) {
                        dustCounter++;
                    } else if (isAdapter(kmer)) {
                        adapterCounter++;
                    } else if (kMerFilter != null && kMerFilter.exclude(kmer)) {
                        excludedCounter++;
                    } else {
                        handleKMer(kmer);
                    }
                    totalKmers++;
                }
            }
        }
    }

    /**
     * Takes a k-mer the database would hold, canonically encoded.
     *
     * @param kmer the k-mer
     */
    protected abstract void handleKMer(long kmer);
}
