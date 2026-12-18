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

import java.util.Set;

import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.probfilter.XORBloomFilter;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;
import org.metagene.genestrip.util.KMerSampling;

/**
 * Abstract RefSeq FASTA reader that streams each contig's bases through a {@link CGATLongBuffer}
 * (applying the sampling rate, the DUST low-complexity filter and the adapter filter) and hands every
 * qualifying k-mer to {@link #handleStore(long)}.
 */
public abstract class AbstractStoreFastaReader extends AbstractRefSeqFastaReader {
	/** The ring buffer accumulating bases into k-mers. */
	protected final CGATLongBuffer byteRingBuffer;
	/** The number of k-mers dropped as low-complexity (DUST). */
	protected long dustCounter;
	/** The total number of filled k-mers seen. */
	protected long totalKmers;
	/** The number of k-mers dropped as adapter k-mers. */
	protected long adapterCounter;
	// The adapter k-mers to leave out, or null for none.
	private AdapterKMers adapterKMers;
	/** The number of k-mers of FASTQ inputs dropped at their first occurrence in their file. */
	protected long firstOccurrenceCounter;
	// How FASTQ inputs are filtered, or null for not at all; the filter is made on the first FASTQ file.
	private FastqKMerFilterSpec fastqKMerFilterSpec;
	private ProbFilter fastqKMerFilter;

	private boolean enableLowerCaseBases;
	/**
	 * The threshold selecting one k-mer in {@code kMerSampling}, or {@link KMerSampling#ALL} when every
	 * k-mer is taken. Held as the derived value so that the hot path needs no division.
	 */
	private final long samplingThreshold;

	/**
	 * Creates the reader.
	 *
	 * @param bufferSize the read buffer size
	 * @param taxNodes the requested tax nodes
	 * @param accessionMap the accession-to-taxid map
	 * @param k the k-mer length
	 * @param maxDust the maximum allowed low-complexity (dust) run length
	 * @param kMerSampling the k-mer sampling step size
	 * @param assemblyAccessionsOnly whether only genomic accessions are considered, dropping `NG_`, `NT_` and `NW_`
	 * @param contigsPerTaxid the per-taxid contig trie
	 * @param enableLowerCaseBases whether lower-case bases are included
	 */
	public AbstractStoreFastaReader(int bufferSize, Set<TaxIdNode> taxNodes, AccessionMap accessionMap, int k, 									int maxDust, int kMerSampling, boolean assemblyAccessionsOnly, StringLong2DigitTrie contigsPerTaxid,
									boolean enableLowerCaseBases) {
		super(bufferSize, taxNodes, accessionMap, k, kMerSampling, assemblyAccessionsOnly, contigsPerTaxid);
		byteRingBuffer = new CGATLongBuffer(k, maxDust);
		dustCounter = 0;
		this.enableLowerCaseBases = enableLowerCaseBases;
		this.samplingThreshold = KMerSampling.thresholdForOneIn(kMerSampling);
	}

	/**
	 * Sets the adapter <i>k</i>-mers this reader leaves out, as it leaves out dusty ones.
	 *
	 * @param adapterKMers the adapter <i>k</i>-mers, or {@code null} for none
	 */
	public void setAdapterKMers(AdapterKMers adapterKMers) {
		this.adapterKMers = adapterKMers;
	}

	/**
	 * Sets how the <i>k</i>-mers of FASTQ inputs are filtered by occurrence, see
	 * {@link FastqKMerFilterSpec}. Set before the first file is read.
	 *
	 * @param spec the filter's specification, or {@code null} to keep every <i>k</i>-mer of FASTQ inputs
	 */
	public void setFastqKMerFilter(FastqKMerFilterSpec spec) {
		fastqKMerFilterSpec = spec;
		fastqKMerFilter = null;
	}

	/**
	 * Returns the number of <i>k</i>-mers of FASTQ inputs left out at their first occurrence in their file.
	 *
	 * @return the number
	 */
	public long getFirstOccurrenceCounter() {
		return firstOccurrenceCounter;
	}

	/**
	 * Clears the occurrence filter at the start of a FASTQ input, so that it counts per file.
	 */
	@Override
	protected void start() {
		super.start();
		if (fastqKMerFilterSpec != null && isFastq()) {
			if (fastqKMerFilter == null) {
				fastqKMerFilter = new XORBloomFilter(fastqKMerFilterSpec.getFpp(), fastqKMerFilterSpec.getExpectedKMers());
			} else {
				fastqKMerFilter.clear();
			}
		}
	}

	/**
	 * Returns whether the given <i>k</i>-mer of a FASTQ input occurs for the first time in its file, and is
	 * therefore left out. Records the occurrence. Always {@code false} for FASTA inputs and without a filter.
	 *
	 * @param kmer the canonical <i>k</i>-mer
	 * @return whether it is the <i>k</i>-mer's first occurrence in the FASTQ file
	 */
	protected final boolean isFirstFastqOccurrence(long kmer) {
		return fastqKMerFilter != null && isFastq() && fastqKMerFilter.putLong(kmer);
	}

	/**
	 * Returns whether the given <i>k</i>-mer is one of an adapter, and is therefore left out.
	 *
	 * @param kmer the canonical <i>k</i>-mer
	 * @return whether it is an adapter <i>k</i>-mer
	 */
	protected final boolean isAdapter(long kmer) {
		return adapterKMers != null && adapterKMers.contains(kmer);
	}

	/**
	 * Returns the number of <i>k</i>-mers left out as adapter <i>k</i>-mers.
	 *
	 * @return the number
	 */
	public long getAdapterCounter() {
		return adapterCounter;
	}

	/**
	 * Resets the k-mer ring buffer in addition to the superclass contig reset.
	 */
	@Override
	protected void startContig() {
		super.startContig();
		byteRingBuffer.reset();
	}

	/**
	 * Resets the k-mer ring buffer, so that no k-mer spans two reads of a FASTQ file.
	 */
	@Override
	protected void startRead() {
		byteRingBuffer.reset();
	}

	/**
	 * Feeds a data line's bases through the k-mer ring buffer and hands every filled, non-low-complexity
	 * k-mer that belongs to the sample to {@link #handleStore(long)}.
	 */
	@Override
	protected void dataLine() {
		if (includeContig) {
			// Strip the trailing line terminator(s) the reader includes in 'size': a single '\n',
			// or '\r\n' for CRLF files. A final line without a trailing newline keeps all bytes
			// (so its last base is not dropped, and a stray '\r' does not reset the ring buffer).
			int end = size;
			while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
				end--;
			}
			for (int i = 0; i < end; i++) {
				byteRingBuffer.put(enableLowerCaseBases ? CGAT.cgatToUpperCase(target[i]) : target[i]);
				bpsInContig++;
				if (byteRingBuffer.isFilled()) {
					// Which k-mers are kept follows from the k-mer, not from where in the contig it sits,
					// so a k-mer is kept in every genome it occurs in or in none - see KMerSampling for
					// why the database would otherwise misplace the ones it does keep. The canonical
					// encoding travels on to handleStore(), which would only have to compute it again.
					long kmer = byteRingBuffer.getStandardKMer();
					if (KMerSampling.isSampled(kmer, samplingThreshold)) {
						if (byteRingBuffer.isDust()) {
							dustCounter++;
						} else if (isAdapter(kmer)) {
							adapterCounter++;
						} else if (isFirstFastqOccurrence(kmer)) {
							firstOccurrenceCounter++;
						} else if (handleStore(kmer)) {
							kmersInContig++;
						}
						totalKmers++;
					}
				}
			}
		}
	}

	/**
	 * Stores the given k-mer; returns whether it was counted as included.
	 *
	 * @param kmer the canonical k-mer, as {@link CGATLongBuffer#getStandardKMer()} yields it
	 * @return whether the k-mer was counted as included
	 */
	protected abstract boolean handleStore(long kmer);
}
