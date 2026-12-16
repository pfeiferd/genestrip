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
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.probfilter.BlockedBloomFilter;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;

import it.unimi.dsi.fastutil.longs.LongIterator;
import it.unimi.dsi.fastutil.longs.LongOpenHashSet;

/**
 * The <i>k</i>-mers of adapter sequences, which a database is to leave out like dusty ones.
 * <p>
 * Adapters reach the reference genomes as contamination, and their <i>k</i>-mers would then be filed
 * at whatever taxon carries them, so that every read with an adapter in it counts for that taxon. The
 * <i>k</i>-mers here are those of the fasta files that {@code adapterFastas} names and that
 * {@code additional.txt} names with {@code adapter} in place of the tax id.
 * <p>
 * They are held in an exact hash set of their canonical encodings, with a {@link BlockedBloomFilter} in
 * front of it. The filter alone would not do: each of its false positives would drop a genuine genome
 * <i>k</i>-mer from the database, thousands of them for a build over billions even at a small rate. But
 * nearly every <i>k</i>-mer a build asks about is no adapter's, and the filter turns those away faster
 * than the hash set: measured on 10,000 adapter <i>k</i>-mers and random queries, about 2.3 ns per
 * query instead of 13 ns. Only what the filter lets through - the adapter <i>k</i>-mers and some three
 * in a thousand others - is looked up in the set.
 */
public class AdapterKMers {
	// Bits per key of the filter: 16 gives a false positive rate of about 0.3 %.
	private static final int FILTER_BITS_PER_KEY = 16;

	private final int k;
	private final LongOpenHashSet kmers;
	private final BlockedBloomFilter filter;
	// The names of entries to leave out that no file had.
	private final Set<String> unmatchedExcludes;

	/**
	 * Reads the <i>k</i>-mers of all sequences of the given fasta files, in their canonical encoding.
	 * Every <i>k</i>-mer is taken, without sampling and without the dust filter: the set is asked only
	 * for the <i>k</i>-mers that a build keeps anyway.
	 * <p>
	 * An entry whose name is among {@code excludes} is passed over, so that a single adapter can be
	 * switched off without editing its file. Its name is the first word of its header; for a header
	 * with {@code |}-separated parts, as in UniVec's {@code gnl|uv|NGB00007.1:1-45}, the last part, and
	 * that part without its {@code :}-range, count as its name too: {@code NGB00007.1} switches that entry
	 * off.
	 *
	 * @param files                the adapter fasta files
	 * @param k                    the <i>k</i>-mer length
	 * @param enableLowerCaseBases whether lower-case bases count as bases, as for the genomes
	 * @param excludes             the names of entries to leave out, possibly none
	 * @throws IOException if a file cannot be read
	 */
	public AdapterKMers(Collection<File> files, int k, boolean enableLowerCaseBases, Collection<String> excludes)
			throws IOException {
		this.k = k;
		this.kmers = new LongOpenHashSet();
		this.unmatchedExcludes = new LinkedHashSet<>(excludes);
		readKMers(files, enableLowerCaseBases, new HashSet<>(excludes));
		kmers.trim();
		filter = new BlockedBloomFilter(Math.max(1, kmers.size()), FILTER_BITS_PER_KEY);
		LongIterator it = kmers.iterator();
		while (it.hasNext()) {
			filter.putLong(it.nextLong());
		}
	}

	/**
	 * Adds the <i>k</i>-mers of the given fasta files to the set. Private, as the constructor calls it:
	 * an override would run before the subclass's own fields are set.
	 *
	 * @param files                the adapter fasta files
	 * @param enableLowerCaseBases whether lower-case bases count as bases
	 * @param excludes             the names of entries to leave out
	 * @throws IOException if a file cannot be read
	 */
	private void readKMers(Collection<File> files, boolean enableLowerCaseBases, Set<String> excludes)
			throws IOException {
		CGATLongBuffer buffer = new CGATLongBuffer(k, -1);
		AbstractFastaReader reader = new AbstractFastaReader(4096) {
			private boolean skip;

			@Override
			protected void startContig() {
				buffer.reset();
			}

			@Override
			protected void infoLine() {
				skip = false;
				if (!excludes.isEmpty()) {
					for (String name : entryNames(new String(target, 0, size, StandardCharsets.US_ASCII))) {
						if (excludes.contains(name)) {
							skip = true;
							unmatchedExcludes.remove(name);
						}
					}
				}
			}

			@Override
			protected void dataLine() {
				if (skip) {
					return;
				}
				int end = size;
				while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
					end--;
				}
				for (int i = 0; i < end; i++) {
					buffer.put(enableLowerCaseBases ? CGAT.cgatToUpperCase(target[i]) : target[i]);
					if (buffer.isFilled()) {
						kmers.add(buffer.getStandardKMer());
					}
				}
			}
		};
		for (File file : files) {
			reader.readFasta(file);
		}
	}

	/**
	 * Returns the names an entry can be switched off by: the first word of its header and, for a word
	 * with {@code |}-separated parts, its last part with and without the {@code :}-range. The constructor
	 * calls it, so an override must not rely on fields of its own class.
	 *
	 * @param header the header line, with or without its leading {@code >}
	 * @return the names
	 */
	protected List<String> entryNames(String header) {
		String word = header.trim();
		if (word.startsWith(">")) {
			word = word.substring(1);
		}
		int blank = word.indexOf(' ');
		if (blank >= 0) {
			word = word.substring(0, blank);
		}
		List<String> names = new ArrayList<>();
		names.add(word);
		int bar = word.lastIndexOf('|');
		if (bar >= 0 && bar < word.length() - 1) {
			String last = word.substring(bar + 1);
			names.add(last);
			int colon = last.indexOf(':');
			if (colon > 0) {
				names.add(last.substring(0, colon));
			}
		}
		return names;
	}

	/**
	 * Returns the names of entries to leave out that none of the files had, which is most likely a
	 * typing error.
	 *
	 * @return the names, possibly none
	 */
	public Set<String> getUnmatchedExcludes() {
		return unmatchedExcludes;
	}

	/**
	 * Returns whether the given <i>k</i>-mer is one of an adapter.
	 *
	 * @param kmer the <i>k</i>-mer in its canonical encoding, as {@link CGATLongBuffer#getStandardKMer()}
	 *             yields it
	 * @return whether it is an adapter's
	 */
	public boolean contains(long kmer) {
		return filter.containsLong(kmer) && kmers.contains(kmer);
	}

	/**
	 * Returns whether there are no adapter <i>k</i>-mers at all.
	 *
	 * @return whether the set is empty
	 */
	public boolean isEmpty() {
		return kmers.isEmpty();
	}

	/**
	 * Returns the number of distinct adapter <i>k</i>-mers.
	 *
	 * @return the number
	 */
	public int size() {
		return kmers.size();
	}

	/**
	 * Returns the <i>k</i>-mer length the set was read with.
	 *
	 * @return <i>k</i>
	 */
	public int getK() {
		return k;
	}
}
