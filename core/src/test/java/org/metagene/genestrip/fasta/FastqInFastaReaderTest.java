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
package org.metagene.genestrip.fasta;

import static org.junit.Assert.assertEquals;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader.StringLong2DigitTrie;
import org.metagene.genestrip.refseq.AbstractStoreFastaReader;
import org.metagene.genestrip.refseq.StoreKMerFilter;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Checks that the fasta readers read a fastq file as one contig whose reads no k-mer spans.
 */
public class FastqInFastaReaderTest {
	private static final int K = 31;
	private static final int READ_LENGTH = 40;

	@Test
	public void testFastqEvents() throws IOException {
		List<String> events = new ArrayList<>();
		AbstractFastaReader reader = new AbstractFastaReader(4096) {
			@Override
			protected void startContig() {
				events.add("startContig");
			}

			@Override
			protected void infoLine() {
				events.add("info " + line());
			}

			@Override
			protected void startRead() {
				events.add("read " + line());
			}

			@Override
			protected void dataLine() {
				events.add("data " + line());
			}

			@Override
			protected void endContig() {
				events.add("endContig");
			}

			private String line() {
				return new String(target, 0, size, StandardCharsets.US_ASCII).trim();
			}
		};
		// The quality lines start with '@' and '>' on purpose: only the position in the record counts.
		String fastq = "@r1 first\nACGT\n+\n@III\n@r2\nGGCC\n+r2\n>III\n@r3\nTTAA\n+\nIIII\n";
		reader.readFasta(new ByteArrayInputStream(fastq.getBytes(StandardCharsets.US_ASCII)));
		assertEquals(List.of("startContig", "info @r1 first", "data ACGT", "read @r2", "data GGCC", "read @r3",
				"data TTAA", "endContig"), events);
		assertEquals(3, reader.dataLines);

		events.clear();
		String fasta = ">c1\nACGT\nAC\n>c2\nGG\n";
		reader.readFasta(new ByteArrayInputStream(fasta.getBytes(StandardCharsets.US_ASCII)));
		assertEquals(List.of("startContig", "info >c1", "data ACGT", "data AC", "endContig", "startContig",
				"info >c2", "data GG", "endContig"), events);
	}

	@Test
	public void testNoKMerSpansTwoReads() throws IOException {
		Random random = new Random(7);
		StringBuilder fastq = new StringBuilder();
		StringBuilder fasta = new StringBuilder(">one\n");
		int reads = 3;
		for (int i = 0; i < reads; i++) {
			StringBuilder read = new StringBuilder();
			for (int j = 0; j < READ_LENGTH; j++) {
				read.append("ACGT".charAt(random.nextInt(4)));
			}
			fastq.append("@r").append(i).append('\n').append(read).append("\n+\n");
			for (int j = 0; j < READ_LENGTH; j++) {
				fastq.append('I');
			}
			fastq.append('\n');
			fasta.append(read).append('\n');
		}
		// As a fastq file: the k-mers of each read on its own.
		assertEquals(reads * (READ_LENGTH - K + 1), countKMers(fastq.toString()));
		// The same bases as one fasta contig: k-mers across the reads too.
		assertEquals(reads * READ_LENGTH - K + 1, countKMers(fasta.toString()));
	}

	@Test
	public void testReadLongerThanBuffer() throws IOException {
		Random random = new Random(11);
		int length = 1000;
		StringBuilder fastq = new StringBuilder();
		for (int i = 0; i < 2; i++) {
			fastq.append("@long").append(i).append("\r\n");
			for (int j = 0; j < length; j++) {
				fastq.append("ACGT".charAt(random.nextInt(4)));
			}
			fastq.append("\r\n+\r\n");
			for (int j = 0; j < length; j++) {
				fastq.append('I');
			}
			fastq.append("\r\n");
		}
		// A line buffer of 100 bytes: the reads reach the reader in pieces, still without a k-mer lost
		// at a piece's border or formed across the two reads, and without the CRs of the CRLF lines.
		assertEquals(2 * (length - K + 1), countKMers(fastq.toString(), 100));
	}

	@Test
	public void testStoreKMerFilter() throws IOException {
		Random random = new Random(13);
		StringBuilder read = new StringBuilder();
		for (int j = 0; j < READ_LENGTH; j++) {
			read.append("ACGT".charAt(random.nextInt(4)));
		}
		List<String> events = new ArrayList<>();
		// Leaves out every second k-mer of a FASTQ file and none of a FASTA file.
		StoreKMerFilter filter = new StoreKMerFilter() {
			private boolean fastq;
			private long seen;

			@Override
			public void startFile(File file, boolean fastq) {
				this.fastq = fastq;
				seen = 0;
				events.add(fastq ? "fastq" : "fasta");
			}

			@Override
			public boolean exclude(long kmer) {
				return fastq && (seen++ % 2) == 0;
			}
		};
		AbstractStoreFastaReader reader = createCountingReader(4096);
		reader.setStoreKMerFilter(filter);
		int kmers = READ_LENGTH - K + 1;
		assertEquals(kmers / 2, read(reader, fastq(read.toString())));
		assertEquals(kmers - kmers / 2, reader.getExcludedCounter());
		assertEquals(kmers, read(reader, ">c\n" + read + "\n"));
		assertEquals(List.of("fastq", "fasta"), events);
	}

	private static String fastq(String... reads) {
		StringBuilder b = new StringBuilder();
		for (int i = 0; i < reads.length; i++) {
			b.append("@r").append(i).append('\n').append(reads[i]).append("\n+\n");
			for (int j = 0; j < reads[i].length(); j++) {
				b.append('I');
			}
			b.append('\n');
		}
		return b.toString();
	}

	private static long countKMers(String content) throws IOException {
		return countKMers(content, 4096);
	}

	private static long countKMers(String content, int bufferSize) throws IOException {
		return read(createCountingReader(bufferSize), content);
	}

	// A reader that counts the k-mers it stores in `stored'.
	private static AbstractStoreFastaReader createCountingReader(int bufferSize) {
		AbstractStoreFastaReader reader = new AbstractStoreFastaReader(bufferSize, Collections.emptySet(), null, K, -1, 1,
				false, new StringLong2DigitTrie(), false) {
			@Override
			protected boolean handleStore(long kmer) {
				stored++;
				return true;
			}
		};
		reader.ignoreAccessionMap(new TaxIdNode("1"));
		return reader;
	}

	private static long stored;

	private static long read(AbstractStoreFastaReader reader, String content) throws IOException {
		stored = 0;
		reader.readFasta(new ByteArrayInputStream(content.getBytes(StandardCharsets.US_ASCII)));
		return stored;
	}
}
