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
package org.metagene.genestrip.match;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.atomic.AtomicReference;

import org.junit.Test;
import org.metagene.genestrip.DefaultExecutionContext;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResourceListStream;
import org.metagene.genestrip.match.FastqKMerMatcher.MatcherReadEntry;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.store.KMerStore.ValueConverter;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.ByteArrayUtil;
import org.metagene.genestrip.util.CGAT;


import static org.junit.Assert.*;

public class FastqKMerMatcherTest {
	private static final byte[] DECODE_TABLE = CGAT.newDecodeTable();
	private static final String[] TAXIDS = new String[] { "1", "2", "3" };

	private final Random random = new Random(42);

	// The KMerStore implementation the matcher is tested against (via the common KMerStore interface).
	private enum StoreType {
		RADIX
	}

	// Creates an empty KMerStore<String> sized to hold exactly the given distinct k-mers, with the
	// taxid values pre-registered.
	private KMerStore<String> newStore(StoreType type, int k, long[] distinctKmers, List<String> initialValues) {
		int radixBits = RadixKMerStore.DEFAULT_RADIX_BITS;
		int[] bucketSizes = new int[1 << radixBits];
		for (long kmer : distinctKmers) {
			bucketSizes[RadixKMerStore.radixOf(kmer, radixBits)]++;
		}
		return new RadixKMerStore<>(k, radixBits, bucketSizes, 0.0001, 0.0001, initialValues, true);
	}

	@Test
	public void testMatchRead() {
		// Exercise the matcher against every KMerStore implementation, optimized and not.
		for (StoreType type : StoreType.values()) {
			testMatchReadHelp(type, false);
			testMatchReadHelp(type, true);
		}
	}

	protected void testMatchReadHelp(StoreType type, boolean optimize) {
		int readLength = 500;
		int entries = 2000;

		// Three k-mers in the DB: CC, TT and AG which correspond to the reverse complements GG, AA, CT.
		long ccKmer = CGAT.kMerToLong(new byte[] { 'C', 'C' }, 0, 2, null);
		long ggKmer = CGAT.kMerToLong(new byte[] { 'G', 'G' }, 0, 2, null); // canonicalises to CC
		long ttKmer = CGAT.kMerToLong(new byte[] { 'T', 'T' }, 0, 2, null);
		long agKmer = CGAT.kMerToLong(new byte[] { 'A', 'G' }, 0, 2, null);

		KMerStore<String> store = newStore(type, 2, new long[] { ccKmer, ttKmer, agKmer }, Arrays.asList(TAXIDS));
		store.putLong(ccKmer, TAXIDS[0]);
		assertFalse(store.putLong(ggKmer, TAXIDS[1])); // GG is the reverse complement of CC -> duplicate
		assertTrue(store.putLong(ttKmer, TAXIDS[1]));
		store.putLong(agKmer, TAXIDS[2]);

		if (optimize) {
			store.optimize();
		}

		ExecutionContext bundle = new DefaultExecutionContext(null, 0, 1000);

		FastqKMerMatcher matcher = new MyFastqMatcher(store, readLength * 10, 1, bundle);

		MatcherReadEntry entry = new MatcherReadEntry(2000, true, 4);
		entry.readSize = readLength;

		long[] counters = new long[TAXIDS.length];
		int[] contigs = new int[TAXIDS.length];
		int[] maxContigLen = new int[TAXIDS.length];
		long[] longContigKMers = new long[TAXIDS.length];
		int longThreshold = matcher.getLongContigThreshold();
		int previousPos = 0;
		int contigLen;
		boolean[] used = new boolean[TAXIDS.length];

		for (int i = 1; i <= entries; i++) {
			// We check correctness of stats for each read separately.
			Arrays.fill(counters, 0);
			Arrays.fill(contigs, 0);
			Arrays.fill(maxContigLen, 0);
			Arrays.fill(longContigKMers, 0);
			Arrays.fill(used, false);
			int missed = 0;
			matcher.initStats();
			matcher.initUniqueCounter();
			entry.bufferPos = 0;
			// A read number of its own, as the reads of a file have: reads with a k-mer of a tax id are
			// counted once per read number.
			entry.readNo = i;
			contigLen = 0;

			int t = -1;
			int lastT = -1;
			byte[] read = entry.read;
			for (int j = 0; j < readLength; j++) {
				read[j] = DECODE_TABLE[random.nextInt(4)];
				if (j > 0) {
					lastT = t;
					if ((read[j - 1] == 'C' && read[j] == 'C') || (read[j - 1] == 'G' && read[j] == 'G')) {
						counters[0]++;
						used[0] = true;
						t = 0;
					}
					else if ((read[j - 1] == 'A' && read[j] == 'A') || (read[j - 1] == 'T' && read[j] == 'T')) {
						counters[1]++;
						used[1] = true;
						t = 1;
					}
					else if ((read[j - 1] == 'A' && read[j] == 'G') || (read[j - 1] == 'C' && read[j] == 'T')) {
						counters[2]++;
						used[2] = true;
						t = 2;
					}
					else {
						t = -1;
						missed++;
					}
					if (lastT != t && lastT != -1) {
						contigs[lastT]++;
						if (contigLen > maxContigLen[lastT]) {
							maxContigLen[lastT] = contigLen;
						}
						if (contigLen > longThreshold) {
							longContigKMers[lastT] += contigLen;
						}
						contigLen = 0;
					}
				}
				if (t != -1) {
					contigLen++;
				}
			}
			if (t != -1) {
				contigs[t]++;
				if (contigLen > maxContigLen[t]) {
					maxContigLen[t] = contigLen;
				}
				if (contigLen > longThreshold) {
					longContigKMers[t] += contigLen;
				}
			}

			/*
			ByteArrayUtil.print(entry.read, System.out);
			System.out.println();
			 */
			matcher.matchRead(entry, 0);
			/*
			System.out.write(entry.buffer, 0, entry.bufferPos);
			System.out.println();
			 */

			matcher.computeUniqueKmerCounts();
			for (int j = 0; j < TAXIDS.length; j++) {
				CountsPerTaxid stats = ((GetStats) matcher).getStats(TAXIDS[j]);
				if (!used[j]) {
					assertNull(stats);
				} else {
					assertEquals(counters[j], stats.getKMers());
					assertEquals(1, stats.getUniqueKMers());
					assertEquals(contigs[j], stats.getContigs());
					assertEquals(maxContigLen[j], stats.getMaxContigLen());
					assertEquals(longContigKMers[j], stats.getKMersInLongContigs());
					assertEquals(1, stats.getReads1KMer());
					// One read: each of its k-mers of the tax id brings the read's share of k-mers that
					// are not stored, so their mean is that share and they do not spread.
					assertEquals(((double) missed) / (readLength - 1), stats.getKMersMeanError(), 1e-12);
					assertEquals(0, stats.getKMersErrorStdDev(), 1e-6);
				}
			}
		}
	}

	// Builds the CC/TT/AG store (as in testMatchReadHelp) wrapped in a MyFastqMatcher whose bundle is
	// sized for the given number of consumer threads.
	private MyFastqMatcher newConsistencyMatcher(StoreType type, int initialReadSize, int consumers) {
		long ccKmer = CGAT.kMerToLong(new byte[] { 'C', 'C' }, 0, 2, null);
		long ggKmer = CGAT.kMerToLong(new byte[] { 'G', 'G' }, 0, 2, null); // canonicalises to CC
		long ttKmer = CGAT.kMerToLong(new byte[] { 'T', 'T' }, 0, 2, null);
		long agKmer = CGAT.kMerToLong(new byte[] { 'A', 'G' }, 0, 2, null);

		KMerStore<String> store = newStore(type, 2, new long[] { ccKmer, ttKmer, agKmer }, Arrays.asList(TAXIDS));
		store.putLong(ccKmer, TAXIDS[0]);
		store.putLong(ggKmer, TAXIDS[1]); // duplicate of CC, ignored
		store.putLong(ttKmer, TAXIDS[1]);
		store.putLong(agKmer, TAXIDS[2]);
		store.optimize();

		ExecutionContext bundle = new DefaultExecutionContext(null, consumers, 1000);
		return new MyFastqMatcher(store, initialReadSize, 1, bundle);
	}

	private static void prepareEntry(MatcherReadEntry entry, byte[] read, long readNo) {
		entry.bufferPos = 0;
		entry.usedPaths = 0;
		entry.classNode = null;
		System.arraycopy(read, 0, entry.read, 0, read.length);
		entry.readSize = read.length;
		entry.readNo = readNo;
	}

	// Verifies that matching the same reads across several consumer threads (which share the stats
	// objects) accumulates exactly the same per-tax-id statistics as processing them sequentially.
	// This guards the lock-free/per-contig-batched update path in matchRead() against lost updates.
	@Test
	public void testConcurrentMatchReadConsistency() throws InterruptedException {
		for (StoreType type : StoreType.values()) {
			checkConcurrentConsistency(type);
		}
	}

	private void checkConcurrentConsistency(StoreType type) throws InterruptedException {
		final int readLength = 200;
		final int numReads = 4000;
		final int threads = 8;

		// The same random reads feed both the sequential and the concurrent run.
		Random rnd = new Random(4242);
		byte[][] reads = new byte[numReads][readLength];
		for (int r = 0; r < numReads; r++) {
			for (int j = 0; j < readLength; j++) {
				reads[r][j] = DECODE_TABLE[rnd.nextInt(4)];
			}
		}

		// Sequential reference run (single consumer, index 0).
		MyFastqMatcher seq = newConsistencyMatcher(type, readLength * 2, 1);
		seq.initStats();
		MatcherReadEntry seqEntry = new MatcherReadEntry(readLength * 2, true, 4);
		for (int r = 0; r < numReads; r++) {
			prepareEntry(seqEntry, reads[r], r + 1);
			seq.matchRead(seqEntry, 0);
		}

		// Concurrent run: reads partitioned across threads, each with its own consumer index and entry.
		MyFastqMatcher con = newConsistencyMatcher(type, readLength * 2, threads);
		con.initStats();
		CountDownLatch start = new CountDownLatch(1);
		AtomicReference<Throwable> failure = new AtomicReference<>();
		Thread[] ts = new Thread[threads];
		for (int t = 0; t < threads; t++) {
			final int idx = t;
			ts[t] = new Thread(() -> {
				try {
					MatcherReadEntry entry = new MatcherReadEntry(readLength * 2, true, 4);
					start.await();
					for (int r = idx; r < numReads; r += threads) {
						prepareEntry(entry, reads[r], r + 1);
						con.matchRead(entry, idx);
					}
				} catch (Throwable th) {
					failure.compareAndSet(null, th);
				}
			});
			ts[t].start();
		}
		start.countDown();
		for (Thread th : ts) {
			th.join();
		}
		assertNull(failure.get());

		// Aggregate statistics are order-independent sums/maxima, so the concurrent run must match the
		// sequential one exactly.
		for (String tax : TAXIDS) {
			CountsPerTaxid s = seq.getStats(tax);
			CountsPerTaxid c = con.getStats(tax);
			assertNotNull("tax " + tax + " should be hit (" + type + ")", s);
			assertNotNull("tax " + tax + " missing in concurrent run (" + type + ")", c);
			assertEquals("kmers (" + type + ", tax " + tax + ")", s.getKMers(), c.getKMers());
			assertEquals("contigs (" + type + ", tax " + tax + ")", s.getContigs(), c.getContigs());
			assertEquals("reads1KMer (" + type + ", tax " + tax + ")", s.reads1KMer, c.reads1KMer);
			assertEquals("maxContigLen (" + type + ", tax " + tax + ")", s.getMaxContigLen(), c.getMaxContigLen());
		}
	}

	@Test
	public void testReadClassification() {
		for (StoreType type : StoreType.values()) {
			testReadClassificationHelp(type);
		}
	}

	public void testReadClassificationHelp(StoreType type) {
		ClassLoader classLoader = getClass().getClassLoader();
		File treePath = new File(classLoader.getResource("taxtree").getFile());
		TaxTree tree = new TaxTree(treePath, false);
		for (String tax : TAXIDS) {
			tree.getNodeByTaxId(tax).markRequired();
		}
		SmallTaxTree smallTree = tree.toSmallTaxTree();

		// Three k-mers in the DB: CC, CT and CG which correspond to the reverse complements GG, AG, CG.
		long ccKmer = CGAT.kMerToLong(new byte[] { 'C', 'C' }, 0, 2, null);
		long ctKmer = CGAT.kMerToLong(new byte[] { 'C', 'T' }, 0, 2, null);
		long cgKmer = CGAT.kMerToLong(new byte[] { 'C', 'G' }, 0, 2, null);

		KMerStore<String> store = newStore(type, 2, new long[] { ccKmer, ctKmer, cgKmer }, Arrays.asList(TAXIDS));
		store.putLong(ccKmer, TAXIDS[0]);
		assertTrue(store.putLong(ctKmer, TAXIDS[1]));
		store.putLong(cgKmer, TAXIDS[2]);

		Database db = new Database(store, smallTree, null);
		db.initStoreIndices();

		ExecutionContext bundle = new DefaultExecutionContext(null, 0, 1000);
		FastqKMerMatcher matcher = createMatcher2(db.convertKMerStore(), bundle, smallTree, 0);
		matcher.initStats();

		MatcherReadEntry entry = new MatcherReadEntry(10, true, 4);
		entry.readSize = 4;

		fillInRead("CCCC", entry);
		matcher.matchRead(entry, 0);
		assertEquals("1", entry.classNode.getTaxId());
		fillInRead("GAGAGA", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);
		fillInRead("CCCG", entry);
		matcher.matchRead(entry, 0);
		assertEquals("3", entry.classNode.getTaxId());
		fillInRead("AGGGG", entry);
		matcher.matchRead(entry, 0);
		assertEquals("2", entry.classNode.getTaxId());
		fillInRead("CCCCCCT", entry);
		matcher.matchRead(entry, 0);
		assertEquals("2", entry.classNode.getTaxId());

		matcher = new MyFastqMatcher2(db.convertKMerStore(), bundle, smallTree, 1);
		matcher.initStats();
		fillInRead("CTCCT", entry);
		matcher.matchRead(entry, 0);
		assertEquals("2", entry.classNode.getTaxId());
		fillInRead("CTCTCCT", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);
		fillInRead("TAGGGG", entry);
		matcher.matchRead(entry, 0);
		assertEquals("2", entry.classNode.getTaxId());
		fillInRead("TAGGGGT", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);

		// Three k-mers in the DB: CC, CT and CG which correspond to the reverse complements GG, AG, CG.
		matcher = new MyFastqMatcher2(db.convertKMerStore(), bundle, smallTree, 0.5);
		matcher.initStats();
		fillInRead("CCA", entry);
		matcher.matchRead(entry, 0);
		assertEquals("1", entry.classNode.getTaxId());
		fillInRead("CCAA", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);

		matcher = new MyFastqMatcher2(db.convertKMerStore(), bundle, smallTree, 0.1);
		matcher.initStats();
		fillInRead("CC", entry);
		matcher.matchRead(entry, 0);
		assertEquals("1", entry.classNode.getTaxId());
		fillInRead("CCA", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);
		fillInRead("CCAA", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);

		matcher = new MyFastqMatcher2(db.convertKMerStore(), bundle, smallTree, 0.99);
		matcher.initStats();
		fillInRead("TTTT", entry);
		matcher.matchRead(entry, 0);
		assertNull(entry.classNode);
		fillInRead("CTTT", entry);
		matcher.matchRead(entry, 0);
		assertEquals("2", entry.classNode.getTaxId());
	}

	// The matcher is reused for every key of a fastq map, so the totals of one run must not carry
	// over into the next: the total row's "reads bps" and "avg. read length" once did.
	@Test
	public void testAverageReadLengthOverRuns() throws IOException {
		Database db = newCCDatabase();
		FastqKMerMatcher matcher = createMatcher2(db.convertKMerStore(), new DefaultExecutionContext(null, 0, 1000),
				db.getTaxTree(), 0);

		// Two reads of length 4 that hit, one of length 8 that does not.
		MatchingResult first = matcher.runMatcher(fastq("CCCC", "CCCC", "AAAAAAAA"), null, null);
		assertEquals(3, first.getGlobalStats().getReads());
		assertEquals(16, first.getGlobalStats().getReadsBPs());
		assertEquals(16 / 3.0, first.getGlobalStats().getAverageReadLength(), 1e-9);
		assertEquals(2, first.getTaxid2Stats().get("1").getReads());
		assertEquals(4, first.getTaxid2Stats().get("1").getAverageReadLength(), 1e-9);

		// Three reads of length 6 that hit.
		MatchingResult second = matcher.runMatcher(fastq("CCCCCC", "CCCCCC", "CCCCCC"), null, null);
		assertEquals(3, second.getGlobalStats().getReads());
		assertEquals(18, second.getGlobalStats().getReadsBPs());
		assertEquals(15, second.getGlobalStats().getKMers());
		assertEquals(6, second.getGlobalStats().getAverageReadLength(), 1e-9);
		assertEquals(3, second.getTaxid2Stats().get("1").getReads());
		assertEquals(6, second.getTaxid2Stats().get("1").getAverageReadLength(), 1e-9);
	}

	// The derived columns against values computed by hand, with k = 2 and CC as the only k-mer (of tax
	// id 1) in the database.
	@Test
	public void testDerivedValues() throws IOException {
		Database db = newCCDatabase();
		// -1: no read is dropped for its errors.
		FastqKMerMatcher matcher = createMatcher2(db.convertKMerStore(), new DefaultExecutionContext(null, 0, 1000),
				db.getTaxTree(), -1);

		// A k-mer with an N is not in the database: CCNCC has four k-mers, two of them with the N, and
		// CCNNNNNNCC has nine, seven of them with an N.
		for (String[] c : new String[][] { { "CCNCC", "2", "4" }, { "CCNNNNNNCC", "7", "9" } }) {
			CountsPerTaxid counts = match(matcher, db, c[0]).get("1");
			double error = Double.parseDouble(c[1]) / Double.parseDouble(c[2]);
			assertEquals(1, counts.getReads());
			assertEquals(error, counts.getMeanError(), 1e-12);
			assertEquals(error, counts.getMeanClassError(), 1e-12);
			assertEquals(error, counts.getAccMeanError(), 1e-12);
			// Undefined for a single read.
			assertTrue(Double.isNaN(counts.getErrorStdDev()));
			assertEquals(2, counts.getContigs());
		}

		// Errors 1/2, 1/3 and 1/4, contigs of 1, 2 and 3 k-mers.
		CountsPerTaxid counts = match(matcher, db, "CCA", "CCCA", "CCCCA").get("1");
		double[] errors = { 1 / 2.0, 1 / 3.0, 1 / 4.0 };
		double mean = (errors[0] + errors[1] + errors[2]) / 3;
		double sd = Math.sqrt((Math.pow(errors[0] - mean, 2) + Math.pow(errors[1] - mean, 2)
				+ Math.pow(errors[2] - mean, 2)) / 2);
		assertEquals(3, counts.getReads());
		assertEquals(mean, counts.getMeanError(), 1e-12);
		assertEquals(sd, counts.getErrorStdDev(), 1e-12);
		assertEquals(mean, counts.getMeanClassError(), 1e-12);
		assertEquals(sd, counts.getClassErrorStdDev(), 1e-12);
		assertEquals(mean, counts.getAccMeanError(), 1e-12);
		assertEquals(sd, counts.getAccErrorStdDev(), 1e-12);
		assertEquals(sd, counts.getAccClassStdErrorDev(), 1e-12);
		assertEquals(3, counts.getContigs());
		assertEquals(6, counts.getKMers());
		assertEquals(2, counts.getAverageContigLen(), 1e-12);
		assertEquals(1, counts.getContigLenStdDev(), 1e-12);
		assertEquals(3, counts.getMaxContigLen());
		assertEquals("r2", ByteArrayUtil.toString(counts.getMaxContigDescriptor()));
		assertEquals(4, counts.getAverageReadLength(), 1e-12);
		assertEquals(1, counts.getDbKMers());
		assertEquals(1, counts.getUniqueKMers());
		assertEquals(1, counts.getCoverage(), 1e-12);
		assertEquals(1, counts.getExpectedUniqueKMers(), 1e-12);
		assertEquals(1, counts.getKMerConsistency(), 1e-12);
		assertEquals(6, counts.getNormalizedFor(CountsPerTaxid.ValueType.KMERS), 1e-12);

		// Equal values: rounding must not turn a standard deviation of zero into NaN.
		String[] same = new String[7];
		Arrays.fill(same, "CCAAAAAAAA");
		counts = match(matcher, db, same).get("1");
		assertEquals(8 / 9.0, counts.getMeanError(), 1e-12);
		assertEquals(0, counts.getErrorStdDev(), 0);
		assertEquals(0, counts.getClassErrorStdDev(), 0);
		assertEquals(0, counts.getAccErrorStdDev(), 0);
		assertEquals(0, counts.getAccClassStdErrorDev(), 0);
		assertEquals(0, counts.getContigLenStdDev(), 0);

		assertTrue(Double.isNaN(CountsPerTaxid.stdDev(0.01, 0.1 + 1e-17, 1)));
		assertTrue(Double.isNaN(CountsPerTaxid.stdDev(0, 0, 0)));
	}

	private Map<String, CountsPerTaxid> match(FastqKMerMatcher matcher, Database db, String... reads)
			throws IOException {
		MatchingResult result = matcher.runMatcher(fastq(reads), null, null);
		result.completeResults(db);
		return result.getTaxid2Stats();
	}

	// A database of k = 2 with CC as the only k-mer, stored for tax id 1.
	private Database newCCDatabase() {
		ClassLoader classLoader = getClass().getClassLoader();
		File treePath = new File(classLoader.getResource("taxtree").getFile());
		TaxTree tree = new TaxTree(treePath, false);
		for (String tax : TAXIDS) {
			tree.getNodeByTaxId(tax).markRequired();
		}
		SmallTaxTree smallTree = tree.toSmallTaxTree();
		long ccKmer = CGAT.kMerToLong(new byte[] { 'C', 'C' }, 0, 2, null);
		KMerStore<String> store = newStore(StoreType.RADIX, 2, new long[] { ccKmer }, Arrays.asList(TAXIDS));
		store.putLong(ccKmer, TAXIDS[0]);
		Database db = new Database(store, smallTree, null);
		db.initStoreIndices();
		return db;
	}

	private StreamingResourceListStream fastq(String... reads) throws IOException {
		File file = File.createTempFile("avgreadlength", ".fastq");
		file.deleteOnExit();
		try (PrintStream out = new PrintStream(file)) {
			for (int i = 0; i < reads.length; i++) {
				out.println("@r" + i + " desc");
				out.println(reads[i]);
				out.println("+");
				out.println(reads[i].replaceAll(".", "I"));
			}
		}
		return new StreamingResourceListStream(new StreamingFileResource(file, true));
	}

	private FastqKMerMatcher createMatcher2(KMerStore<SmallTaxIdNode> kmerStore, ExecutionContext bundle, SmallTaxTree tree,
											double error) {
		return new FastqKMerMatcher (kmerStore, 1024, 100, bundle, false, tree, 4, error, -1, true, 1, null);
	}

	private void fillInRead(String cgat, MatcherReadEntry entry) {
		initEntry(entry);
		for (int i = 0; i < cgat.length(); ++i) {
			entry.read[i] = (byte) cgat.charAt(i);
		}
		entry.read[cgat.length()] = 0;
		entry.readNo++;
		entry.readSize = cgat.length();
	}

	private void initEntry(MatcherReadEntry myEntry) {
		myEntry.bufferPos = 0;
		myEntry.usedPaths = 0;
		myEntry.classNode = null;
		for (int i = 0; i < myEntry.counts.length; i++) {
			myEntry.readTaxIdNode[i] = null;
			myEntry.counts[i] = 0;
		}
	}

	private interface GetStats {
		public CountsPerTaxid getStats(String taxid);
	}

	protected static class MyFastqMatcher extends FastqKMerMatcher implements GetStats {
		private final KMerStore<String> orgKmerStore;

		public MyFastqMatcher(final KMerStore<String> kmerStore, int initialReadSize, int maxQueueSize,
				ExecutionContext bundle) {
			super(kmerStore.convertValues(new ValueConverter<String, SmallTaxIdNode>() {
				@Override
				public SmallTaxIdNode convertValue(String value) {
					SmallTaxIdNode node = new SmallTaxIdNode(value, null, null);
					node.setStoreIndex(kmerStore.getIndexForValue(value));
					return node;
				}
			}), initialReadSize, maxQueueSize, bundle, false, null, 4, 0, 0, true, 1, null);
			orgKmerStore = kmerStore;
			out = System.out;
		}

		@Override
		public CountsPerTaxid getStats(String taxid) {
			return statsIndex[orgKmerStore.getIndexForValue(taxid)];
		}
	}

	protected static class MyFastqMatcher2 extends FastqKMerMatcher {
		public MyFastqMatcher2(KMerStore<SmallTaxIdNode> kmerStore, ExecutionContext bundle, SmallTaxTree tree,
				double error) {
			super(kmerStore, 1024, 100, bundle, false, tree, 4, error, -1, true, 1, null);
		}
	}
}
