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
package org.metagene.genestrip.store;

import java.io.File;
import java.io.IOException;
import java.io.Serializable;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.store.KMerStore.IndexedKMerStoreVisitor;
import org.metagene.genestrip.store.KMerStore.UpdateValueProvider;
import org.metagene.genestrip.store.KMerStore.ValueConverter;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATRingBuffer;

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import junit.framework.TestCase;

public abstract class AbstractKMerStoreTest extends TestCase {
	private static final byte[] DECODE_TABLE = CGAT.newDecodeTable();
	protected final Random random = new Random(42);

	protected int k = 31;
	protected int testSize = 1 * 1000 * 1000;
	protected int negativeTestSize = testSize;

	/**
	 * Creates an empty store for k-mer size {@code k}, sized to hold exactly the given distinct
	 * (canonical) k-mers. Implementations that reserve capacity per radix bucket (e.g.
	 * {@link RadixKMerStore}) derive the sizing from {@code kmers}; the others only need
	 * {@code kmers.length}.
	 */
	protected abstract <V extends Serializable> KMerStore<V> createKMerStore(Class<V> clazz, int k, long[] kmers);

	// --- Shared data generation / store building ------------------------------

	// Generates nEntries random k-mers with values. When non-null, controlMap is filled with
	// (read bytes -> value) (used for the reverse-complement lookups in checkStoreContent) and
	// kmerMap with (canonical k-mer -> value) (used to size + fill the store and to verify
	// visitation). Deterministic via the seeded 'random'.
	protected void generate(int nEntries, Map<List<Byte>, Integer> controlMap, Map<Long, Integer> kmerMap) {
		byte[] read = new byte[k];
		for (int i = 0; i < nEntries; i++) {
			List<Byte> readAsList = controlMap != null ? new ArrayList<Byte>() : null;
			for (int j = 0; j < k; j++) {
				read[j] = DECODE_TABLE[random.nextInt(4)];
				if (readAsList != null) {
					readAsList.add(read[j]);
				}
			}
			int v = i % RadixKMerStore.maxValuesForRadix(RadixKMerStore.DEFAULT_RADIX_BITS);
			if (controlMap != null) {
				controlMap.put(readAsList, v);
			}
			if (kmerMap != null) {
				kmerMap.put(CGAT.kMerToLong(read, 0, k, null), v);
			}
		}
	}

	protected void fill(KMerStore<Integer> store, Map<Long, Integer> kmerMap) {
		// putLong resolves values with a lock-free read, so every value must be registered up front
		// (as the real fill does via the store's initialValues). getAddValueIndex is idempotent.
		for (Integer value : kmerMap.values()) {
			store.getAddValueIndex(value);
		}
		for (Map.Entry<Long, Integer> e : kmerMap.entrySet()) {
			store.putLong(e.getKey(), e.getValue());
		}
	}

	protected static long[] kmerArray(Map<Long, ?> kmerMap) {
		long[] kmers = new long[kmerMap.size()];
		int i = 0;
		for (long kmer : kmerMap.keySet()) {
			kmers[i++] = kmer;
		}
		return kmers;
	}

	/** Generates {@code nEntries} k-mers, creates a store sized for them, fills and optimizes it. */
	protected KMerStore<Integer> buildStore(int nEntries, Map<List<Byte>, Integer> controlMap,
			Map<Long, Integer> kmerMap) {
		generate(nEntries, controlMap, kmerMap);
		KMerStore<Integer> store = createKMerStore(Integer.class, k, kmerArray(kmerMap));
		fill(store, kmerMap);
		store.optimize();
		return store;
	}

	// --- Shared tests ---------------------------------------------------------

	// A lookup filter turns k-mers down before they are marked: they come back as not stored, and the
	// marks count only the others. Without a filter the store answers as before.
	@Test
	public void testLookupFilter() {
		Map<Long, Integer> kmerMap = new HashMap<>();
		KMerStore<Integer> store = buildStore(2000, null, kmerMap);
		// Even k-mers are turned down, those leaving 1 by 3 moved to another value of the store; the
		// counts per value index count a k-mer where the filter puts it.
		Integer moveTo = kmerMap.values().iterator().next();
		assertTrue(store.setLookupFilter((kmer, value) -> kmer % 2 == 0 ? null : kmer % 3 == 1 ? moveTo : value));
		assertTrue(store.setMarkVisited(true));
		long[] expected = new long[store.getMaxValues()];
		for (Map.Entry<Long, Integer> e : kmerMap.entrySet()) {
			long kmer = e.getKey();
			int index = store.getIndexForValue(e.getValue());
			if (kmer % 2 == 0) {
				assertNull(store.getLong(kmer, null));
				assertEquals(-1, store.filteredValueIndex(kmer, index));
			} else {
				Integer value = kmer % 3 == 1 ? moveTo : e.getValue();
				assertEquals(value, store.getLong(kmer, null));
				assertEquals(store.getIndexForValue(value), store.filteredValueIndex(kmer, index));
				expected[store.getIndexForValue(value)]++;
			}
		}
		long[] visited = new long[store.getMaxValues()];
		store.countVisitedPerValueIndex(visited);
		assertTrue(java.util.Arrays.equals(expected, visited));
		assertTrue(store.setMarkVisited(false));
		store.clearVisitedMarks();
		assertTrue(store.setLookupFilter(null));
		for (Map.Entry<Long, Integer> e : kmerMap.entrySet()) {
			assertEquals(e.getValue(), store.getLong(e.getKey(), null));
		}
	}

	/**
	 * The directory temporary files of these tests are written to, created if absent.
	 * <p>
	 * Not the bare relative {@code target}: that resolves against the working directory the tests happen
	 * to be started from, which is the module's own only when Maven starts them, and the aggregator
	 * build removes and recreates it in between. A run from elsewhere then failed here for want of a
	 * directory rather than for want of a working store.
	 *
	 * @return the directory to create temporary files in
	 * @throws IOException if the directory cannot be created
	 */
	private static Path buildDirectory() throws IOException {
		Path dir = Paths.get(System.getProperty("buildDirectory", "target"));
		Files.createDirectories(dir);
		return dir;
	}

	// Hit counting (setCountHits): every k-mer is hit 0 to 4 times, by several threads at once and in
	// random order, and the counters must come out exact - an increment lost to a race would show up
	// as a k-mer counted once instead of twice. The values must still decode correctly afterwards,
	// since the radix store keeps its counter in the entry bits above the value index.
	@Test
	public void testHitCounting() throws InterruptedException {
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(20000, null, kmerMap);
		assertTrue(store.setMarkVisited(true));
		assertTrue(store.setCountHits(true));
		assertTrue(store.isCountHits());
		store.clearVisitedMarks();

		long[] kmers = kmerArray(kmerMap);
		List<Long> hits = new ArrayList<Long>();
		for (int i = 0; i < kmers.length; i++) {
			for (int h = 0; h < i % 5; h++) {
				hits.add(kmers[i]);
			}
		}
		java.util.Collections.shuffle(hits, random);
		final int threads = 8;
		Thread[] workers = new Thread[threads];
		for (int t = 0; t < threads; t++) {
			final int offset = t;
			workers[t] = new Thread(() -> {
				for (int i = offset; i < hits.size(); i += threads) {
					store.getLong(hits.get(i), null);
				}
			});
			workers[t].start();
		}
		for (Thread worker : workers) {
			worker.join();
		}

		int max = store.getMaxValues();
		long[] hit = new long[max];
		long[] once = new long[max];
		long[] twice = new long[max];
		store.countHitsPerValueIndex(hit, once, twice);
		long[] visited = new long[max];
		store.countVisitedPerValueIndex(visited);
		for (int i = 0; i < kmers.length; i++) {
			int index = store.getIndexForValue(kmerMap.get(kmers[i]));
			int h = i % 5;
			assertEquals("hit at least once, k-mer " + i, h > 0 ? 1 : 0, hit[index]);
			assertEquals("hit exactly once, k-mer " + i, h == 1 ? 1 : 0, once[index]);
			assertEquals("hit exactly twice, k-mer " + i, h == 2 ? 1 : 0, twice[index]);
			assertEquals("visited, k-mer " + i, hit[index], visited[index]);
			assertEquals(kmerMap.get(kmers[i]), store.getLong(kmers[i], null));
		}

		store.clearVisitedMarks();
		java.util.Arrays.fill(hit, 0);
		store.countHitsPerValueIndex(hit, once, twice);
		for (long count : hit) {
			assertEquals(0, count);
		}
		assertTrue(store.setMarkVisited(false));
		assertFalse(store.isCountHits());
	}

	@Test
	public void testPutGet() {
		Map<List<Byte>, Integer> controlMap = new HashMap<List<Byte>, Integer>();
		KMerStore<Integer> store = buildStore(testSize, controlMap, new LinkedHashMap<Long, Integer>());
		checkStoreContent(store, controlMap);
	}

	@Test
	public void testVisit() {
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(testSize, null, kmerMap);
		checkVisitation(store, kmerMap);
	}

	@Test
	public void testSaveLoad() {
		Map<List<Byte>, Integer> controlMap = new HashMap<List<Byte>, Integer>();
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(testSize, controlMap, kmerMap);

		try {
			File tmpdir = Files.createTempDirectory(buildDirectory(), "serialization-test").toFile();
			tmpdir.deleteOnExit();
			File saved = new File(tmpdir, "saved_store.ser");
			saved.deleteOnExit();
			if (saved.exists()) {
				saved.delete();
			}
			KMerStore.save(store, saved);

			KMerStore<Integer> loadedStore = KMerStore.load(saved);
			checkStoreContent(loadedStore, controlMap);
			checkVisitation(loadedStore, kmerMap);
		} catch (ClassNotFoundException e) {
			throw new RuntimeException(e);
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}

	private KMerStore<Integer> saveAndLoad(KMerStore<Integer> store) throws IOException, ClassNotFoundException {
		File tmpdir = Files.createTempDirectory(buildDirectory(), "nkmers-test").toFile();
		tmpdir.deleteOnExit();
		File saved = new File(tmpdir, "store.ser");
		saved.deleteOnExit();
		KMerStore.save(store, saved);
		return KMerStore.load(saved);
	}

	@Test
	public void testNKmersPerTaxidFreshnessAndSerialization() throws IOException, ClassNotFoundException {
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(testSize, null, kmerMap);

		// Pick a stored k-mer and a different target value that also occurs in the store.
		Map.Entry<Long, Integer> first = kmerMap.entrySet().iterator().next();
		long kmer = first.getKey();
		Integer oldValue = first.getValue();
		Integer newValue = null;
		for (Integer v : kmerMap.values()) {
			if (!v.equals(oldValue)) {
				newValue = v;
				break;
			}
		}
		assertNotNull(newValue);

		long[] pos = new long[1];
		assertEquals(oldValue, store.getLong(kmer, pos));

		Object2LongMap<Integer> before = store.getNKmersPerTaxid();
		long oldCount = before.getLong(oldValue);
		long newCount = before.getLong(newValue);
		long total = before.getLong(null);
		assertTrue(oldCount > 0);

		// Mutate in place: move the k-mer from oldValue to newValue.
		store.setIndexAtPosition(pos[0], store.getAddValueIndex(newValue));

		// The in-memory (never-serialized) store recomputes on read, so the move shows immediately -
		// no stale cache even though nothing invalidated anything.
		Object2LongMap<Integer> after = store.getNKmersPerTaxid();
		assertEquals(oldCount - 1, after.getLong(oldValue));
		assertEquals(newCount + 1, after.getLong(newValue));
		assertEquals(total, after.getLong(null));

		// Serialization bakes the current (post-mutation) counts into the store.
		KMerStore<Integer> loaded = saveAndLoad(store);
		Object2LongMap<Integer> loadedCounts = loaded.getNKmersPerTaxid();
		assertEquals(oldCount - 1, loadedCounts.getLong(oldValue));
		assertEquals(newCount + 1, loadedCounts.getLong(newValue));

		// The loaded store carries a *populated* counts field. Mutate it and re-serialize WITHOUT reading
		// its counts in between (the UpdateStoreGoal load -> mutate -> save pattern): the re-loaded store
		// must show the newest counts, proving writeObject recomputes rather than persisting the stale
		// baked field.
		long[] pos2 = new long[1];
		assertEquals(newValue, loaded.getLong(kmer, pos2));
		loaded.setIndexAtPosition(pos2[0], loaded.getAddValueIndex(oldValue)); // move it back
		KMerStore<Integer> reloaded = saveAndLoad(loaded);
		Object2LongMap<Integer> reloadedCounts = reloaded.getNKmersPerTaxid();
		assertEquals(oldCount, reloadedCounts.getLong(oldValue));
		assertEquals(newCount, reloadedCounts.getLong(newValue));
	}

	@Test
	public void testUpdate() {
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(testSize, null, kmerMap);

		Map.Entry<Long, Integer> first = kmerMap.entrySet().iterator().next();
		long kmer = first.getKey();
		// Update to a different value that is already present (values 0 and 1 always are), so no new
		// value index is created even when the store is filled up to its MAX_VALUES distinct values
		// (as the store is here).
		final int newValue = first.getValue() == 0 ? 1 : 0;
		assertTrue(store.update(kmer, new UpdateValueProvider<Integer>() {
			@Override
			public Integer getUpdateValue(Integer oldValue) {
				return newValue;
			}
		}));
		assertEquals(Integer.valueOf(newValue), store.getLong(kmer, null));
	}

	@Test
	public void testConvertValues() {
		Map<Long, Integer> kmerMap = new LinkedHashMap<Long, Integer>();
		KMerStore<Integer> store = buildStore(testSize, null, kmerMap);

		KMerStore<String> converted = store.convertValues(new ValueConverter<Integer, String>() {
			@Override
			public String convertValue(Integer value) {
				return "v" + value;
			}
		});
		for (Map.Entry<Long, Integer> e : kmerMap.entrySet()) {
			assertEquals("v" + e.getValue(), converted.getLong(e.getKey(), null));
		}
	}

	// --- Shared verification helpers ------------------------------------------

	protected void checkStoreContent(KMerStore<Integer> store, Map<List<Byte>, Integer> controlMap) {
		byte[] read = new byte[store.getK()];
		CGATRingBuffer ringBuffer = new CGATRingBuffer(read.length);
		long[] pos = new long[1];
		long entries = store.getEntries();

		for (List<Byte> key : controlMap.keySet()) {
			Integer v = controlMap.get(key);
			for (int j = 0; j < read.length; j++) {
				read[j] = key.get(j);
				ringBuffer.put(read[j]);
			}

			assertEquals(v, store.getLong(CGAT.kMerToLong(read, 0, store.getK(), null), pos));
			assertTrue("hit position must be within [0, entries)", pos[0] >= 0 && pos[0] < entries);

			CGAT.reverse(read);
			for (int j = 0; j < read.length; j++) {
				ringBuffer.put(read[j]);
			}
			assertEquals(v, store.getLong(CGAT.kMerToLong(read, 0, store.getK(), null), null));
		}

		List<Byte> readAsList = new ArrayList<Byte>();
		for (int i = 1; i <= negativeTestSize; i++) {
			readAsList.clear();
			for (int j = 0; j < read.length; j++) {
				read[j] = DECODE_TABLE[random.nextInt(4)];
				readAsList.add(read[j]);
				ringBuffer.put(read[j]);
			}
			if (!controlMap.containsKey(readAsList)) {
				assertNull(store.getLong(CGAT.kMerToLong(read, 0, store.getK(), null), null));
			}

			CGAT.reverse(read);
			readAsList.clear();
			for (int j = 0; j < read.length; j++) {
				readAsList.add(read[j]);
				ringBuffer.put(read[j]);
			}
			if (!controlMap.containsKey(readAsList)) {
				assertNull(store.getLong(CGAT.kMerToLong(read, 0, store.getK(), null), null));
			}
		}
	}

	protected void checkVisitation(KMerStore<Integer> store, Map<Long, Integer> kmerMap) {
		Map<Long, Integer> remaining = new HashMap<Long, Integer>(kmerMap);
		Set<Long> positions = new HashSet<Long>();
		long entries = store.getEntries();
		store.visit(new IndexedKMerStoreVisitor<Integer>() {
			@Override
			public void nextValue(KMerStore<Integer> trie, long kmer, int index, long pos) {
				Integer value = trie.getValueForIndex(index);
				assertNotNull(value);
				assertEquals(value, remaining.remove(kmer));
				assertTrue("visit position must be unique and within [0, entries)",
						pos >= 0 && pos < entries && positions.add(pos));
			}
		});
		assertTrue(remaining.isEmpty());
		assertEquals(entries, (long) positions.size());
	}
}
