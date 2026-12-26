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

import java.io.IOException;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.io.Serializable;
import java.util.List;
import java.util.concurrent.atomic.AtomicBoolean;

import org.metagene.genestrip.probfilter.BloomFilter;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.probfilter.XORBloomFilter;

import it.unimi.dsi.fastutil.longs.LongArrays;
import it.unimi.dsi.fastutil.longs.LongComparator;

/**
 * A {@link KMerStore} that indexes the lowest {@code radixBits} bits of every k-mer through a fixed
 * radix table and stores the remaining bits of the k-mer together with its value index inside a
 * {@code long}. The radix width {@code radixBits} is configurable per store (constructor argument;
 * see {@link #DEFAULT_RADIX_BITS}).
 * <p>
 * The k-mer is the lowest {@code 2*k} bits of a {@code long} (see
 * {@link org.metagene.genestrip.util.CGAT}). It is split into:
 * <ul>
 * <li>the low {@code radixBits} bits ({@link #radixOf(long, int)}), which directly index the radix
 *     table, and</li>
 * <li>the higher bits ({@code kmer >>> radixBits}), the "remaining" bits, which are stored per
 *     radix bucket.</li>
 * </ul>
 * Using the <em>low</em> bits as the radix means all {@code radixBits} bits are significant for
 * every {@code k} (the low bits of a k-mer are always populated), so the k-mers spread across the
 * full {@code 2^radixBits} buckets independently of {@code k} — unlike a high-bits radix, whose
 * effective width would shrink with smaller {@code k}.
 * <p>
 * Each bucket is a {@code long[]} whose entries pack the remaining k-mer bits in their low
 * {@code remainingBits} bits and the value index in the high {@code 64 - remainingBits} bits
 * ({@code entry = (valueIndex << remainingBits) | remaining}). The width {@code remainingBits} is
 * derived from {@code radixBits} ({@link #remainingBitsForRadix(int)}): it is sized for the
 * worst-case {@code k} (=31), i.e. {@code 2*31 - radixBits}, so the remaining bits of every valid
 * {@code k <= 31} always fit (no per-{@code k} constructor check is needed). Because a larger
 * {@code radixBits} needs fewer remaining bits, it leaves more high bits for the value index, so the
 * number of distinct values the store can hold ({@link #getMaxValues()} /
 * {@link #maxValuesForRadix(int)}) grows with {@code radixBits}. This packing plays the role that
 * a separate value-index array would play; here it lives in the spare high bits of each k-mer entry,
 * so no such array is needed — each radix bucket holds at most {@code entries / 2^radixBits} k-mers and
 * therefore fits in a plain {@code int}-indexed {@code long[]} even for very large databases.
 * <p>
 * A lookup consults the (optional) probabilistic pre-filter first, since most k-mers of a sample are
 * in no database and the filter answers them without reading anything of the store. It then indexes
 * the radix table: a {@code null} bucket means there is no k-mer with that {@code radixBits}-bit
 * suffix, so {@link #getLong} returns {@code null}. Otherwise it binary-searches the bucket
 * (which {@link #optimize()} has sorted by the remaining bits). The hope is that confining the
 * binary search to a single small bucket — rather than searching one global array — keeps the
 * probed positions in cache and reduces the number of probes.
 * <p>
 * The per-bucket capacities are not grown dynamically; they are supplied to the constructor (the
 * caller is expected to have counted the number of distinct k-mers per radix bucket beforehand,
 * using {@link #radixOf(long, int)} with the same {@code radixBits}).
 * <p>
 * Common functionality (value &lt;-&gt; index mapping, counters, the pre-filter and statistics) is
 * inherited from {@link AbstractKMerStore}.
 *
 * @param <V> the value type mapped to each k-mer
 */
public class RadixKMerStore<V extends Serializable> extends AbstractKMerStore<V> {
	/**
	 * Minimum number of low k-mer bits used as the radix index. The lower this bound, the wider the
	 * reserved remaining-bits field (sized for the worst-case {@code k}, see
	 * {@link #remainingBitsForRadix(int)}) and hence the fewer high bits are left for the value
	 * index: at 16 bits the store supports {@code 2^18} distinct values (see
	 * {@link #maxValuesForRadix(int)}).
	 */
	public static final int MIN_RADIX_BITS = 16;
	/** Maximum number of low k-mer bits used as the radix index. */
	public static final int MAX_RADIX_BITS = 30;
	/**
	 * Default number of (low) k-mer bits used as the radix index. Deliberately kept above
	 * {@link #MIN_RADIX_BITS} so the default store retains its larger value capacity
	 * ({@code 2^19} distinct values) rather than the {@code 2^18} of the minimum width.
	 */
	public static final int DEFAULT_RADIX_BITS = 17;

	// Worst-case number of populated k-mer bits (2 * 31, since k <= 31). The remaining-bits field is
	// sized against this so it holds the remaining bits of every valid k regardless of the store's k.
	private static final int MAX_KMER_BITS = 62;
	// Cap on the value-index width so getMaxValues() stays a positive int / valid array length even
	// for the widest radix (a 30-bit index already allows > 10^9 distinct values). Also keeps the
	// 1 << valueBits below the 32-bit shift wrap-around at radixBits == MAX_RADIX_BITS.
	private static final int MAX_VALUE_INDEX_BITS = 30;

	private static final long serialVersionUID = 1L;

	// Number of low k-mer bits used as the radix index, and the corresponding mask. Configurable per
	// store; the number of buckets is 2^radixBits == radixIndex.length.
	/** Number of low k-mer bits used as the radix index. */
	private final int radixBits;
	/** Bit mask selecting the low {@code radixBits} bits used as the radix index. */
	private final int radixMask;
	// Number of low entry bits reserved for the (stored) remaining k-mer bits, and its mask. Derived
	// from radixBits (see remainingBitsForRadix); the value index occupies the entry bits above them.
	// The value index packs into those high bits via an unsigned shift, so an entry may be negative;
	// entries are never compared to the -1L "erroneous k-mer" sentinel, which lives in the full-k-mer
	// space and stays safe because a reconstructed valid k-mer occupies at most 2*k <= 62 bits.
	/** Number of low entry bits reserved for the stored remaining k-mer bits. */
	private final int remainingBits;
	/** Bit mask selecting the low {@code remainingBits} bits of an entry. */
	private final long remainingMask;

	/**
	 * The entry's top bit, reserved as the "visited" mark (see {@link #setMarkVisited(boolean)}).
	 * {@link #valueBitsForRadix(int)} keeps the value index below it for every radix width, so this
	 * bit is free in every store this class creates.
	 */
	private static final long MARK_BIT = 1L << (Long.SIZE - 1);

	/**
	 * The bit below {@link #MARK_BIT}. While hits are counted (see {@link #setCountHits(boolean)}), the
	 * two bits form a counter that stops at three: its value is {@code entry >>> COUNTER_SHIFT}. The bit
	 * is only free while no value index reaches it, see {@link #countFreeValues()}.
	 */
	private static final long COUNT_BIT = 1L << (Long.SIZE - 2);

	/** The two entry bits that form the hit counter. */
	private static final long COUNTER_BITS = MARK_BIT | COUNT_BIT;

	/** The shift that moves the hit counter to the lowest two bits. */
	private static final int COUNTER_SHIFT = Long.SIZE - 2;

	// Transient: derived from the (serialized) layout fields, so old databases - which predate these
	// fields - get them recomputed on load rather than deserializing zeros. See readObject().
	/** Mask selecting the value index once an entry has been shifted down by {@code remainingBits}. */
	private transient long valueIndexMask;
	/** Whether lookups through <em>this</em> instance mark the entries they hit; the hot-path flag. */
	private transient boolean markVisited;
	/** The filter lookups through <em>this</em> instance apply, see {@link #setLookupFilter}. */
	private transient LookupFilter<V> lookupFilter;
	/** Whether lookups through <em>this</em> instance count rather than mark, see {@link #setCountHits(boolean)}. */
	private transient boolean countHits;
	/**
	 * Whether any user of this database is marking, shared by every converted copy of the store just
	 * as the buckets are. The marks live in those shared buckets, so two matchers marking at once
	 * would mix their results; this is what lets the second one be turned away.
	 */
	private transient AtomicBoolean markClaim;

	// radixIndex[r] holds all k-mers whose low radixBits bits equal r, or null if there are none.
	/** Per-radix buckets: {@code radixIndex[r]} holds all entries whose radix is {@code r}, or null if none. */
	private final long[][] radixIndex;
	// Number of entries actually stored in each bucket (<= radixIndex[r].length).
	/** Number of entries actually stored in each bucket. */
	private final int[] bucketFill;

	// Maps (radix, localPos) to a global storage position. Allocated once (hence final). The
	// constructor seeds it with the prefix sums of the bucket capacities (valid while the store is
	// being filled), and optimize() rebuilds it from the *actual* per-bucket fills so that
	// partially filled buckets still yield a dense [0, entries) numbering. It is rebuilt in
	// optimize() rather than maintained per putLong() because incrementing the fill of bucket r
	// shifts the offset of every later bucket - O(#buckets) per inserted k-mer - whereas the
	// offsets are only ever consumed after optimize() (matching / unique-counting).
	/** Maps each radix bucket to the global storage offset of its first entry. */
	private final long[] bucketOffset;

	/**
	 * Number of low entry bits reserved for the (stored) remaining k-mer bits of a store with the
	 * given radix width. Sized for the worst-case {@code k} (=31, i.e. {@code 2*k = 62}): the
	 * remaining bits are {@code 2*k - radixBits}, maximal at {@code k = 31}, so reserving
	 * {@code 62 - radixBits} is enough for every {@code k <= 31}.
	 *
	 * @param radixBits the radix width of the store.
	 * @return the reserved remaining-bits width, {@code 62 - radixBits}.
	 */
	public static int remainingBitsForRadix(int radixBits) {
		return MAX_KMER_BITS - radixBits;
	}

	/**
	 * Maximum number of distinct values a store with the given radix width can hold. The value index
	 * occupies the entry bits above the reserved remaining bits ({@link #remainingBitsForRadix(int)}),
	 * so a wider radix leaves more bits for it and raises this cap. The width is capped at
	 * {@value #MAX_VALUE_INDEX_BITS} bits so the result stays a positive {@code int} / valid array
	 * length.
	 *
	 * @param radixBits the radix width of the store.
	 * @return {@code 2^valueBits}, where {@code valueBits = min(30, 64 - remainingBitsForRadix(radixBits))}.
	 */
	public static int maxValuesForRadix(int radixBits) {
		checkRadixBits(radixBits);
		return 1 << valueBitsForRadix(radixBits);
	}

	/**
	 * Width of the value index for the given radix width. One entry bit above the value index is
	 * permanently reserved as the {@linkplain #setMarkVisited(boolean) visited mark}, so that a mark
	 * bit exists for every configurable radix width rather than only for those whose remaining-bit
	 * count happens to leave one spare.
	 *
	 * @param radixBits the radix width of the store.
	 * @return the number of entry bits holding the value index.
	 */
	private static int valueBitsForRadix(int radixBits) {
		return Math.min(MAX_VALUE_INDEX_BITS, Long.SIZE - 1 - remainingBitsForRadix(radixBits));
	}

	private static void checkRadixBits(int radixBits) {
		if (radixBits < MIN_RADIX_BITS || radixBits > MAX_RADIX_BITS) {
			throw new IllegalArgumentException(
					"radixBits must be in [" + MIN_RADIX_BITS + ", " + MAX_RADIX_BITS + "], got " + radixBits);
		}
	}

	/**
	 * Creates a radix k-mer store with the given radix width and per-bucket capacities, using a
	 * bloom pre-filter with the given false-positive probabilities.
	 *
	 * @param k the k-mer length.
	 * @param radixBits the number of low k-mer bits used as the radix index.
	 * @param bucketSizes the capacity of each radix bucket; length must be {@code 2^radixBits}.
	 * @param entryFpp the target false-positive probability of the entry (pre-)filter.
	 * @param optimizedFpp the target false-positive probability after optimization.
	 * @param initialValues the initial list of values.
	 * @param xor true to use an XOR-based bloom filter, false to use a Murmur-based one.
	 */
	public RadixKMerStore(int k, int radixBits, int[] bucketSizes, double entryFpp, double optimizedFpp,
						  List<V> initialValues, boolean xor) {
		this(k, radixBits, bucketSizes, initialValues,
				xor ? new XORBloomFilter(entryFpp, sumBucketSizes(bucketSizes))
						: new BloomFilter(entryFpp, sumBucketSizes(bucketSizes)),
				optimizedFpp);
	}

	/**
	 * Sums the per-bucket capacities, which is the total reserved capacity of the store and hence the
	 * expected-insertion count the pre-filter must be sized for.
	 *
	 * @param bucketSizes the capacity of each radix bucket.
	 * @return the total reserved capacity across all buckets.
	 */
	private static long sumBucketSizes(int[] bucketSizes) {
		long sum = 0;
		for (int i = 0;  i < bucketSizes.length; i++) {
			sum += bucketSizes[i];
		}
		return sum;
	}

	/**
	 * Creates a radix k-mer store with the given radix width, per-bucket capacities and an explicit
	 * probabilistic pre-filter.
	 *
	 * @param k the k-mer length.
	 * @param radixBits the number of low k-mer bits used as the radix index.
	 * @param bucketSizes the capacity of each radix bucket; length must be {@code 2^radixBits}.
	 * @param initialValues the initial list of values.
	 * @param filter the probabilistic pre-filter to use (already sized for the summed bucket
	 *               capacities), or null for none.
	 * @param optimizedFpp the target false-positive probability after optimization.
	 */
	protected RadixKMerStore(int k, int radixBits, int[] bucketSizes, List<V> initialValues, ProbFilter filter,
							 double optimizedFpp) {
		// maxValuesForRadix validates radixBits (before super allocates), and its result depends on
		// radixBits: a wider radix reserves fewer remaining bits and so admits more distinct values.
		super(k, maxValuesForRadix(radixBits), initialValues, filter, optimizedFpp);
		// The reserved remaining bits are sized for the worst-case k, so 2*k - radixBits always fits;
		// no per-k fit check is needed here.
		this.remainingBits = remainingBitsForRadix(radixBits);
		this.remainingMask = (1L << remainingBits) - 1;
		initLayout();
		int radixSize = 1 << radixBits;
		if (bucketSizes.length != radixSize) {
			throw new IllegalArgumentException("bucketSizes must have length 2^radixBits = " + radixSize
					+ ", got " + bucketSizes.length);
		}
		this.radixBits = radixBits;
		this.radixMask = radixSize - 1;
		this.radixIndex = new long[radixSize][];
		this.bucketFill = new int[radixSize];
		this.bucketOffset = new long[radixSize];
		long total = 0;
		for (int r = 0; r < radixSize; r++) {
			int s = bucketSizes[r];
			if (s < 0) {
				throw new IllegalArgumentException("Negative bucket size at radix " + r);
			}
			bucketOffset[r] = total; // start of bucket r = sum of all earlier bucket capacities
			// A zero-size bucket holds no k-mers: keep its long[] null so getLong()/update() can
			// short-circuit on it (a null bucket means "no k-mer with this radix").
			radixIndex[r] = s > 0 ? new long[s] : null;
			total += s;
		}
		this.size = total;
	}

	/**
	 * Creates a store that shares the radix index of another store while converting its values.
	 *
	 * @param <W> the source store's value type.
	 * @param org the store to copy the radix structure from.
	 * @param converter the converter from the source value type to this store's value type.
	 */
	public <W extends Serializable> RadixKMerStore(RadixKMerStore<W> org, ValueConverter<W, V> converter) {
		super(org, converter);
		radixBits = org.radixBits;
		radixMask = org.radixMask;
		remainingBits = org.remainingBits;
		remainingMask = org.remainingMask;
		radixIndex = org.radixIndex;
		bucketFill = org.bucketFill;
		// The offsets depend only on the (shared) bucket capacities, so they can be shared too.
		bucketOffset = org.bucketOffset;
		initLayout();
		// The marks live in the shared buckets, so the claim on them has to be shared as well.
		markClaim = org.markClaim;
	}

	/**
	 * Returns the number of low k-mer bits this store uses as its radix index.
	 *
	 * @return the number of low k-mer bits this store uses as its radix index.
	 */
	public int getRadixBits() {
		return radixBits;
	}

	@Override
	public <W extends Serializable> KMerStore<W> convertValues(ValueConverter<V, W> converter) {
		return new RadixKMerStore<>(this, converter);
	}

	// --- Insertion / lookup ---------------------------------------------------

	/**
	 * Returns the radix bucket index of the given k-mer for a store using the given radix width.
	 *
	 * @param kmer the k-mer whose radix bucket index is computed.
	 * @param radixBits the radix width of the store.
	 * @return the radix bucket index of the given k-mer for a store using {@code radixBits} radix
	 *         bits (its low {@code radixBits} bits), in {@code [0, 2^radixBits)}. Callers that
	 *         pre-count k-mers per bucket (to size this store) must use this exact mapping with the
	 *         same {@code radixBits} the store will be created with.
	 */
	public static int radixOf(long kmer, int radixBits) {
		return (int) (kmer & ((1 << radixBits) - 1));
	}

	// The k-mer bits above the radix, i.e. what is stored (sorted) inside a bucket.
	private long remainingOf(long kmer) {
		return kmer >>> radixBits;
	}

	private long entryOf(int valueIndex, long remaining) {
		return (((long) valueIndex) << remainingBits) | remaining;
	}

	/**
	 * Initializes the fields derived from the layout. Called from every constructor and from
	 * {@link #readObject} so that a store loaded from an older database - written before these fields
	 * existed - is set up identically to a freshly built one.
	 */
	private void initLayout() {
		if (markClaim == null) {
			markClaim = new AtomicBoolean();
		}
		// Exclude the mark bit from the value index whenever the store's values provably stay below it.
		// This has to hold from construction, not just while marking is switched on: entries keep their
		// marks until cleared, buckets are shared with every converted copy of the store, and a copy
		// that decoded with a wider mask would read a mark as part of the value index.
		long safeValues = 1L << valueBitsForRadix(radixBits);
		long mask = (maxValues <= safeValues || (getNValues() > 0 && getNValues() <= safeValues))
				? safeValues - 1
				: ((long) maxValues) - 1;
		valueIndexMask = narrowForCountBit(mask);
	}

	/**
	 * Number of distinct values a store can hold without any value index reaching {@link #COUNT_BIT}.
	 * The value index starts at bit {@code remainingBits}, so the count bit is its bit
	 * {@code COUNTER_SHIFT - remainingBits}.
	 *
	 * @return the number of values that leave the count bit free
	 */
	private long countFreeValues() {
		return 1L << (COUNTER_SHIFT - remainingBits);
	}

	/**
	 * Narrows a value-index mask so that it excludes {@link #COUNT_BIT} whenever the registered values
	 * provably stay below it. This has to hold from construction on and in every converted copy, not
	 * just while hits are counted: the copies share the buckets, and a copy decoding with the wider mask
	 * would read a set count bit as part of the value index.
	 *
	 * @param mask the mask before narrowing
	 * @return the mask to decode value indices with
	 */
	private long narrowForCountBit(long mask) {
		return getNValues() <= countFreeValues() ? Math.min(mask, countFreeValues() - 1) : mask;
	}

	/**
	 * Registers a value like the superclass, and settles the value-index mask again afterwards: a value
	 * registered beyond {@link #countFreeValues()} needs the count bit for its index. Registration is
	 * single-threaded and done before any concurrent phase.
	 */
	@Override
	public int getAddValueIndex(V value) {
		int index = super.getAddValueIndex(value);
		// During the superclass constructor the layout fields are not set yet; the constructor calls
		// initLayout() itself once they are.
		if (radixIndex != null) {
			initLayout();
		}
		return index;
	}

	/**
	 * Deserializes the store and re-establishes the fields derived from its layout, which are
	 * transient and therefore absent from the stream - also for a database written before they existed.
	 *
	 * @param in the stream to read the store from
	 * @throws IOException            if reading fails
	 * @throws ClassNotFoundException if a serialized class cannot be resolved
	 */
	private void readObject(ObjectInputStream in) throws IOException, ClassNotFoundException {
		in.defaultReadObject();
		initLayout();
	}

	/**
	 * Serializes the store, clearing the visited marks first so that per-run scratch state can never
	 * reach a database file.
	 *
	 * @param out the stream to write the store to
	 * @throws IOException if writing fails
	 */
	private void writeObject(ObjectOutputStream out) throws IOException {
		// Marks are per-run scratch state living inside the entries, so they must never reach the
		// database file - a stored mark would be read back as part of a value index.
		clearVisitedMarks();
		out.defaultWriteObject();
	}

	/**
	 * Turns the "visited" marking of lookups on or off. While it is on, every lookup that finds a
	 * k-mer sets {@link #MARK_BIT} in its entry, so the distinct k-mers a run has matched can be
	 * counted afterwards with {@link #countVisitedPerValueIndex(long[])} - without the second random
	 * memory access per matched k-mer that a separate bit vector costs, because the entry's cache line
	 * has just been loaded by the lookup itself.
	 * <p>
	 * Marking mutates the store, so a store being marked must not be shared with another reader that
	 * expects it to be immutable, and {@link #clearVisitedMarks()} has to run before a new count
	 * starts. Setting a single bit needs no atomics: every writer of an entry writes the same bit and
	 * neighbouring entries are separate array elements, so no update can be lost.
	 * <p>
	 * Marking is refused (returning {@code false}) for a store whose value indices can reach into the
	 * mark bit. That cannot happen for a store this class creates, but an older database may have been
	 * written with a layout that used the bit for its value index.
	 *
	 * @param markVisited whether lookups should mark the entries they hit
	 * @return whether marking could be enabled; {@code false} means the caller must count distinct
	 *         k-mers by other means
	 */
	@Override
	public boolean setMarkVisited(boolean markVisited) {
		if (markVisited) {
			// The mark bit is only free if no value index reaches it. Stores built by this class
			// guarantee that by construction; a store loaded from a database written with the older,
			// one-bit-wider value field qualifies as long as it does not actually use that bit.
			long safeValues = 1L << valueBitsForRadix(radixBits);
			if (getNValues() > safeValues) {
				return false;
			}
			// Re-entrant for the holder: a matcher claims once per run and may start several runs.
			if (!this.markVisited && !markClaim.compareAndSet(false, true)) {
				// Someone else is already marking these buckets.
				return false;
			}
			// Values may have been registered since the layout was set up, so settle the mask again.
			valueIndexMask = narrowForCountBit(safeValues - 1);
		} else {
			if (this.markVisited) {
				markClaim.set(false);
			}
			countHits = false;
		}
		this.markVisited = markVisited;
		return true;
	}

	/**
	 * Turns marking into counting: a lookup increments a two-bit counter in the entry, formed by
	 * {@link #MARK_BIT} and {@link #COUNT_BIT}, that stops at three. Unlike setting a bit, an increment
	 * must not be lost when two threads hit the same entry at once, so it runs under the lock of the
	 * entry's radix bucket, which the store also takes when it is filled or updated; an entry never
	 * leaves its bucket. The lock is only taken while an unlocked read shows the counter below three, so
	 * each entry is locked at most three times, however often it is hit. A stale unlocked read can only
	 * show too small a value, since counters never decrease while counting runs.
	 * <p>
	 * Counting needs the count bit, which is free only while the store holds at most
	 * {@link #countFreeValues()} values, and it only takes effect while this instance marks.
	 *
	 * @param countHits whether lookups should count rather than mark
	 * @return whether the requested mode is in effect; {@code false} if counting was requested but this
	 *         instance does not mark or the store has too many values
	 */
	@Override
	public boolean setCountHits(boolean countHits) {
		if (countHits && (!markVisited || getNValues() > countFreeValues())) {
			return false;
		}
		this.countHits = countHits;
		return true;
	}

	@Override
	public boolean isCountHits() {
		return countHits;
	}

	/**
	 * Marks or counts a hit on the entry at {@code bucket[pos]}, depending on the mode; only called
	 * while this instance marks.
	 *
	 * @param bucket the entry's bucket
	 * @param pos    the entry's position in the bucket
	 * @param entry  the entry as the lookup has just read it
	 */
	private void markEntry(final long[] bucket, final int pos, final long entry) {
		if (countHits) {
			if ((entry & COUNTER_BITS) != COUNTER_BITS) {
				synchronized (bucket) {
					final long current = bucket[pos];
					final long counter = current >>> COUNTER_SHIFT;
					if (counter < 3) {
						bucket[pos] = (current & ~COUNTER_BITS) | ((counter + 1) << COUNTER_SHIFT);
					}
				}
			}
		} else {
			bucket[pos] = entry | MARK_BIT;
		}
	}

	/**
	 * Clears the "visited" mark of every entry, so that a following run counts only its own matches.
	 */
	@Override
	public boolean isMarkVisited() {
		// The shared claim, not this instance's flag: the question callers ask is whether anybody is
		// marking this database, and every converted copy writes into the same buckets.
		return markClaim.get();
	}

	@Override
	public void clearVisitedMarks() {
		// The count bit is cleared too where it is free; otherwise it belongs to the value index.
		final long clearMask = getNValues() <= countFreeValues() ? ~COUNTER_BITS : ~MARK_BIT;
		for (int r = 0; r < radixIndex.length; r++) {
			final long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			final int fill = bucketFill[r];
			for (int i = 0; i < fill; i++) {
				bucket[i] &= clearMask;
			}
		}
	}

	/**
	 * Adds up, per value index, how many of its entries were hit at least once, exactly once and exactly
	 * twice while counting was on.
	 *
	 * @param hit   the per-value-index counters of entries hit at least once; at least {@link #getMaxValues()} long
	 * @param once  the per-value-index counters of entries hit exactly once; same length
	 * @param twice the per-value-index counters of entries hit exactly twice; same length
	 */
	@Override
	public void countHitsPerValueIndex(long[] hit, long[] once, long[] twice) {
		if (getNValues() > countFreeValues()) {
			throw new IllegalStateException("This store holds too many values to count hits.");
		}
		for (int r = 0; r < radixIndex.length; r++) {
			final long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			final int fill = bucketFill[r];
			for (int i = 0; i < fill; i++) {
				final long entry = bucket[i];
				final long counter = entry >>> COUNTER_SHIFT;
				if (counter != 0) {
					int index = (int) ((entry >>> remainingBits) & valueIndexMask);
					if (lookupFilter != null
							&& (index = filteredValueIndex(((entry & remainingMask) << radixBits) | r, index)) < 0) {
						continue;
					}
					hit[index]++;
					if (counter == 1) {
						once[index]++;
					} else if (counter == 2) {
						twice[index]++;
					}
				}
			}
		}
	}

	/**
	 * Visits every entry with its two-bit hit counter while hits are counted, or with its visited mark
	 * as {@code 0} or {@code 1} otherwise.
	 *
	 * @param visitor the visitor
	 */
	@Override
	public void visitHits(HitVisitor visitor) {
		// As in countVisitedPerValueIndex(): where the count bit is free, a k-mer hit once while counting
		// has only that bit set.
		final long visitedBits = getNValues() <= countFreeValues() ? COUNTER_BITS : MARK_BIT;
		for (int r = 0; r < radixIndex.length; r++) {
			final long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			final int fill = bucketFill[r];
			final long base = bucketOffset[r];
			for (int i = 0; i < fill; i++) {
				final long entry = bucket[i];
				final int counter = countHits ? (int) (entry >>> COUNTER_SHIFT) : ((entry & visitedBits) != 0 ? 1 : 0);
				visitor.next((int) ((entry >>> remainingBits) & valueIndexMask), base + i, counter);
			}
		}
	}

	/**
	 * Adds up, per value index, how many of its entries are marked as visited, i.e. how many distinct
	 * k-mers of each value the run has matched.
	 *
	 * @param counts the per-value-index counters to add to; must be at least {@link #getMaxValues()} long
	 */
	@Override
	public void countVisitedPerValueIndex(long[] counts) {
		// A k-mer hit once while counting has only the count bit set. Where that bit is free, it is part
		// of the mark; otherwise it belongs to the value index and counting never ran.
		final long visitedBits = getNValues() <= countFreeValues() ? COUNTER_BITS : MARK_BIT;
		for (int r = 0; r < radixIndex.length; r++) {
			final long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			final int fill = bucketFill[r];
			for (int i = 0; i < fill; i++) {
				final long entry = bucket[i];
				if ((entry & visitedBits) != 0) {
					int index = (int) ((entry >>> remainingBits) & valueIndexMask);
					if (lookupFilter != null
							&& (index = filteredValueIndex(((entry & remainingMask) << radixBits) | r, index)) < 0) {
						continue;
					}
					counts[index]++;
				}
			}
		}
	}

	@Override
	public boolean putLong(long kmer, V value) {
		if (value == null) {
			throw new NullPointerException("null is not allowed as a value.");
		}
		sorted = false;
		int radix = (int) (kmer & radixMask);
		long[] bucket = radixIndex[radix];
		if (bucket == null) {
			// No capacity was reserved for this radix prefix. With exact per-bucket sizing this
			// never happens; when the sizes are an estimate (e.g. counted via a Bloom filter) a
			// k-mer may still arrive here, in which case it is dropped rather than failing.
			return false;
		}
		if (filter != null && useFilter && filter.containsLong(kmer)) {
			// Fail fast (lock-free) - (probably) already stored. Checking for sure would mean a linear
			// scan. Honouring useFilter lets a bulk loader that has pre-counted distinct k-mers turn the
			// (probabilistic) duplicate check off and fill the reserved buckets losslessly.
			return false;
		}
		if (filter != null) {
			// Atomic combined membership-check-and-insert - thread-safe via the filter's own stripe
			// locks, so no global store lock is needed to keep the filter consistent. It marks the k-mer
			// and reports whether it was new; when the filter is consulted (useFilter) a k-mer that was
			// already present is a (probable) duplicate and is dropped, which also settles the race
			// between the lock-free check above and this insert. When useFilter is off the result is
			// ignored (the filter is only populated), matching the previous behaviour.
			boolean newKmer = filter.putLong(kmer);
			if (useFilter && !newKmer) {
				return false;
			}
		}
		long remaining = remainingOf(kmer);
		// Reserve this k-mer's slot by locking on the radix bucket itself, so inserts into different
		// radix buckets run in parallel - only k-mers sharing a radix (hence the same bucket and its
		// bucketFill counter) contend. This replaces the former global lock on the whole store.
		int pos;
		synchronized (bucket) {
			int fill = bucketFill[radix];
			if (fill >= bucket.length) {
				// Reserved capacity for this radix bucket is exhausted. The per-bucket sizes can be a
				// slight under-estimate (Bloom-filter FPP variance between counting and filling), so
				// the k-mer is dropped instead of failing the whole build.
				return false;
			}
			pos = fill;
			bucketFill[radix] = fill + 1;
		}
		// Resolve the value index with a lock-free read: all values are registered up front (the store's
		// initialValues), so a value not found here is a caller error and fails fast. No global entry
		// counter is kept during the fill: the stored k-mer count is the sum of the per-radix bucketFill
		// counters, materialized into 'entries' by optimize() (see getEntries()).
		int vi = getRegisteredValueIndex(value);
		bucket[pos] = entryOf(vi, remaining);
		return true;
	}

	@Override
	public long getEntries() {
		// 'entries' is not maintained during the concurrent fill (putLong keeps only the per-radix
		// bucketFill counters); until optimize() materializes it, derive the count from those counters.
		return sorted ? entries : sumBucketFill();
	}

	private long sumBucketFill() {
		long sum = 0;
		for (int fill : bucketFill) {
			sum += fill;
		}
		return sum;
	}

	// Made final for potential (automated) inlining by JVM
	@Override
	public final V getLong(final long kmer, final long[] posStore) {
		// The filter comes first. Most k-mers a classification asks about are in no database, the
		// filter answers them, and reading the radix index before it would be work for nothing. A
		// null bucket says the same for a k-mer whose trailing bases no stored k-mer has, which a
		// filled database hardly ever sees: at a few thousand entries per bucket none of the databases
		// measured for the refinement paper has an empty one.
		if (filter != null && useFilter && !filter.containsLong(kmer)) {
			return null;
		}
		final int radix = (int) (kmer & radixMask);
		final long[] bucket = radixIndex[radix];
		if (bucket == null) {
			return null;
		}
		final long remaining = remainingOf(kmer);
		final int fill = bucketFill[radix];
		int pos = -1;
		if (sorted) {
			int lo = 0;
			int hi = fill - 1;
			while (lo <= hi) {
				final int mid = (lo + hi) >>> 1;
				final long midRem = bucket[mid] & remainingMask;
				if (midRem < remaining) {
					lo = mid + 1;
				} else if (midRem > remaining) {
					hi = mid - 1;
				} else {
					pos = mid;
					break;
				}
			}
		} else {
			for (int i = 0; i < fill; i++) {
				if ((bucket[i] & remainingMask) == remaining) {
					pos = i;
					break;
				}
			}
		}
		if (pos < 0) {
			return null;
		}
		if (posStore != null) {
			posStore[0] = bucketOffset[radix] + pos;
		}
		final long entry = bucket[pos];
		V value = indexMap[(int) ((entry >>> remainingBits) & valueIndexMask)];
		if (lookupFilter != null && (value = lookupFilter.accept(kmer, value)) == null) {
			return null;
		}
		if (markVisited) {
			// Reuses the cache line the search just loaded; see setMarkVisited(boolean).
			markEntry(bucket, pos, entry);
		}
		return value;
	}

	@Override
	public boolean setLookupFilter(LookupFilter<V> filter) {
		lookupFilter = filter;
		return true;
	}

	@Override
	public int filteredValueIndex(long kmer, int index) {
		if (lookupFilter == null) {
			return index;
		}
		V value = indexMap[index];
		V filtered = lookupFilter.accept(kmer, value);
		return filtered == null ? -1 : filtered == value ? index : getIndexForValue(filtered);
	}

	@Override
	public boolean update(long kmer, UpdateValueProvider<V> provider) {
		if (!sorted) {
			throw new IllegalStateException("Update only works when optimized.");
		}
		if (filter != null && useFilter && !filter.containsLong(kmer)) {
			return false;
		}
		int radix = (int) (kmer & radixMask);
		long[] bucket = radixIndex[radix];
		if (bucket == null) {
			return false;
		}
		long remaining = remainingOf(kmer);
		int fill = bucketFill[radix];
		int pos = -1;
		int lo = 0;
		int hi = fill - 1;
		while (lo <= hi) {
			int mid = (lo + hi) >>> 1;
			long midRem = bucket[mid] & remainingMask;
			if (midRem < remaining) {
				lo = mid + 1;
			} else if (midRem > remaining) {
				hi = mid - 1;
			} else {
				pos = mid;
				break;
			}
		}
		if (pos < 0) {
			return false;
		}
		// Lock on the bucket itself: entries only move within their bucket, so all accesses that might
		// target the same entry share the bucket lock, while updates to different buckets run in parallel.
		synchronized (bucket) {
			long entry = bucket[pos];
			int vi = (int) ((entry >>> remainingBits) & valueIndexMask);
			V oldValue = indexMap[vi];
			V newValue = provider.getUpdateValue(oldValue);
			if (newValue == null) {
				throw new NullPointerException("Null is not allowed as a value.");
			}
			if (newValue != oldValue && !newValue.equals(oldValue)) {
				// Values are all pre-registered before the update phase, so this is a lock-free read.
				int newVi = getRegisteredValueIndex(newValue);
				bucket[pos] = entryOf(newVi, entry & remainingMask);
				return true;
			}
			return false;
		}
	}

	/**
	 * Reusable scratch buffers for {@link #updateBatch(BatchBuffers, UpdateValueProvider)}.
	 * A caller (typically one per reader thread) appends up to {@code capacity} k-mers via
	 * {@link #add(long)} and then flushes the batch; reusing one instance keeps the batched update
	 * allocation-free. A {@code BatchBuffers} instance is not thread-safe and must not be shared
	 * between threads.
	 */
	public static final class BatchBuffers {
		private final long[] kmers;
		private final int[] payload;
		private final long[] remaining;
		private final long[][] buckets;
		private final int[] lo;
		private final int[] hi;
		private final int[] pos;
		private int count;

		/**
		 * Creates buffers holding up to {@code capacity} k-mers per batch.
		 *
		 * @param capacity the maximum number of k-mers accumulated before a flush is required
		 */
		public BatchBuffers(int capacity) {
			if (capacity < 1) {
				throw new IllegalArgumentException("capacity must be >= 1, got " + capacity);
			}
			kmers = new long[capacity];
			payload = new int[capacity];
			remaining = new long[capacity];
			buckets = new long[capacity][];
			lo = new int[capacity];
			hi = new int[capacity];
			pos = new int[capacity];
		}

		/**
		 * Appends a k-mer to the batch.
		 *
		 * @param kmer the k-mer to add
		 * @return {@code true} if the batch is now full and must be flushed before adding more
		 */
		public boolean add(long kmer) {
			return add(kmer, 0);
		}

		/**
		 * Appends a k-mer to the batch along with a payload that
		 * {@link #getBatch(BatchBuffers, BatchValueConsumer)} hands back with the k-mer's stored value.
		 * It lets a caller carry per-k-mer context (which is only known while reading) through to the
		 * deferred lookup. {@link #updateBatch(BatchBuffers, UpdateValueProvider)} ignores it.
		 *
		 * @param kmer    the k-mer to add
		 * @param payload the payload to associate with the k-mer
		 * @return {@code true} if the batch is now full and must be flushed before adding more
		 */
		public boolean add(long kmer, int payload) {
			kmers[count] = kmer;
			this.payload[count] = payload;
			return ++count == kmers.length;
		}

		/**
		 * Returns whether the batch currently holds no k-mers.
		 *
		 * @return {@code true} if empty
		 */
		public boolean isEmpty() {
			return count == 0;
		}
	}

	/**
	 * Batched variant of {@link #update(long, UpdateValueProvider)} that processes all
	 * k-mers accumulated in {@code b} together. It resolves the radix buckets, queries the pre-filter
	 * and runs the per-bucket binary searches in separate passes over the whole batch, so many
	 * independent cache-missing loads are in flight at the same time (memory-level parallelism)
	 * instead of one at a time as in the per-k-mer {@link #update}. For a provider that is a pure
	 * function of the stored value, the observable effect is identical to calling {@link #update} on
	 * each buffered k-mer in insertion order. The batch is emptied on return.
	 *
	 * @param b        the buffers holding the batch of k-mers to update
	 * @param provider supplies the new value from the currently stored value
	 * @return the number of k-mers whose stored value was changed
	 */
	public int updateBatch(BatchBuffers b, UpdateValueProvider<V> provider) {
		if (!sorted) {
			throw new IllegalStateException("Update only works when optimized.");
		}
		final int n = b.count;
		final long[][] buckets = b.buckets;
		final int[] pos = b.pos;

		locateBatch(b);

		// Pass 3: apply the provider and write back moved entries, locking on the bucket exactly as
		// update() does. Each entry is re-read under the lock, so duplicate k-mers within the batch
		// compose correctly.
		int moved = 0;
		for (int i = 0; i < n; i++) {
			final int p = pos[i];
			if (p < 0) {
				continue;
			}
			final long[] bucket = buckets[i];
			synchronized (bucket) {
				final long entry = bucket[p];
				final int vi = (int) ((entry >>> remainingBits) & valueIndexMask);
				final V oldValue = indexMap[vi];
				final V newValue = provider.getUpdateValue(oldValue);
				if (newValue == null) {
					throw new NullPointerException("Null is not allowed as a value.");
				}
				if (newValue != oldValue && !newValue.equals(oldValue)) {
					// Values are all pre-registered before the update phase, so this is a lock-free read.
					final int newVi = getRegisteredValueIndex(newValue);
					bucket[p] = entryOf(newVi, entry & remainingMask);
					moved++;
				}
			}
		}
		b.count = 0;
		return moved;
	}

	/**
	 * Batched variant of {@link #getLong(long, long[])} that looks up all k-mers accumulated in
	 * {@code b} together, using the same phased passes as {@link #updateBatch(BatchBuffers,
	 * UpdateValueProvider)} so that many independent cache-missing loads are in flight at the
	 * same time (memory-level parallelism). The consumer is invoked in insertion order, but only for
	 * those k-mers that are actually present in the store, and receives the payload the k-mer was
	 * added with. Hence the observable effect is identical to calling {@link #getLong(long, long[])} on
	 * each buffered k-mer in insertion order and skipping the {@code null} results. Like
	 * {@link #getLong(long, long[])} this is a read-only operation taking no locks. The batch is
	 * emptied on return.
	 *
	 * @param b        the buffers holding the batch of k-mers to look up
	 * @param consumer receives the stored value of every k-mer of the batch that is present
	 * @throws IllegalStateException if the store is not optimized yet
	 */
	public void getBatch(BatchBuffers b, BatchValueConsumer<V> consumer) {
		if (!sorted) {
			throw new IllegalStateException("Batched lookup only works when optimized.");
		}
		final int n = b.count;
		final long[] kmers = b.kmers;
		final int[] payload = b.payload;
		final long[][] buckets = b.buckets;
		final int[] pos = b.pos;

		locateBatch(b);

		for (int i = 0; i < n; i++) {
			final int p = pos[i];
			if (p < 0) {
				continue;
			}
			final long entry = buckets[i][p];
			V value = indexMap[(int) ((entry >>> remainingBits) & valueIndexMask)];
			if (lookupFilter != null && (value = lookupFilter.accept(kmers[i], value)) == null) {
				continue;
			}
			if (markVisited) {
				markEntry(buckets[i], p, entry);
			}
			consumer.accept(kmers[i], payload[i], value);
		}
		b.count = 0;
	}

	/**
	 * Batched lookup as in {@link #getBatch(BatchBuffers, BatchValueConsumer)}, but the consumer also
	 * receives each k-mer's storage position - the same value {@link #getLong(long, long[])} reports
	 * through its {@code posStore}. Callers that mark entries by position (counting distinct matched
	 * k-mers, say) need it, and it is only available while the batch's buckets are still resolved.
	 *
	 * @param b        the buffers holding the batch of k-mers to look up
	 * @param consumer receives the stored value and position of every k-mer of the batch that is present
	 * @throws IllegalStateException if the store is not optimized yet
	 */
	public void getBatch(BatchBuffers b, BatchPositionConsumer<V> consumer) {
		if (!sorted) {
			throw new IllegalStateException("Batched lookup only works when optimized.");
		}
		final int n = b.count;
		final long[] kmers = b.kmers;
		final int[] payload = b.payload;
		final long[][] buckets = b.buckets;
		final int[] pos = b.pos;

		locateBatch(b);

		for (int i = 0; i < n; i++) {
			final int p = pos[i];
			if (p < 0) {
				continue;
			}
			// The radix is recomputed rather than kept: kmers[i] is in cache here, the radix is a
			// single mask, and keeping it would grow the batch buffers by an int per entry.
			final long position = bucketOffset[(int) (kmers[i] & radixMask)] + p;
			final long entry = buckets[i][p];
			V value = indexMap[(int) ((entry >>> remainingBits) & valueIndexMask)];
			if (lookupFilter != null && (value = lookupFilter.accept(kmers[i], value)) == null) {
				continue;
			}
			if (markVisited) {
				markEntry(buckets[i], p, entry);
			}
			consumer.accept(kmers[i], payload[i], value, position);
		}
		b.count = 0;
	}

	/**
	 * Receives the result of one k-mer of a batched lookup, including its storage position.
	 *
	 * @param <V> the value type of the store
	 */
	public interface BatchPositionConsumer<V> {
		/**
		 * Accepts one k-mer of the batch that is present in the store.
		 *
		 * @param kmer     the k-mer that was looked up
		 * @param payload  the payload the k-mer was added to the batch with
		 * @param value    the value stored for the k-mer, never {@code null}
		 * @param position the k-mer's storage position, as {@link #getLong(long, long[])} reports it
		 */
		void accept(long kmer, int payload, V value, long position);
	}

	/**
	 * Locates every k-mer of the batch, leaving {@code b.pos[i]} at the entry's position within
	 * {@code b.buckets[i]} or at {@code -1} if the k-mer is absent. Shared by
	 * {@link #updateBatch(BatchBuffers, UpdateValueProvider)} and
	 * {@link #getBatch(BatchBuffers, BatchValueConsumer)}; it does not empty the batch.
	 *
	 * @param b the buffers holding the batch of k-mers to locate
	 */
	private void locateBatch(BatchBuffers b) {
		final int n = b.count;
		final long[] kmers = b.kmers;
		final long[] remaining = b.remaining;
		final long[][] buckets = b.buckets;
		final int[] lo = b.lo;
		final int[] hi = b.hi;
		final int[] pos = b.pos;

		// Pass 1: resolve each k-mer's radix bucket and pre-filter it. The radixIndex[] and bloom-filter
		// loads are independent across the batch, so they overlap in flight. pos[i] is set to -1 for
		// k-mers that are absent (null bucket or filtered out) and to -2 for the ones still to locate.
		int active = 0;
		for (int i = 0; i < n; i++) {
			final long kmer = kmers[i];
			if (filter != null && useFilter && !filter.containsLong(kmer)) {
				pos[i] = -1;
				buckets[i] = null;
				continue;
			}
			final int radix = (int) (kmer & radixMask);
			final long[] bucket = radixIndex[radix];
			if (bucket == null) {
				pos[i] = -1;
				buckets[i] = null;
				continue;
			}
			buckets[i] = bucket;
			remaining[i] = remainingOf(kmer);
			lo[i] = 0;
			hi[i] = bucketFill[radix] - 1;
			pos[i] = -2;
			active++;
		}

		// Pass 2: interleaved binary search. Each round performs at most one comparison per still-active
		// k-mer, issuing that many independent bucket loads together. A k-mer settles to its found
		// position (>= 0) or to "not found" (-1); the pass ends once none remain active.
		while (active > 0) {
			for (int i = 0; i < n; i++) {
				if (pos[i] != -2) {
					continue;
				}
				final int l = lo[i];
				final int h = hi[i];
				if (l > h) {
					pos[i] = -1;
					active--;
					continue;
				}
				final int mid = (l + h) >>> 1;
				final long midRem = buckets[i][mid] & remainingMask;
				final long rem = remaining[i];
				if (midRem < rem) {
					lo[i] = mid + 1;
				} else if (midRem > rem) {
					hi[i] = mid - 1;
				} else {
					pos[i] = mid;
					active--;
				}
			}
		}
	}

	/**
	 * Receives the stored values found by {@link #getBatch(BatchBuffers, BatchValueConsumer)}.
	 *
	 * @param <V> the store's value type
	 */
	@FunctionalInterface
	public interface BatchValueConsumer<V> {
		/**
		 * Accepts one k-mer of the batch that is present in the store.
		 *
		 * @param kmer    the k-mer that was looked up
		 * @param payload the payload the k-mer was added to the batch with
		 * @param value   the value stored for the k-mer, never {@code null}
		 */
		void accept(long kmer, int payload, V value);
	}

	@Override
	public void optimize() {
		if (sorted) {
			return;
		}
		// Orders entries by their remaining k-mer bits (the value index in the high bits is ignored);
		// the masked values are non-negative, so a signed compare is correct. Built locally (rather
		// than kept as a field) so the store stays serializable - a lambda field would not be.
		final long mask = remainingMask;
		final LongComparator remainingComparator = (a, b) -> Long.compare(a & mask, b & mask);
		for (int r = 0; r < radixIndex.length; r++) {
			long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			int fill = bucketFill[r];
			if (fill > 1) {
				LongArrays.quickSort(bucket, 0, fill, remainingComparator);
			}
		}
		sorted = true;
		// Rebuild the position offsets from the actual fills: with partially filled buckets the
		// capacity-based seed leaves gaps, so this restores a dense [0, entries) numbering. The running
		// offset ends at the total fill, which is exactly the stored k-mer count, so it also
		// materializes 'entries' (not maintained during the concurrent fill; see getEntries()).
		long offset = 0;
		for (int r = 0; r < radixIndex.length; r++) {
			bucketOffset[r] = offset;
			offset += bucketFill[r];
		}
		entries = offset;
		// Rework the bloom filter from the fill-time one into the optimized one.
		filter = createOptimizedFilter();
		if (filter != null) {
			for (int r = 0; r < radixIndex.length; r++) {
				long[] bucket = radixIndex[r];
				if (bucket == null) {
					continue;
				}
				int fill = bucketFill[r];
				for (int i = 0; i < fill; i++) {
					// Reassemble the full k-mer: remaining bits shifted back above the radix bits.
					filter.putLong(((bucket[i] & remainingMask) << radixBits) | r);
				}
			}
		}
	}

	@Override
	public void setIndexAtPosition(long pos, int index) {
		// A global storage position is bucketOffset[radix] + localPos (see getLong()/visit()); recover
		// the owning bucket and rewrite its entry, keeping the remaining k-mer bits and swapping in the
		// new value index.
		int radix = radixForPos(pos);
		long[] bucket = radixIndex[radix];
		int localPos = (int) (pos - bucketOffset[radix]);
		bucket[localPos] = entryOf(index, bucket[localPos] & remainingMask);
		// This entry's value changed, so any cached per-value k-mer counts are stale.
		invalidateNKmersPerTaxid();
	}

	@Override
	public int getIndexAtPosition(long pos) {
		int radix = radixForPos(pos);
		long entry = radixIndex[radix][(int) (pos - bucketOffset[radix])];
		return (int) ((entry >>> remainingBits) & valueIndexMask);
	}

	/**
	 * Returns the radix bucket that owns the given global storage position. {@code bucketOffset} is
	 * non-decreasing, so the owning bucket is the rightmost one whose offset does not exceed
	 * {@code pos} (empty buckets share their successor's offset and are skipped naturally).
	 *
	 * @param pos the global storage position, as reported by {@link #getLong(long, long[])} or
	 *            {@link #visit(IndexedKMerStoreVisitor)}
	 * @return the radix of the bucket containing {@code pos}
	 */
	private int radixForPos(long pos) {
		int lo = 0;
		int hi = bucketOffset.length - 1;
		int radix = 0;
		while (lo <= hi) {
			int mid = (lo + hi) >>> 1;
			if (bucketOffset[mid] <= pos) {
				radix = mid;
				lo = mid + 1;
			} else {
				hi = mid - 1;
			}
		}
		return radix;
	}

	@Override
	public void visit(IndexedKMerStoreVisitor<V> visitor) {
		for (int r = 0; r < radixIndex.length; r++) {
			long[] bucket = radixIndex[r];
			if (bucket == null) {
				continue;
			}
			int fill = bucketFill[r];
			long base = bucketOffset[r];
			for (int i = 0; i < fill; i++) {
				long entry = bucket[i];
				// Reassemble the full k-mer: remaining bits shifted back above the radix bits.
				long kmer = ((entry & remainingMask) << radixBits) | r;
				visitor.nextValue(this, kmer, (int) ((entry >>> remainingBits) & valueIndexMask), base + i);
			}
		}
	}
}
