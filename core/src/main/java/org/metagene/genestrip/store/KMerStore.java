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
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.io.Serializable;
import java.util.Iterator;

import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.io.StreamProvider;

import it.unimi.dsi.fastutil.objects.Object2LongMap;

/**
 * A store mapping k-mers (each encoded as a {@code long}) to a value of type {@code V}, keyed
 * additionally by a compact per-store value index. Implementations are filled via {@link #putLong},
 * finalized once via {@link #optimize()}, and then serve {@link #getLong} lookups.
 *
 * @param <V> the value type mapped to each k-mer
 */
public interface KMerStore<V extends Serializable> extends Serializable {
	/**
	 * Returns the k-mer length (k) of this store.
	 *
	 * @return the k-mer length
	 */
	public int getK();

	/**
	 * Returns the number of k-mer entries currently stored.
	 *
	 * @return the number of stored entries
	 */
	public long getEntries();

	/**
	 * Returns the reserved capacity of this store.
	 *
	 * @return the reserved capacity
	 */
	public long getSize();

	/**
	 * Finalizes the store for lookups (e.g. sorts the entries and rebuilds the pre-filter), enabling
	 * fast {@link #getLong} lookups and {@link #update}.
	 */
	public void optimize();

	/**
	 * Returns whether this store has been optimized for lookups.
	 *
	 * @return {@code true} if {@link #optimize()} has been called
	 */
	public boolean isOptimized();

	// --- Value <-> store-index mapping ---------------------------------------

	/**
	 * Returns the value-index capacity of this store.
	 *
	 * @return the maximum number of distinct values this store can hold (the value-index capacity).
	 *         Defined per implementation; see e.g. {@link RadixKMerStore#getMaxValues()} and
	 *         {@link RadixKMerStore#maxValuesForRadix(int)}.
	 */
	public int getMaxValues();

	/**
	 * Turns the marking of visited (i.e. matched) k-mers on or off. While it is on, every lookup that
	 * finds a k-mer records that in the store itself, so the number of distinct k-mers matched per
	 * value can be obtained afterwards from {@link #countVisitedPerValueIndex(long[])} - without the
	 * extra random memory access per matched k-mer that a separate bit vector would cost.
	 * <p>
	 * Marking mutates the store, so a store being marked must not be shared with a reader that
	 * expects it to be immutable, and {@link #clearVisitedMarks()} has to run before a new count.
	 *
	 * @param markVisited whether lookups should mark the k-mers they find
	 * @return whether marking could be enabled
	 */
	public boolean setMarkVisited(boolean markVisited);

	/**
	 * Decides each hit of a lookup through a store, before the store marks or counts it.
	 *
	 * @param <V> the value type of the store
	 */
	public interface LookupFilter<V> {
		/**
		 * Decides the hit of a k-mer.
		 *
		 * @param kmer  the k-mer, in the form it is stored in
		 * @param value the value it is stored with
		 * @return the value the lookup returns, or {@code null} for the k-mer to count as not stored
		 */
		public V accept(long kmer, V value);
	}

	/**
	 * Sets a filter that every lookup through this instance applies to a k-mer it finds, before the
	 * entry is marked or counted and before the value is returned. A k-mer the filter turns down is
	 * treated as not stored: the lookup returns {@code null}, a batched lookup leaves it out, and the
	 * entry is neither marked nor counted. Like the marking it belongs to this instance, so a converted
	 * copy of a store can filter while others do not. The default refuses, for stores that do not
	 * support it.
	 *
	 * @param filter the filter, or {@code null} for none
	 * @return whether the filter was set
	 */
	public default boolean setLookupFilter(LookupFilter<V> filter) {
		return filter == null;
	}

	/**
	 * Returns the value index a stored k-mer counts at under this instance's lookup filter (see
	 * {@link #setLookupFilter}): the index of the value the filter gives it, or {@code -1} if the filter
	 * turns it down. The counts of hits per value index of this instance ({@link #countVisitedPerValueIndex},
	 * {@link #countHitsPerValueIndex}) count a k-mer there, and so should a caller that counts hits per
	 * value index itself. Without a filter, the index it is stored with.
	 *
	 * @param kmer  the k-mer, in the form it is stored in
	 * @param index the value index it is stored with
	 * @return the value index it counts at, or {@code -1}
	 */
	public default int filteredValueIndex(long kmer, int index) {
		return index;
	}

	/**
	 * Returns whether lookups currently mark the k-mers they find.
	 *
	 * @return whether visited marking is on
	 */
	public boolean isMarkVisited();

	/**
	 * Clears the visited mark of every k-mer, so a following run counts only its own matches.
	 */
	public void clearVisitedMarks();

	/**
	 * Adds up, per value index, how many of that value's k-mers are marked as visited.
	 *
	 * @param counts the per-value-index counters to add to
	 */
	public void countVisitedPerValueIndex(long[] counts);

	/**
	 * Turns visited marking into counting, or back. While it is on, a lookup does not merely mark the
	 * k-mer it finds but increments a two-bit counter that stops at three, so that the k-mers hit
	 * exactly once and exactly twice can be told apart afterwards with
	 * {@link #countHitsPerValueIndex(long[], long[], long[])}. It only takes effect while this instance
	 * marks (see {@link #setMarkVisited(boolean)}).
	 * <p>
	 * The default refuses, for stores that have no room for a counter.
	 *
	 * @param countHits whether lookups should count rather than mark the k-mers they find
	 * @return whether the requested mode is in effect; {@code false} means the store has no room for
	 *         a counter and the caller must count by other means
	 */
	public default boolean setCountHits(boolean countHits) {
		return !countHits;
	}

	/**
	 * Returns whether lookups count rather than mark the k-mers they find.
	 *
	 * @return whether hit counting is on
	 */
	public default boolean isCountHits() {
		return false;
	}

	/**
	 * Adds up, per value index, how many of that value's k-mers were hit at least once, exactly once and
	 * exactly twice while counting was on (see {@link #setCountHits(boolean)}).
	 *
	 * @param hit   the per-value-index counters of k-mers hit at least once, to add to
	 * @param once  the per-value-index counters of k-mers hit exactly once, to add to
	 * @param twice the per-value-index counters of k-mers hit exactly twice, to add to
	 */
	public default void countHitsPerValueIndex(long[] hit, long[] once, long[] twice) {
		throw new UnsupportedOperationException("This store does not count hits.");
	}

	/**
	 * Returns the number of distinct values currently registered.
	 *
	 * @return the number of distinct values currently registered in this store.
	 */
	public int getNValues();

	/**
	 * Returns the value registered under the given store index.
	 *
	 * @param index the store index to look up
	 * @return the value registered under the given store index, or {@code null}.
	 */
	public V getValueForIndex(int index);

	/**
	 * Returns the store index of the given value.
	 *
	 * @param value the value to look up
	 * @return the store index of the given value, or {@code -1} if it is not registered.
	 */
	public int getIndexForValue(V value);

	/**
	 * Registers the value if necessary and returns its store index.
	 *
	 * @param value the value to register and/or look up
	 * @return the store index of the given value
	 */
	public int getAddValueIndex(V value);

	/**
	 * Returns an iterator over all registered values.
	 *
	 * @return an iterator over all values currently registered in this store.
	 */
	public Iterator<V> getValues();

	// --- Primary (long-keyed) access -----------------------------------------

	/**
	 * Inserts a value under the given k-mer.
	 *
	 * @param kmer  the k-mer (encoded as a {@code long}) to store the value under
	 * @param value the value to store
	 * @return {@code true} if the put succeeded, {@code false} if (probably) a value
	 *         is already stored under that k-mer.
	 */
	public boolean putLong(long kmer, V value);

	/**
	 * Looks up the value stored under the given k-mer.
	 *
	 * @param kmer     the k-mer (encoded as a {@code long}) to look up
	 * @param posStore optional single-element array; if non-{@code null}, the storage
	 *                 position of the k-mer is written to {@code posStore[0]}.
	 * @return the stored value, or {@code null} if the k-mer is not present.
	 */
	public V getLong(long kmer, long[] posStore);

	/**
	 * Returns whether the store is full.
	 *
	 * @return {@code true} if the store has reached its initialized capacity.
	 */
	public boolean isFull();

	/**
	 * Updates the value stored under the given k-mer using the given provider.
	 *
	 * @param kmer     the k-mer (encoded as a {@code long}) whose value is updated
	 * @param provider supplies the new value from the currently stored value
	 * @return {@code true} if the stored value was changed.
	 */
	public boolean update(long kmer, UpdateValueProvider<V> provider);

	/**
	 * Visits all stored entries, exposing the store index and storage position of each.
	 *
	 * @param visitor the visitor notified for each stored entry
	 */
	public void visit(IndexedKMerStoreVisitor<V> visitor);

	/**
	 * Stores the given value index for the entry at the given storage position. The position is one
	 * previously reported via {@link #getLong(long, long[])}'s {@code posStore} or
	 * {@link IndexedKMerStoreVisitor#nextValue(KMerStore, long, int, long)}.
	 *
	 * @param pos   the storage position of the entry
	 * @param index the value index to store
	 */
	public void setIndexAtPosition(long pos, int index);

	/**
	 * Returns the value index of the entry at the given storage position, as
	 * {@link #setIndexAtPosition(long, int)} takes positions. The default refuses, for stores that do not
	 * give their entries by position.
	 *
	 * @param pos the storage position of the entry
	 * @return its value index
	 */
	public default int getIndexAtPosition(long pos) {
		throw new UnsupportedOperationException("This store does not give its entries by position.");
	}

	// --- Statistics -----------------------------------------------------------

	/**
	 * Returns the number of stored k-mers per value (the {@code null} key maps to the total number of
	 * entries), computed by visiting every entry. The result is cached, so a repeated call is free; the
	 * cache is invalidated whenever k-mer values change - automatically by
	 * {@link #setIndexAtPosition(long, int)} and explicitly via {@link #invalidateNKmersPerTaxid()}
	 * after a bulk update - so a stale count is never returned. The cache is also baked into the
	 * serialized form, so a store loaded from disk returns it without revisiting every entry.
	 *
	 * @return a map from each value to its number of stored k-mers, with the {@code null} key
	 *         mapping to the total number of entries
	 */
	public Object2LongMap<V> getNKmersPerTaxid();

	/**
	 * Discards the cached per-value k-mer counts (see {@link #getNKmersPerTaxid()}), so the next call
	 * recomputes them. {@link #setIndexAtPosition(long, int)} does this on its own; call it explicitly
	 * after reassigning values through the bulk {@code update} paths.
	 */
	public void invalidateNKmersPerTaxid();

	// --- Probabilistic pre-filter ---------------------------------------------

	/**
	 * Returns the probabilistic pre-filter currently used by this store.
	 *
	 * @return the current pre-filter, or null if none is set.
	 */
	public ProbFilter getFilter();

	/**
	 * Sets the probabilistic pre-filter used by this store.
	 *
	 * @param filter the pre-filter to use, or null for none.
	 */
	public void setFilter(ProbFilter filter);

	/**
	 * Enables or disables use of the pre-filter for lookups.
	 *
	 * @param useFilter true to use the pre-filter, false to bypass it.
	 */
	public void setUseFilter(boolean useFilter);

	/**
	 * Returns whether the pre-filter is currently used for lookups.
	 *
	 * @return true if the pre-filter is used, false otherwise.
	 */
	public boolean isUseFilter();

	// --- Value conversion -----------------------------------------------------

	/**
	 * Produces a new store of the same kind whose values are derived from this store's
	 * values via the given converter. The underlying k-mer data is shared where possible.
	 *
	 * @param <W>       the value type of the produced store
	 * @param converter converts each value of this store to a value of the new store
	 * @return a new store holding the converted values
	 */
	public <W extends Serializable> KMerStore<W> convertValues(ValueConverter<V, W> converter);

	/**
	 * Serializes the given store to the given file.
	 *
	 * @param <T>      the value type of the store
	 * @param store    the store to serialize
	 * @param trieFile the file to write the store to
	 * @throws IOException if writing the file fails
	 */
	public static <T extends Serializable> void save(KMerStore<T> store, File trieFile) throws IOException {
		try (ObjectOutputStream oOut = new ObjectOutputStream(StreamProvider.getOutputStreamForFile(trieFile))) {
			oOut.writeObject(store);			
		}
	}

	/**
	 * Deserializes a store previously written by {@link #save(KMerStore, File)}.
	 *
	 * @param <T>        the value type of the store
	 * @param filterFile the file to read the store from
	 * @return the deserialized store
	 * @throws IOException            if reading the file fails
	 * @throws ClassNotFoundException if the serialized store class cannot be found
	 */
	@SuppressWarnings("unchecked")
	public static <T extends Serializable> KMerStore<T> load(File filterFile)
			throws IOException, ClassNotFoundException {
		try (ObjectInputStream oOut = new ObjectInputStream(StreamProvider.getInputStreamForFile(filterFile))) {			
			return (KMerStore<T>) oOut.readObject();
		}
	}

	/**
	 * Visitor that exposes the store index of the value, the storage position of the entry and its hit
	 * counter, see {@link KMerStore#visitHits(HitVisitor)}.
	 */
	public interface HitVisitor {
		/**
		 * Called for each stored entry during {@link KMerStore#visitHits(HitVisitor)}.
		 *
		 * @param index   the store index of the entry's value
		 * @param pos     the storage position of the entry
		 * @param counter how often the entry was hit: {@code 0..3} while hits are counted, {@code 0} or
		 *                {@code 1} while entries are only marked
		 */
		public void next(int index, long pos, int counter);
	}

	/**
	 * Visits every stored entry with its hit counter: the two-bit counter while hits are counted
	 * ({@link #setCountHits(boolean)}), the visited mark as {@code 0} or {@code 1} while entries are only
	 * marked ({@link #setMarkVisited(boolean)}). For a caller that needs the hits of a subset of the
	 * k-mers rather than their sums per value.
	 *
	 * @param visitor the visitor
	 * @throws UnsupportedOperationException if the store does not mark or count hits in its entries
	 */
	public default void visitHits(HitVisitor visitor) {
		throw new UnsupportedOperationException("This store does not keep hits in its entries.");
	}

	/**
	 * Visits the entries of a store together with their store index.
	 *
	 * @param <V> the value type
	 */
	public interface IndexedKMerStoreVisitor<V extends Serializable> {
		/**
		 * Called for each stored entry during a {@link KMerStore#visit(IndexedKMerStoreVisitor)}.
		 *
		 * @param store the store being visited
		 * @param kmer the k-mer (encoded as a {@code long}) of the entry
		 * @param index the store index of the entry's value
		 * @param pos the storage position of the entry
		 */
		public void nextValue(KMerStore<V> store, long kmer, int index, long pos);
	}

	/**
	 * Provides the new value for an {@link KMerStore#update(long, UpdateValueProvider)}.
	 *
	 * @param <V> the value type of the store being updated
	 */
	public interface UpdateValueProvider<V extends Serializable> {
		/**
		 * Returns the new value to store, derived from the currently stored value.
		 *
		 * @param oldValue the currently stored value
		 * @return the new value to store
		 */
		public V getUpdateValue(V oldValue);
	}

	/**
	 * Converts a value of type {@code V} into a value of type {@code W}, see
	 * {@link KMerStore#convertValues(ValueConverter)}.
	 *
	 * @param <V> the source value type
	 * @param <W> the target value type
	 */
	public interface ValueConverter<V, W extends Serializable> {
		/**
		 * Converts the given source value to a target value.
		 *
		 * @param value the source value to convert
		 * @return the converted target value
		 */
		public W convertValue(V value);
	}
}
