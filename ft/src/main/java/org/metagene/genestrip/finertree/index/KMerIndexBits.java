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
package org.metagene.genestrip.finertree.index;

import java.io.Serializable;
import java.util.Arrays;
import java.lang.invoke.MethodHandles;
import java.lang.invoke.VarHandle;

import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * The k-mer index of FT as bit vectors instead of a Bloom filter: exact, with no false positives. Each
 * k-mer stored at a node FT refines gets a bit field of its own, one bit per child of the node and one
 * for the genomes elsewhere; the width is that of the node, so it is known from the k-mer's value index.
 * <p>
 * The bit fields lie one after the other in the order of the store positions. A bit vector over the
 * positions marks the k-mers that have one, and for each word of it, 64 positions, the offset of the
 * first bit field in it is kept. The offset of a k-mer's field is that of its word plus the widths of the
 * marked k-mers before it in the word, whose value indices the store gives by position. So the
 * positions cost two bits each, all k-mers of the store counted, and the k-mers at refined nodes the
 * width of their field.
 * <p>
 * Bits are set from several threads, atomically. The passes over the store ask in the order of the
 * positions, and the offset is then carried on from k-mer to k-mer rather than looked up, as such a pass
 * may change the value indices of the k-mers behind it.
 */
public class KMerIndexBits implements ChildIndex, Serializable {
    private static final long serialVersionUID = 1L;

    private static final int CHUNK_SHIFT = 26;
    private static final int CHUNK_MASK = (1 << CHUNK_SHIFT) - 1;
    private static final VarHandle LONGS = MethodHandles.arrayElementVarHandle(long[].class);

    // The store bits are set for, until endFill().
    private transient KMerStore<?> fillStore;
    // The entries of the store the index was made for: the bits belong to its positions.
    private final long entries;
    // The width of the bit field of a k-mer per value index: children + 1 at a refined node, else 0.
    private final int[] width;
    private final long[][] marked;
    private final long[][] wordOffset;
    private final long[][] bits;
    private final long positions;
    private final long refined;
    private final long totalBits;

    /**
     * Lays out the bit fields for the k-mers of a store.
     *
     * @param store the store, whose positions and value indices are used; it must not change while bits
     *              are set, until {@link #endFill()}
     * @param width the width of the bit field per value index: the number of children plus one for a
     *              node FT refines, nought for any other
     */
    public KMerIndexBits(KMerStore<?> store, int[] width) {
        this.fillStore = store;
        this.width = width;
        entries = store.getEntries();
        long[] max = new long[] { -1 };
        store.visit((s, kmer, index, pos) -> max[0] = Math.max(max[0], pos));
        positions = max[0] + 1;
        long words = (positions + 63) >>> 6;
        marked = chunks(words);
        wordOffset = chunks(words);
        long[] count = new long[1];
        store.visit((s, kmer, index, pos) -> {
            int w = index < width.length ? width[index] : 0;
            if (w > 0) {
                long word = pos >>> 6;
                or(marked, word, 1L << (pos & 63));
                add(wordOffset, word, w);
                count[0]++;
            }
        });
        refined = count[0];
        // The widths per word become the offsets of the words.
        long running = 0;
        for (long w = 0; w < words; w++) {
            long sum = get(wordOffset, w);
            set(wordOffset, w, running);
            running += sum;
        }
        totalBits = running;
        bits = chunks((totalBits + 63) >>> 6);
    }

    /**
     * Records that a child subtree carries the k-mer at a position, or the genomes elsewhere for the slot
     * after the children. Safe from several threads.
     *
     * @param pos  the position of the k-mer in the store
     * @param slot the slot
     * @return whether the bit was not set before
     */
    public boolean set(long pos, int slot) {
        long bit = offset(fillStore, pos) + slot;
        long mask = 1L << (bit & 63);
        long before = (long) LONGS.getAndBitwiseOr(bits[(int) ((bit >>> 6) >>> CHUNK_SHIFT)],
                (int) ((bit >>> 6) & CHUNK_MASK), mask);
        return (before & mask) == 0;
    }

    /** Ends the setting of bits: the store is no longer held. */
    public void endFill() {
        fillStore = null;
    }

    @Override
    public Pass startPass(KMerStore<?> store) {
        if (store.getEntries() != entries) {
            throw new IllegalStateException("The k-mer index bits were made for a store of " + entries
                    + " entries, not for this one of " + store.getEntries()
                    + ": they belong to the positions of another database. Delete the stored index.");
        }
        return new SequentialPass(store);
    }

    @Override
    public Pass randomAccess(KMerStore<?> store) {
        startPass(store);
        // The offset looked up for every question, without a cursor: safe from several threads.
        return (kmer, pos, slot, childStoreIndex) -> get(offset(store, pos) + slot);
    }

    @Override
    public boolean usesPositions() {
        return true;
    }

    private boolean get(long bit) {
        return (bits[(int) ((bit >>> 6) >>> CHUNK_SHIFT)][(int) ((bit >>> 6) & CHUNK_MASK)] & (1L << (bit & 63))) != 0;
    }

    // The offset of the bit field at a position, from the offset of its word and the widths of the marked
    // k-mers before it in the word.
    private long offset(KMerStore<?> store, long pos) {
        long word = pos >>> 6;
        long res = get(wordOffset, word);
        long base = word << 6;
        long before = get(marked, word) & ((1L << (pos & 63)) - 1);
        while (before != 0) {
            res += width[store.getIndexAtPosition(base + Long.numberOfTrailingZeros(before))];
            before &= before - 1;
        }
        return res;
    }

    // A pass in the order of the positions: the offset is carried on from the last k-mer asked for, the
    // widths of marked k-mers not asked for in between are looked up, and in a new word it starts anew.
    private class SequentialPass implements Pass {
        private final KMerStore<?> store;
        private long cursorPos = -1;
        private long cursorOffset;
        private int cursorWidth;

        SequentialPass(KMerStore<?> store) {
            this.store = store;
        }

        @Override
        public boolean contains(long kmer, long pos, int slot, int childStoreIndex) {
            return get(offset(pos) + slot);
        }

        // The field read word by word, visiting only the bits set.
        @Override
        public int carriers(long kmer, long pos, SmallTaxIdNode[] children, boolean[] bits, int[] setSlots) {
            int n = children.length + 1;
            Arrays.fill(bits, 0, n, false);
            long from = offset(pos);
            long to = from + n;
            int spread = 0;
            for (long w = from >>> 6; w <= (to - 1) >>> 6; w++) {
                long word = KMerIndexBits.get(KMerIndexBits.this.bits, w);
                long start = w << 6;
                if (start < from) {
                    word &= -1L << (from - start);
                }
                if (to - start < 64) {
                    word &= (1L << (to - start)) - 1;
                }
                while (word != 0) {
                    int slot = (int) (start + Long.numberOfTrailingZeros(word) - from);
                    bits[slot] = true;
                    setSlots[spread++] = slot;
                    word &= word - 1;
                }
            }
            return spread;
        }

        private long offset(long pos) {
            if (pos == cursorPos) {
                return cursorOffset;
            }
            long word = pos >>> 6;
            long res;
            if (cursorPos >= 0 && pos > cursorPos && (cursorPos >>> 6) == word) {
                res = cursorOffset + cursorWidth;
                long between = KMerIndexBits.get(marked, word) & ((1L << (pos & 63)) - 1)
                        & ~((2L << (cursorPos & 63)) - 1);
                long base = word << 6;
                while (between != 0) {
                    res += width[store.getIndexAtPosition(base + Long.numberOfTrailingZeros(between))];
                    between &= between - 1;
                }
            } else {
                res = KMerIndexBits.this.offset(store, pos);
            }
            cursorPos = pos;
            cursorOffset = res;
            cursorWidth = width[store.getIndexAtPosition(pos)];
            return res;
        }
    }

    /**
     * Returns the positions of the store.
     *
     * @return the positions
     */
    public long getPositions() {
        return positions;
    }

    /**
     * Returns the k-mers with a bit field: those at nodes FT refines.
     *
     * @return their number
     */
    public long getRefined() {
        return refined;
    }

    /**
     * Returns the bits of all bit fields together.
     *
     * @return their number
     */
    public long getFieldBits() {
        return totalBits;
    }

    /**
     * Returns the memory the index takes in bytes: the marks and offsets of the positions and the bit
     * fields.
     *
     * @return the bytes
     */
    public long getBytes() {
        return 8 * (2 * ((positions + 63) >>> 6) + ((totalBits + 63) >>> 6));
    }

    private static long[][] chunks(long n) {
        int full = (int) (n >>> CHUNK_SHIFT);
        int rest = (int) (n & CHUNK_MASK);
        long[][] res = new long[full + (rest > 0 ? 1 : 0)][];
        for (int i = 0; i < full; i++) {
            res[i] = new long[1 << CHUNK_SHIFT];
        }
        if (rest > 0) {
            res[full] = new long[rest];
        }
        return res;
    }

    private static long get(long[][] a, long i) {
        return a[(int) (i >>> CHUNK_SHIFT)][(int) (i & CHUNK_MASK)];
    }

    private static void set(long[][] a, long i, long v) {
        a[(int) (i >>> CHUNK_SHIFT)][(int) (i & CHUNK_MASK)] = v;
    }

    private static void add(long[][] a, long i, long v) {
        a[(int) (i >>> CHUNK_SHIFT)][(int) (i & CHUNK_MASK)] += v;
    }

    private static void or(long[][] a, long i, long v) {
        a[(int) (i >>> CHUNK_SHIFT)][(int) (i & CHUNK_MASK)] |= v;
    }
}
