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
package org.metagene.genestrip.gdist.store;

import java.io.Serializable;
import java.util.HashMap;
import java.util.Map;

import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * For every k-mer of a database's store, by its store index, the part of its genome it lies in: one
 * byte per stored k-mer, {@link #NONE} if it has no position (it is not stored at or below a node the
 * genome distribution is measured at, see {@link #anchor}, or not in the genome laid out for that node),
 * {@code 1..bins} for part {@code 0..bins-1},
 * and {@link #AMBIGUOUS} if it lies in more than one part of its genome.
 * <p>
 * The bytes are held in buckets of {@code 2^27}, since a store can hold more k-mers than an array has
 * room for.
 */
public class GDistPositions implements Serializable {
    private static final long serialVersionUID = 1L;

    /** The value of a k-mer without a position. */
    public static final int NONE = 0;
    /** The value of a k-mer that lies in more than one part of its genome. */
    public static final int AMBIGUOUS = 255;
    /** The largest number of parts a byte can hold besides {@link #NONE} and {@link #AMBIGUOUS}. */
    public static final int MAX_BINS = 254;

    private static final int SHIFT = 27;
    private static final int BUCKET_SIZE = 1 << SHIFT;
    private static final int MASK = BUCKET_SIZE - 1;
    private static final int LOCKS = 1024;

    private final int bins;
    private final long entries;
    private final byte[][] buckets;
    // Only needed while positions are added, by several fasta readers at once.
    private transient Object[] locks;

    /**
     * Creates positions without any position set.
     *
     * @param bins    the number of parts a genome is divided into, at most {@link #MAX_BINS}
     * @param entries the number of k-mers of the store, i.e. the largest store index plus one
     */
    public GDistPositions(int bins, long entries) {
        if (bins < 1 || bins > MAX_BINS) {
            throw new IllegalArgumentException("Number of parts must be between 1 and " + MAX_BINS + ": " + bins);
        }
        this.bins = bins;
        this.entries = entries;
        int count = (int) ((entries + BUCKET_SIZE - 1) >>> SHIFT);
        buckets = new byte[count][];
        for (int i = 0; i < count; i++) {
            long rest = entries - ((long) i << SHIFT);
            buckets[i] = new byte[(int) Math.min(BUCKET_SIZE, rest)];
        }
    }

    /**
     * Returns the number of parts a genome is divided into.
     *
     * @return the number of parts
     */
    public int getBins() {
        return bins;
    }

    /**
     * Returns the number of k-mers these positions are for.
     *
     * @return the number of k-mers of the store
     */
    public long getEntries() {
        return entries;
    }

    /**
     * Returns the value for the k-mer at the given store index.
     *
     * @param storeIndex the store index of the k-mer
     * @return {@link #NONE}, {@code 1..bins} for part {@code 0..bins-1}, or {@link #AMBIGUOUS}
     */
    public int get(long storeIndex) {
        return buckets[(int) (storeIndex >>> SHIFT)][(int) (storeIndex & MASK)] & 0xff;
    }

    /**
     * Records that the k-mer at the given store index lies in the given part of its genome. A k-mer
     * recorded for another part before becomes {@link #AMBIGUOUS}. Safe to call from several threads.
     *
     * @param storeIndex the store index of the k-mer
     * @param bin        the part of the genome, {@code 0..bins-1}
     */
    public void add(long storeIndex, int bin) {
        byte value = (byte) (bin + 1);
        byte[] bucket = buckets[(int) (storeIndex >>> SHIFT)];
        int i = (int) (storeIndex & MASK);
        synchronized (lock(storeIndex)) {
            byte old = bucket[i];
            if (old == NONE) {
                bucket[i] = value;
            } else if (old != value) {
                bucket[i] = (byte) AMBIGUOUS;
            }
        }
    }

    private Object lock(long storeIndex) {
        Object[] l = locks;
        if (l == null) {
            synchronized (this) {
                if (locks == null) {
                    Object[] created = new Object[LOCKS];
                    for (int i = 0; i < LOCKS; i++) {
                        created[i] = new Object();
                    }
                    locks = created;
                }
                l = locks;
            }
        }
        return l[(int) (storeIndex & (LOCKS - 1))];
    }

    /**
     * Returns the part of a genome of the given length that the given position lies in.
     *
     * @param position the position, {@code 0..length-1}
     * @param length   the length of the genome
     * @param bins     the number of parts
     * @return the part, {@code 0..bins-1}
     */
    public static int bin(long position, long length, int bins) {
        int bin = (int) (position * bins / length);
        return Math.max(0, Math.min(bins - 1, bin));
    }

    /**
     * Returns the node a node's k-mers are measured at: its ancestor of the given rank, the node itself
     * if it has that rank, or, for a data or genome node without one, the node itself.
     *
     * @param node the node
     * @param rank the rank the genome distribution is measured at
     * @return the node, or {@code null} if the node is above the rank or beside it
     */
    public static SmallTaxTree.SmallTaxIdNode anchor(SmallTaxTree.SmallTaxIdNode node, Rank rank) {
        for (SmallTaxTree.SmallTaxIdNode n = node; n != null; n = n.getParent()) {
            if (n.getRankOrdinal() == rank.ordinal()) {
                return n;
            }
        }
        int r = node.getRankOrdinal();
        return r == Rank.DATA.ordinal() || r == Rank.GENOME.ordinal() ? node : null;
    }

    /**
     * Counts, in one pass over the store, the k-mers with a part per node they are measured at (see
     * {@link #anchor}) and part. A read counts in the part of one of its k-mers there, so these counts
     * are what the node's histogram should follow if the reads come evenly from the whole genome.
     *
     * @param store the store these positions are for
     * @param rank  the rank the genome distribution is measured at
     * @return per tax id of such a node, the k-mers per part
     */
    public Map<String, long[]> countKMersPerPart(KMerStore<SmallTaxTree.SmallTaxIdNode> store, Rank rank) {
        if (store.getEntries() != entries) {
            throw new IllegalStateException("The positions are for " + entries + " k-mers, the store has "
                    + store.getEntries() + ".");
        }
        long[][] perIndex = new long[store.getNValues()][];
        store.visit((s, kmer, index, pos) -> {
            int value = get(pos);
            if (value != NONE && value != AMBIGUOUS) {
                long[] counts = perIndex[index];
                if (counts == null) {
                    counts = perIndex[index] = new long[bins];
                }
                counts[value - 1]++;
            }
        });
        Map<String, long[]> res = new HashMap<>();
        for (int i = 0; i < perIndex.length; i++) {
            SmallTaxTree.SmallTaxIdNode node = perIndex[i] == null ? null : store.getValueForIndex(i);
            SmallTaxTree.SmallTaxIdNode at = node == null ? null : anchor(node, rank);
            if (at != null) {
                long[] counts = res.computeIfAbsent(at.getTaxId(), t -> new long[bins]);
                for (int b = 0; b < bins; b++) {
                    counts[b] += perIndex[i][b];
                }
            }
        }
        return res;
    }

    /**
     * Counts the k-mers with a position and the ambiguous ones, for logging.
     *
     * @return the number of k-mers with a part and the number of ambiguous k-mers
     */
    public long[] count() {
        long withPart = 0;
        long ambiguous = 0;
        for (byte[] bucket : buckets) {
            for (byte b : bucket) {
                int v = b & 0xff;
                if (v == AMBIGUOUS) {
                    ambiguous++;
                } else if (v != NONE) {
                    withPart++;
                }
            }
        }
        return new long[] { withPart, ambiguous };
    }
}
