/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu.match;

import java.util.Collection;
import java.util.IdentityHashMap;
import java.util.Map;

import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import it.unimi.dsi.fastutil.longs.Long2IntMap;
import it.unimi.dsi.fastutil.longs.Long2IntOpenHashMap;
import it.unimi.dsi.fastutil.longs.Long2ObjectOpenHashMap;

/**
 * The carriers of the k-mers of held-out genomes, as far as it takes to place a k-mer without some of
 * them: per such k-mer, the lowest common ancestor of its carriers that are not held out, whether one of
 * these was entered, and which held-out genomes carry it. A carrier is placed as the update places a
 * genome: at its genome or data node where it was entered, at the lowest node of the database's tree
 * above its taxon otherwise.
 * <p>
 * Without some genomes a k-mer lies at the lowest common ancestor of the other carriers, or nowhere if
 * none of them was entered, since only an entered genome brings a k-mer into the database.
 * {@link #filter(Collection)} gives the lookup filter that matches a database as if it had been built
 * so.
 * <p>
 * A k-mer takes one {@code int} in a hash map: the position of the ancestor plus one in the lowest 24
 * bits (zero for none), the entered bit above, and the first held-out carrier plus one in the top 7 bits
 * (zero for none). Further held-out carriers, which only k-mers shared between held-out genomes have,
 * and held-out genomes from the 128th on, are kept in a second map. Filled from several threads,
 * by {@link #add}, once every k-mer has been {@linkplain #register registered}.
 */
public class HoldOutCarriers {
    private static final int POS_BITS = 24;
    private static final int POS_MASK = (1 << POS_BITS) - 1;
    private static final int ENTERED = 1 << POS_BITS;
    private static final int HELD_SHIFT = POS_BITS + 1;
    // The held-out genomes the top bits can name; the others go to the second map.
    private static final int HELD_IN_BITS = (1 << (32 - HELD_SHIFT)) - 1;
    private static final int LOCKS = 1 << 10;

    private final SmallTaxIdNode[] nodeByPos;
    private final SmallTaxIdNode[] heldOut;
    private final Map<SmallTaxIdNode, Integer> heldIndex;
    private final Long2IntOpenHashMap packed;
    private final Long2ObjectOpenHashMap<int[]> moreHeld;
    private final Object[] locks;

    /**
     * Creates empty carriers.
     *
     * @param nodeByPos the nodes of the database's tree by position
     * @param heldOut   the nodes of the held-out genomes
     */
    public HoldOutCarriers(SmallTaxIdNode[] nodeByPos, Collection<SmallTaxIdNode> heldOut) {
        if (nodeByPos.length >= POS_MASK) {
            throw new IllegalArgumentException("A tree of " + nodeByPos.length + " nodes is too large.");
        }
        this.nodeByPos = nodeByPos;
        this.heldOut = heldOut.toArray(new SmallTaxIdNode[0]);
        heldIndex = new IdentityHashMap<>();
        for (int i = 0; i < this.heldOut.length; i++) {
            heldIndex.put(this.heldOut[i], i);
        }
        packed = new Long2IntOpenHashMap();
        moreHeld = new Long2ObjectOpenHashMap<>();
        locks = new Object[LOCKS];
        for (int i = 0; i < LOCKS; i++) {
            locks[i] = new Object();
        }
    }

    /**
     * Registers a k-mer of a held-out genome, before carriers are added. Not thread-safe.
     *
     * @param kmer the k-mer
     */
    public void register(long kmer) {
        packed.putIfAbsent(kmer, 0);
    }

    /**
     * Returns whether a k-mer is one of a held-out genome.
     *
     * @param kmer the k-mer
     * @return whether it was registered
     */
    public boolean isRegistered(long kmer) {
        return packed.containsKey(kmer);
    }

    /**
     * Returns the k-mers of held-out genomes.
     *
     * @return the registered k-mers
     */
    public long[] kmers() {
        return packed.keySet().toLongArray();
    }

    /**
     * Returns the number of k-mers of held-out genomes.
     *
     * @return the k-mers
     */
    public int size() {
        return packed.size();
    }

    /**
     * Adds a carrier of a registered k-mer. Thread-safe.
     *
     * @param kmer    the k-mer
     * @param carrier the node the carrier sits at
     */
    public void add(long kmer, SmallTaxIdNode carrier) {
        Integer held = heldIndex.get(carrier);
        synchronized (locks[(int) (kmer ^ (kmer >>> 32)) & (LOCKS - 1)]) {
            int v = packed.get(kmer);
            if (held != null) {
                int first = (v >>> HELD_SHIFT) - 1;
                if (first < 0 && held < HELD_IN_BITS) {
                    packed.put(kmer, v | ((held + 1) << HELD_SHIFT));
                } else if (first != held) {
                    synchronized (moreHeld) {
                        int[] more = moreHeld.get(kmer);
                        if (more == null) {
                            moreHeld.put(kmer, new int[] { held });
                        } else if (!contains(more, held)) {
                            int[] grown = java.util.Arrays.copyOf(more, more.length + 1);
                            grown[more.length] = held;
                            moreHeld.put(kmer, grown);
                        }
                    }
                }
            } else {
                int pos = (v & POS_MASK) - 1;
                SmallTaxIdNode lca = pos < 0 ? carrier : lowestCommonAncestor(nodeByPos[pos], carrier);
                int entered = (v & ENTERED) != 0 || isEntered(carrier) ? ENTERED : 0;
                packed.put(kmer, (v & ~(POS_MASK | ENTERED)) | entered | (lca == null ? 0 : lca.getPosition() + 1));
            }
        }
    }

    private static boolean contains(int[] a, int x) {
        for (int y : a) {
            if (y == x) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns the node a k-mer lies at without the given held-out genomes: the lowest common ancestor of
     * its other carriers, or {@code null} if none of them is an entered genome.
     *
     * @param kmer    a registered k-mer
     * @param without the held-out genomes to leave out, by their index in the held-out genomes
     * @return the node, or {@code null}
     */
    public SmallTaxIdNode placeWithout(long kmer, boolean[] without) {
        int v = packed.get(kmer);
        int pos = (v & POS_MASK) - 1;
        SmallTaxIdNode lca = pos < 0 ? null : nodeByPos[pos];
        boolean entered = (v & ENTERED) != 0;
        int first = (v >>> HELD_SHIFT) - 1;
        if (first >= 0 && (without == null || !without[first])) {
            lca = lca == null ? heldOut[first] : lowestCommonAncestor(lca, heldOut[first]);
            entered |= isEntered(heldOut[first]);
        }
        int[] more = moreHeld.get(kmer);
        if (more != null) {
            for (int h : more) {
                if (without == null || !without[h]) {
                    lca = lca == null ? heldOut[h] : lowestCommonAncestor(lca, heldOut[h]);
                    entered |= isEntered(heldOut[h]);
                }
            }
        }
        return entered ? lca : null;
    }

    /**
     * Returns the lookup filter that matches the database as if it had been built without the given
     * genomes, which must be among the held-out ones: a hit on a k-mer one of them carries counts where
     * the k-mer would lie then, or not at all. The new places are worked out here, once.
     *
     * @param genomes the nodes of the genomes taken out
     * @return the filter
     */
    public KMerStore.LookupFilter<SmallTaxIdNode> filter(Collection<SmallTaxIdNode> genomes) {
        boolean[] without = new boolean[heldOut.length];
        for (SmallTaxIdNode g : genomes) {
            Integer i = heldIndex.get(g);
            if (i == null) {
                throw new IllegalArgumentException("Not a held-out genome: " + g.getTaxId());
            }
            without[i] = true;
        }
        Long2ObjectOpenHashMap<SmallTaxIdNode> moved = new Long2ObjectOpenHashMap<>();
        for (Long2IntMap.Entry e : packed.long2IntEntrySet()) {
            long kmer = e.getLongKey();
            if (carriedBy(kmer, e.getIntValue(), without)) {
                moved.put(kmer, placeWithout(kmer, without));
            }
        }
        return (kmer, value) -> moved.containsKey(kmer) ? moved.get(kmer) : value;
    }

    // Whether one of the given held-out genomes carries the k-mer.
    private boolean carriedBy(long kmer, int v, boolean[] without) {
        int first = (v >>> HELD_SHIFT) - 1;
        if (first >= 0 && without[first]) {
            return true;
        }
        int[] more = moreHeld.get(kmer);
        if (more != null) {
            for (int h : more) {
                if (without[h]) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Returns whether a genome sitting at a node was entered: whether the node is a genome or data node.
     *
     * @param node the node
     * @return whether it holds an entered genome
     */
    protected boolean isEntered(SmallTaxIdNode node) {
        int rank = node.getRankOrdinal();
        return rank == Rank.GENOME.ordinal() || rank == Rank.DATA.ordinal();
    }

    /**
     * Returns the lowest common ancestor of two nodes.
     *
     * @param a a node
     * @param b another node
     * @return their lowest common ancestor, {@code null} if they are in different trees
     */
    protected SmallTaxIdNode lowestCommonAncestor(SmallTaxIdNode a, SmallTaxIdNode b) {
        while (a != null && b != null && a.getDepth() > b.getDepth()) {
            a = a.getParent();
        }
        while (a != null && b != null && b.getDepth() > a.getDepth()) {
            b = b.getParent();
        }
        while (a != b && a != null && b != null) {
            a = a.getParent();
            b = b.getParent();
        }
        return a == b ? a : null;
    }
}
