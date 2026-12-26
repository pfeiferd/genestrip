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

import org.metagene.genestrip.finertree.goals.AbstractKMerIndexGoal;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Tells, for a k-mer stored at a node that FT refines, which child subtrees of the node carry it: what
 * the k-mer index pass of FT records and the passes over the store ask. A pass over the store asks through
 * a {@link Pass} of its own, as passes may run inside one another.
 */
public interface ChildIndex {
    /**
     * Starts a pass over a store with the positions and value indices the index was made for.
     *
     * @param store the store the pass works on
     * @return the pass to ask
     */
    Pass startPass(KMerStore<?> store);

    /**
     * Returns a pass for questions in any order and from several threads, as while matching. The pass in
     * the order of the positions by default.
     *
     * @param store the store with the positions and value indices the index was made for
     * @return the pass to ask
     */
    default Pass randomAccess(KMerStore<?> store) {
        return startPass(store);
    }

    /**
     * Returns whether the index needs the positions of the k-mers in the store. No by default.
     *
     * @return whether it does
     */
    default boolean usesPositions() {
        return false;
    }

    /** The questions of one pass over the store. */
    interface Pass {
        /**
         * Returns whether a child subtree of the node a k-mer is stored at carries the k-mer, or, for the
         * slot after the children, whether a genome elsewhere does. The index pass records a genome under
         * the direct child of the node, never deeper, so one question answers for the whole subtree.
         *
         * @param kmer            the k-mer
         * @param pos             its position in the store
         * @param slot            the index of the child among the node's children, or their number for
         *                        the genomes elsewhere
         * @param childStoreIndex the store index of the child, or
         *                        {@link AbstractKMerIndexGoal#OTHER_VALUE}
         *                        for the genomes elsewhere
         * @return whether it carries the k-mer
         */
        boolean contains(long kmer, long pos, int slot, int childStoreIndex);

        /**
         * Fills in, for a k-mer, which child subtrees of its node carry it and whether the genomes
         * elsewhere do, in the slot after the children, and lists the slots set in ascending order. Asks
         * {@link #contains(long, long, int, int)} slot by slot by default.
         *
         * @param kmer     the k-mer
         * @param pos      its position in the store
         * @param children the children of the node it is stored at
         * @param bits     per slot, whether it is set; filled for the children and the slot after them
         * @param setSlots the slots set, ascending
         * @return the number of slots set
         */
        default int carriers(long kmer, long pos, SmallTaxIdNode[] children, boolean[] bits, int[] setSlots) {
            int spread = 0;
            for (int i = 0; i < children.length; i++) {
                bits[i] = contains(kmer, pos, i, children[i].storeIndex);
                if (bits[i]) {
                    setSlots[spread++] = i;
                }
            }
            bits[children.length] = contains(kmer, pos, children.length, AbstractKMerIndexGoal.OTHER_VALUE);
            if (bits[children.length]) {
                setSlots[spread++] = children.length;
            }
            return spread;
        }
    }
}
