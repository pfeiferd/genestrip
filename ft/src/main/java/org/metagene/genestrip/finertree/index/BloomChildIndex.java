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

import org.metagene.genestrip.finertree.probfilter.KMerIndexFilterHelper;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.store.KMerStore;

/**
 * The Bloom filter of the k-mer index of FT as a {@link ChildIndex}: it is asked for the pair of the
 * k-mer and the child's store index, as the index pass records it, so it needs no positions.
 */
public class BloomChildIndex implements ChildIndex {
    private final ProbFilter filter;

    /**
     * Creates the index.
     *
     * @param filter the Bloom filter
     */
    public BloomChildIndex(ProbFilter filter) {
        this.filter = filter;
    }

    @Override
    public Pass startPass(KMerStore<?> store) {
        return (kmer, pos, slot, childStoreIndex) -> filter.containsLong(
                KMerIndexFilterHelper.combine(kmer, childStoreIndex));
    }
}
