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

import java.util.Map;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import it.unimi.dsi.fastutil.longs.Long2IntOpenHashMap;
import it.unimi.dsi.fastutil.objects.Object2LongOpenHashMap;

/**
 * The database as if built without some genomes, for matching one sample: where the k-mers they carry
 * lie then ({@link #getFilter()}), the part of the genome these k-mers lie in there
 * ({@link #getPart(long, int)}), the k-mers per part of the nodes whose distribution changes
 * ({@link #getExpected(String, long[])}), and the k-mers each node then holds
 * ({@link #getDbKMers(String, long)}).
 */
public class HoldOut {
    private final KMerStore.LookupFilter<SmallTaxIdNode> filter;
    private final Long2IntOpenHashMap partByStoreIndex;
    private final Map<String, long[]> expectedDelta;
    private final Object2LongOpenHashMap<String> dbKMersDelta;

    /**
     * Creates the hold-out.
     *
     * @param filter           the lookup filter
     * @param partByStoreIndex per store index of a moved k-mer, its part where it lies then
     * @param expectedDelta    per tax id of a node measured at, the change of its k-mers per part
     * @param dbKMersDelta     per tax id, the change of the k-mers it holds
     */
    public HoldOut(KMerStore.LookupFilter<SmallTaxIdNode> filter, Long2IntOpenHashMap partByStoreIndex,
                   Map<String, long[]> expectedDelta, Object2LongOpenHashMap<String> dbKMersDelta) {
        this.filter = filter;
        this.partByStoreIndex = partByStoreIndex;
        this.expectedDelta = expectedDelta;
        this.dbKMersDelta = dbKMersDelta;
    }

    /**
     * Returns the k-mers a node holds without the genomes.
     *
     * @param taxid  the tax id of the node
     * @param stored the k-mers the database holds there
     * @return the k-mers
     */
    public long getDbKMers(String taxid, long stored) {
        return stored + dbKMersDelta.getLong(taxid);
    }

    /**
     * Returns the lookup filter.
     *
     * @return the filter
     */
    public KMerStore.LookupFilter<SmallTaxIdNode> getFilter() {
        return filter;
    }

    /**
     * Returns the part of the genome the k-mer at a store index lies in without the genomes.
     *
     * @param storeIndex the store index
     * @param stored     the part the positions of the database hold for it
     * @return the part, {@link GDistPositions#NONE} or {@link GDistPositions#AMBIGUOUS}
     */
    public int getPart(long storeIndex, int stored) {
        return partByStoreIndex.containsKey(storeIndex) ? partByStoreIndex.get(storeIndex) : stored;
    }

    /**
     * Returns the k-mers per part a node holds without the genomes.
     *
     * @param taxid  the tax id of the node
     * @param stored the k-mers per part of the database, or {@code null}
     * @return the k-mers per part, or {@code null} if it has none
     */
    public long[] getExpected(String taxid, long[] stored) {
        long[] delta = expectedDelta.get(taxid);
        if (delta == null) {
            return stored;
        }
        long[] res = stored == null ? new long[delta.length] : stored.clone();
        boolean any = false;
        for (int i = 0; i < res.length; i++) {
            res[i] += delta[i];
            any |= res[i] != 0;
        }
        return any ? res : null;
    }
}
