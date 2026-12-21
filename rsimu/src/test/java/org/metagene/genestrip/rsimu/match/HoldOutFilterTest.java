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

import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;

import java.util.Arrays;
import java.util.Collections;

import org.junit.Test;
import org.metagene.genestrip.finertree.probfilter.KMerIndexFilterHelper;
import org.metagene.genestrip.probfilter.BloomFilter;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

public class HoldOutFilterTest {
    // Genus G with species S1 (genomes g1, g2, g3) and S2 (genome h1).
    private final SmallTaxIdNode g1 = node("g1", Rank.GENOME, null, 1);
    private final SmallTaxIdNode g2 = node("g2", Rank.GENOME, null, 2);
    private final SmallTaxIdNode g3 = node("g3", Rank.GENOME, null, 3);
    private final SmallTaxIdNode h1 = node("h1", Rank.GENOME, null, 4);
    private final SmallTaxIdNode s1 = node("s1", Rank.SPECIES, new SmallTaxIdNode[] { g1, g2, g3 }, 5);
    private final SmallTaxIdNode s2 = node("s2", Rank.SPECIES, new SmallTaxIdNode[] { h1 }, 6);
    private final SmallTaxIdNode g = node("g", Rank.GENUS, new SmallTaxIdNode[] { s1, s2 }, 7);

    @Test
    public void testHoldOut() {
        BloomFilter index = new BloomFilter(0.0001, 1000);
        // k-mer 1 at s1, carried by g1 and by genomes without a node (OTHER).
        put(index, 1, g1);
        put(index, 1, null);
        // k-mer 2 at s1, carried by g1 and g2.
        put(index, 2, g1);
        put(index, 2, g2);
        // k-mer 3 at s1, carried by g2 and OTHER only.
        put(index, 3, g2);
        put(index, 3, null);
        // k-mer 4 at g, carried below s1 and s2.
        put(index, 4, s1);
        put(index, 4, s2);
        HoldOutFilter filter = new HoldOutFilter(Collections.singletonList(g1), index, n -> true);

        // At the node of g1: always dropped.
        assertNull(filter.accept(9, g1));
        // Only g1 brought k-mer 1 in.
        assertNull(filter.accept(1, s1));
        // k-mer 2, of g1 and g2: without g1 it is g2's alone, at g2's node.
        assertSame(g2, filter.accept(2, s1));
        // k-mer 3 has nothing to do with g1.
        assertSame(s1, filter.accept(3, s1));
        // Above the parent nothing is dropped.
        assertSame(g, filter.accept(4, g));
        // Other genomes and missing k-mers.
        assertSame(g2, filter.accept(9, g2));
        assertNull(filter.accept(9, null));
        // Without index entries at s1 nothing is dropped there.
        assertSame(s1, new HoldOutFilter(Collections.singletonList(g1), index, n -> n != s1).accept(1, s1));

        // k-mer 5 at s1, carried by g1, g2 and g3: it stays.
        put(index, 5, g1);
        put(index, 5, g2);
        put(index, 5, g3);
        assertSame(s1, filter.accept(5, s1));
        // k-mer 6 at s1, carried by g1, g2 and OTHER: it stays, OTHER keeps it there.
        put(index, 6, g1);
        put(index, 6, g2);
        put(index, 6, null);
        assertSame(s1, filter.accept(6, s1));
        // Holding out h1, the only genome of s2: k-mer 4 of s1 and s2 at the genus moves to s1, whose
        // genomes still carry it; a k-mer of s2 and s3's chain moves down the chain to its genome.
        HoldOutFilter outH1 = new HoldOutFilter(Collections.singletonList(h1), index, n -> true);
        assertSame(s1, outH1.accept(4, g));
        assertNull(outH1.accept(9, h1));

        // Two genomes held out: k-mer 2 goes as well.
        HoldOutFilter both = new HoldOutFilter(Arrays.asList(g1, g2), index, n -> true);
        assertNull(both.accept(2, s1));
        assertNull(both.accept(3, s1));
        assertNull(both.accept(9, g2));
        assertSame(g3, both.accept(9, g3));
    }

    private static void put(BloomFilter index, long kmer, SmallTaxIdNode child) {
        index.putLong(KMerIndexFilterHelper.combine(kmer, child == null ? Integer.MAX_VALUE : child.getStoreIndex()));
    }

    private static SmallTaxIdNode node(String id, Rank rank, SmallTaxIdNode[] children, int storeIndex) {
        SmallTaxIdNode n = new SmallTaxIdNode(id, id, rank, children);
        n.setStoreIndex(storeIndex);
        return n;
    }
}
