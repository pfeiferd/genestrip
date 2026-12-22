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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.Collections;

import org.junit.Test;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

public class HoldOutCarriersTest {
    @Test
    public void testPlaces() throws IOException {
        // Genus 10 with species 11 (genomes g1, g2) and species 12 (genome h1).
        File dir = Files.createTempDirectory("holdoutcarriers").toFile();
        dir.deleteOnExit();
        String nodes = "1\t|\t1\t|\tno rank\t|\t\t|\n10\t|\t1\t|\tgenus\t|\t\t|\n11\t|\t10\t|\tspecies\t|\t\t|\n"
                + "12\t|\t10\t|\tspecies\t|\t\t|\n";
        StringBuilder names = new StringBuilder();
        for (String id : new String[] { "1", "10", "11", "12" }) {
            names.append(id).append("\t|\t").append(id).append("\t|\t\t|\tscientific name\t|\n");
        }
        Files.write(new File(dir, TaxTree.NODES_DMP).toPath(), nodes.getBytes(StandardCharsets.UTF_8));
        Files.write(new File(dir, TaxTree.NAMES_DMP).toPath(), names.toString().getBytes(StandardCharsets.UTF_8));
        TaxTree full = new TaxTree(dir, false);
        int[] counter = { 1 };
        TaxTree.IDStringGenerator gen = c -> "00" + (counter[0]++);
        TaxIdNode tg1 = full.genomeNode(full.getNodeByTaxId("11"), "g1", gen);
        TaxIdNode tg2 = full.genomeNode(full.getNodeByTaxId("11"), "g2", gen);
        TaxIdNode th1 = full.genomeNode(full.getNodeByTaxId("12"), "h1", gen);
        for (TaxIdNode n : new TaxIdNode[] { tg1, tg2, th1 }) {
            n.markRequired();
        }
        full.reinitPositions();
        SmallTaxTree tree = full.toSmallTaxTree();
        SmallTaxIdNode[] nodeByPos = new SmallTaxIdNode[tree.getNodeCount()];
        for (SmallTaxIdNode n : tree) {
            nodeByPos[n.getPosition()] = n;
        }
        SmallTaxIdNode g1 = tree.getNodeByTaxId(tg1.getTaxId());
        SmallTaxIdNode g2 = tree.getNodeByTaxId(tg2.getTaxId());
        SmallTaxIdNode h1 = tree.getNodeByTaxId(th1.getTaxId());
        SmallTaxIdNode s1 = tree.getNodeByTaxId("11");
        SmallTaxIdNode genus = tree.getNodeByTaxId("10");

        // g1 and h1 are held out, in different samples.
        HoldOutCarriers carriers = new HoldOutCarriers(nodeByPos, Arrays.asList(g1, h1));
        for (long k = 1; k <= 6; k++) {
            carriers.register(k);
        }
        // 1: g1 alone. 2: g1 and g2. 3: g1 and a genome of species 11 that was not entered.
        // 4: g1, g2 and h1. 5: g1 and h1. 6: g2 alone, carried by no held-out genome.
        carriers.add(1, g1);
        carriers.add(2, g1);
        carriers.add(2, g2);
        carriers.add(3, g1);
        carriers.add(3, s1);
        carriers.add(4, g1);
        carriers.add(4, g2);
        carriers.add(4, h1);
        carriers.add(5, g1);
        carriers.add(5, h1);
        carriers.add(6, g2);

        // With all carriers, a k-mer lies at their lowest common ancestor, as the database stores it.
        assertSame(g1, carriers.placeWithout(1, null));
        assertSame(s1, carriers.placeWithout(2, null));
        assertSame(s1, carriers.placeWithout(3, null));
        assertSame(genus, carriers.placeWithout(4, null));
        assertSame(genus, carriers.placeWithout(5, null));

        KMerStore.LookupFilter<SmallTaxIdNode> withoutG1 = carriers.filter(Collections.singletonList(g1));
        assertNull(withoutG1.accept(1, g1));
        // Bleed-through: the k-mer g1 shared with g2 lies at g2 without it.
        assertSame(g2, withoutG1.accept(2, s1));
        // The genome left that carries it was not entered, so nothing would have brought it in.
        assertNull(withoutG1.accept(3, s1));
        // g2 and h1 still meet at the genus.
        assertSame(genus, withoutG1.accept(4, genus));
        // h1, held out in another sample only, still carries it here.
        assertSame(h1, withoutG1.accept(5, genus));
        // A k-mer no held-out genome carries is not touched, nor one that is not registered.
        assertSame(g2, withoutG1.accept(6, g2));
        assertSame(s1, withoutG1.accept(99, s1));

        KMerStore.LookupFilter<SmallTaxIdNode> withoutBoth = carriers.filter(Arrays.asList(g1, h1));
        assertSame(g2, withoutBoth.accept(4, genus));
        assertNull(withoutBoth.accept(5, genus));

        // The genome distribution, measured at the species, in four parts. The database stores k-mer 1 at
        // g1 (index 0, part 2 of species 11), k-mer 2 at species 11 (index 1, part 3), k-mer 5 at the
        // genus (index 2, no part: the genus is above the species).
        SmallTaxIdNode s2 = tree.getNodeByTaxId("12");
        GDistPositions positions = new GDistPositions(4, 3);
        positions.add(0, 1);
        positions.add(1, 2);
        carriers.setStored(1, 0, g1);
        carriers.setStored(2, 1, s1);
        carriers.setStored(5, 2, genus);
        // In the genomes laid out: k-mer 2 lies in part 3 of species 11, k-mer 5 in part 1 of species 12.
        carriers.addPart(2, s1, 2);
        carriers.addPart(5, s2, 0);
        assertEquals(GDistPositions.NONE, carriers.partAt(5, s1));
        HoldOut h = carriers.holdOut(Collections.singletonList(g1), positions, Rank.SPECIES);
        assertNull(h.getFilter().accept(1, g1));
        assertSame(g2, h.getFilter().accept(2, s1));
        assertSame(h1, h.getFilter().accept(5, genus));
        // Dropped, it has no part; moved within species 11, it keeps its part; moved to h1, it takes the
        // part it has at species 12.
        assertEquals(GDistPositions.NONE, h.getPart(0, positions.get(0)));
        assertEquals(3, h.getPart(1, positions.get(1)));
        assertEquals(1, h.getPart(2, positions.get(2)));
        // Species 11 loses k-mer 1 in part 2, species 12 gains k-mer 5 in part 1.
        assertArrayEquals(new long[] { 4, 4, 4, 4 }, h.getExpected("11", new long[] { 4, 5, 4, 4 }));
        assertArrayEquals(new long[] { 1, 0, 0, 0 }, h.getExpected("12", null));
        assertArrayEquals(new long[] { 1, 2, 3, 4 }, h.getExpected("10", new long[] { 1, 2, 3, 4 }));
        // g1 loses k-mer 1, species 11 gives k-mer 2 to g2, the genus k-mer 5 to h1.
        assertEquals(9, h.getDbKMers(tg1.getTaxId(), 10));
        assertEquals(9, h.getDbKMers("11", 10));
        assertEquals(11, h.getDbKMers(tg2.getTaxId(), 10));
        assertEquals(9, h.getDbKMers("10", 10));
        assertEquals(11, h.getDbKMers(th1.getTaxId(), 10));
        // Ambiguous: k-mer 2 found in a second part of species 11.
        carriers.addPart(2, s1, 0);
        assertEquals(GDistPositions.AMBIGUOUS, carriers.partAt(2, s1));
    }
}
