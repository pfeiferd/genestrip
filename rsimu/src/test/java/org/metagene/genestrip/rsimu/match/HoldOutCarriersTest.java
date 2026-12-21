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

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.Collections;

import org.junit.Test;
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
    }
}
