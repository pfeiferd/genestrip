/*
 * Software: genestrip, module gdist
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.gdist.topic;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Map;

import org.junit.Before;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

import it.unimi.dsi.fastutil.objects.Object2LongOpenHashMap;

/**
 * The topic model on a genus of three species with a genome each. A sample of one of the genomes
 * should go to its genome topic, a sample of an unknown member of the genus, which shares the genus's
 * k-mers and a little of each genome, to the unknown member of the genus.
 */
public class ChannelTopicFitTest {
    @Rule
    public final TemporaryFolder folder = new TemporaryFolder();

    private static final long[] OWN = { 800, 700, 900 };
    private static final long SHARED = 200;

    private SmallTaxTree tree;
    private ChannelTopicModel model;
    private final String[] genomes = new String[3];

    @Before
    public void setUp() throws IOException {
        File dir = folder.newFolder("taxonomy");
        write(new File(dir, "nodes.dmp"),
                "1\t|\t1\t|\tno rank\t|",
                "10\t|\t1\t|\tgenus\t|",
                "101\t|\t10\t|\tspecies\t|",
                "102\t|\t10\t|\tspecies\t|",
                "103\t|\t10\t|\tspecies\t|");
        write(new File(dir, "names.dmp"),
                "1\t|\troot\t|\t\t|\tscientific name\t|",
                "10\t|\tgenus\t|\t\t|\tscientific name\t|",
                "101\t|\tspecies 1\t|\t\t|\tscientific name\t|",
                "102\t|\tspecies 2\t|\t\t|\tscientific name\t|",
                "103\t|\tspecies 3\t|\t\t|\tscientific name\t|");
        TaxTree taxTree = new TaxTree(dir, false);
        for (String t : new String[] { "1", "10", "101", "102", "103" }) {
            taxTree.getNodeByTaxId(t).markRequired();
        }
        for (int s = 0; s < 3; s++) {
            int c = s;
            TaxIdNode genome = taxTree.genomeNode(taxTree.getNodeByTaxId("10" + (s + 1)), "g" + (s + 1),
                    counter -> "900" + c);
            genome.markRequired();
            genomes[s] = genome.getTaxId();
        }
        tree = taxTree.toSmallTaxTree();

        // Each genome holds its own k-mers at its node and the genus's at the genus.
        Object2LongOpenHashMap<String> kmers = new Object2LongOpenHashMap<>();
        Map<String, long[][]> rows = new HashMap<>();
        for (int s = 0; s < 3; s++) {
            kmers.put(genomes[s], OWN[s]);
            rows.put(genomes[s], new long[][] { { OWN[s], 0, SHARED, 0 } });
        }
        kmers.put("10", SHARED);
        GDistJaccard jaccard = new GDistJaccard(genomes.clone(), new int[3]);
        for (int i = 0; i < 3; i++) {
            for (int j = i + 1; j < 3; j++) {
                double union = OWN[i] + OWN[j] + SHARED;
                jaccard.set(i, j, SHARED / union, GDistJaccard.COUNTED);
            }
        }
        model = new ChannelTopicModel(tree, kmers, rows, jaccard);
    }

    private static void write(File file, String... lines) throws IOException {
        try (PrintWriter pw = new PrintWriter(file, StandardCharsets.UTF_8.name())) {
            for (String line : lines) {
                pw.println(line);
            }
        }
    }

    private int node(String taxId) {
        return model.getIndex(tree.getNodeByTaxId(taxId));
    }

    // A node whose k-mers carried are hit Poisson(depth) times, of which a share is carried.
    private void set(ChannelTopicFit.Sample sample, String taxId, long kmers, double share, double depth, double rho) {
        double carried = kmers * share;
        double once = carried * depth * Math.exp(-depth);
        double twice = once * depth / 2;
        double unique = carried * (1 - Math.exp(-depth));
        sample.set(node(taxId), carried * depth, unique, once, twice, kmers, rho, 0.0);
    }

    private double weightAt(ChannelTopicFit.Result result, String taxId) {
        double w = 0;
        for (int t = 0; t < result.getTopics(); t++) {
            if (result.getNode(t) == node(taxId)) {
                w += result.getWeight(t);
            }
        }
        return w;
    }

    @Test
    public void testModel() {
        assertEquals(3, model.getGenomeCount());
        // The genus and the root have genomes below; the species too, each with one.
        assertEquals(5, model.getInner().length);
        ChannelTopicModel.AncestorRows genus = model.getAncestorRows(node("10"));
        // At the genus and above: the genus's k-mers, all of the row.
        assertEquals(1, genus.getUp().get(node("10")), 1e-12);
        // Below: the field of the genomes, on their nodes.
        assertTrue(genus.getDown().get(node(genomes[0])) > 0);
        assertEquals(1, genus.getDown().sum(), 1e-12);
    }

    @Test
    public void testGenome() {
        ChannelTopicFit.Sample sample = new ChannelTopicFit.Sample(model);
        set(sample, genomes[0], OWN[0], 1, 10, 1);
        set(sample, "10", SHARED, 1, 10, Double.NaN);
        sample.setReads(100);
        ChannelTopicFit.Result result = new ChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        // The unknown member of the genus keeps a little of the genus's hits, about 0.06 here.
        assertTrue(weightAt(result, genomes[0]) > 0.9);
        // The genome's hits lie along its path as its row says: the fit test passes.
        for (int t = 0; t < result.getTopics(); t++) {
            if (result.getNode(t) == node(genomes[0])) {
                assertTrue(result.getFitPValue(t) > 0.05);
            } else if (result.getGenome(t) < 0) {
                assertTrue(Double.isNaN(result.getFitPValue(t)));
            }
        }
    }

    @Test
    public void testUnknownMember() {
        ChannelTopicFit.Sample sample = new ChannelTopicFit.Sample(model);
        set(sample, "10", SHARED, 1, 10, Double.NaN);
        for (int s = 0; s < 3; s++) {
            set(sample, genomes[s], OWN[s], 0.1, 10, 0.1);
        }
        ChannelTopicFit.Result result = new ChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        assertTrue(weightAt(result, "10") > 0.8);
        assertEquals(1, weightAt(result, "10") + weightAt(result, "1") + weightAt(result, "101")
                + weightAt(result, "102") + weightAt(result, "103") + weightAt(result, genomes[0])
                + weightAt(result, genomes[1]) + weightAt(result, genomes[2]), 1e-9);
    }

    @Test
    public void testHold() {
        // At a genome node its k-mers; at the genus the genus's k-mers of one genome, the same for all
        // three species.
        assertEquals(OWN[0] + SHARED, model.getHold(node(genomes[0])), 1e-9);
        assertEquals(SHARED, model.getHold(node("10")), 1e-9);
    }

    @Test
    public void testIntervalsAndAbundance() {
        ChannelTopicFit.Sample sample = new ChannelTopicFit.Sample(model);
        set(sample, genomes[0], OWN[0], 1, 10, 1);
        set(sample, genomes[1], OWN[1], 1, 2, 1);
        set(sample, "10", SHARED, 1, 12, Double.NaN);
        sample.setReads(1000);
        ChannelTopicFit.Result result = new ChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        double abundance = 0;
        for (int t = 0; t < result.getTopics(); t++) {
            double w = result.getWeight(t);
            if (w > 0) {
                assertTrue(result.getWeightLow(t) <= w && w <= result.getWeightHigh(t));
                assertTrue(result.getAbundanceLow(t) <= result.getAbundance(t)
                        && result.getAbundance(t) <= result.getAbundanceHigh(t));
                abundance += result.getAbundance(t);
            } else {
                assertTrue(Double.isNaN(result.getWeightLow(t)));
            }
        }
        assertEquals(1, abundance, 1e-9);
        // The genome sequenced five times as deep has about five times the weight per k-mer.
        double w0 = 0;
        double w1 = 0;
        for (int t = 0; t < result.getTopics(); t++) {
            if (result.getNode(t) == node(genomes[0])) {
                w0 = result.getAbundance(t);
            } else if (result.getNode(t) == node(genomes[1])) {
                w1 = result.getAbundance(t);
            }
        }
        assertEquals(5, w0 / w1, 0.5);
        // More reads, narrower intervals.
        sample.setReads(100000);
        ChannelTopicFit.Result more = new ChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        for (int t = 0; t < result.getTopics(); t++) {
            if (result.getWeight(t) > 0) {
                assertTrue(more.getWeightHigh(t) - more.getWeightLow(t) < result.getWeightHigh(t) - result.getWeightLow(t));
            }
        }
    }

    @Test
    public void testContigs() {
        ChannelTopicFit.Sample sample = new ChannelTopicFit.Sample(model);
        set(sample, genomes[0], OWN[0], 1, 10, 1);
        set(sample, genomes[1], OWN[1], 1, 2, 1);
        set(sample, "10", SHARED, 1, 12, Double.NaN);
        sample.setReads(1000);
        // Runs of one length everywhere: the reads divide over the nodes in proportion to the hits expected.
        for (String t : new String[] { genomes[0], genomes[1], "10" }) {
            sample.setContigs(node(t), sample.getKMers(node(t)) / 50, 50, 0);
        }
        assertEquals(50, sample.getRunLength(node(genomes[0])), 1e-9);
        ChannelTopicFit.Result even = new ContigChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        // Long runs at the node of the first genome only: fewer of the reads fall there, its interval widens.
        sample.setContigs(node(genomes[0]), sample.getKMers(node(genomes[0])) / 500, 500, 0);
        ChannelTopicFit.Result uneven = new ContigChannelTopicFit(model, 0.004, 0.02, 0.015, 200, 31, 0.95).fit(sample);
        boolean seen = false;
        for (int t = 0; t < even.getTopics(); t++) {
            if (even.getWeight(t) > 0.01) {
                assertTrue(even.getWeightLow(t) <= even.getWeight(t) && even.getWeight(t) <= even.getWeightHigh(t));
                if (even.getNode(t) == node(genomes[0])) {
                    double we = even.getWeightHigh(t) - even.getWeightLow(t);
                    assertTrue(uneven.getWeightHigh(t) - uneven.getWeightLow(t) > 1.5 * we);
                    seen = true;
                }
            }
        }
        assertTrue(seen);
    }

    @Test
    public void testNoHits() {
        assertEquals(null, new ChannelTopicFit(model, 0.004, 0.02, 0.015, 10, 31, 0.95).fit(new ChannelTopicFit.Sample(model)));
    }
}
