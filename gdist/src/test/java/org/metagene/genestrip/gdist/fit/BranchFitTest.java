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
package org.metagene.genestrip.gdist.fit;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree;

public class BranchFitTest {
    // The tree 1 -> {2, 3}, 2 -> {4, 5}, 3 -> {6, 7}, with 4, 5, 6 and 7 the genomes.
    private static final int[][] EDGES = { { 1, 1 }, { 2, 1 }, { 3, 1 }, { 4, 2 }, { 5, 2 }, { 6, 3 }, { 7, 3 } };
    private static final String[] GENOMES = { "4", "5", "6", "7" };
    // The lengths the distances below are made from: the pendant edges, and the two edges below the root
    // together, since no pair can tell those two apart and the fit determines their sum alone.
    private static final double PENDANT_4 = 0.10;
    private static final double PENDANT_5 = 0.20;
    private static final double PENDANT_6 = 0.30;
    private static final double PENDANT_7 = 0.40;
    private static final double BELOW_ROOT = 0.50;

    private SmallTaxTree buildTree() throws IOException {
        return buildTree(EDGES);
    }

    private SmallTaxTree buildTree(int[][] edges) throws IOException {
        File dir = Files.createTempDirectory("branchfit").toFile();
        dir.deleteOnExit();
        StringBuilder nodes = new StringBuilder();
        StringBuilder names = new StringBuilder();
        for (int[] e : edges) {
            nodes.append(e[0]).append("\t|\t").append(e[1]).append("\t|\tno rank\t|\t\t|\n");
            names.append(e[0]).append("\t|\t").append(e[0]).append("\t|\t\t|\tscientific name\t|\n");
        }
        Files.write(new File(dir, TaxTree.NODES_DMP).toPath(), nodes.toString().getBytes(StandardCharsets.UTF_8));
        Files.write(new File(dir, TaxTree.NAMES_DMP).toPath(), names.toString().getBytes(StandardCharsets.UTF_8));
        TaxTree full = new TaxTree(dir, false);
        for (int[] e : edges) {
            full.getNodeByTaxId(String.valueOf(e[0])).markRequired();
        }
        return full.toSmallTaxTree();
    }

    private List<SmallTaxIdNode> genomesOf(SmallTaxTree tree) {
        List<SmallTaxIdNode> res = new ArrayList<>();
        for (String taxId : GENOMES) {
            res.add(tree.getNodeByTaxId(taxId));
        }
        return res;
    }

    private double pendant(int genome) {
        switch (genome) {
            case 0:
                return PENDANT_4;
            case 1:
                return PENDANT_5;
            case 2:
                return PENDANT_6;
            default:
                return PENDANT_7;
        }
    }

    // The additive distances of the tree: the two pendant edges, and twice the edge below the root where
    // the pair meets there.
    private double trueDistance(int i, int j) {
        boolean sameSide = i / 2 == j / 2;
        return pendant(i) + pendant(j) + (sameSide ? 0 : BELOW_ROOT);
    }

    /**
     * Distances that come of a tree are fitted by that tree exactly: every length is recovered and
     * nothing is left over. The two edges below the root are the one case the distances cannot tell
     * apart, and the fit returns the length across the two of them.
     */
    @Test
    public void testAdditiveDistancesAreRecoveredExactly() throws IOException {
        SmallTaxTree tree = buildTree();
        List<SmallTaxIdNode> genomes = genomesOf(tree);
        BranchFit fit = new BranchFit(tree, genomes);
        assertEquals("four pendant edges and the pair below the root", 5, fit.getUnknowns());
        fit.fit((i, j) -> trueDistance(i, j));
        assertEquals(6, fit.getPairs());
        assertEquals("the distances are of this tree, so nothing is left over", 0, fit.getResidual(), 1e-7);
        for (int i = 0; i < GENOMES.length; i++) {
            assertEquals("the pendant edge of " + GENOMES[i], pendant(i),
                    fit.getLength(tree.getNodeByTaxId(GENOMES[i])), 1e-7);
        }
        assertEquals(BELOW_ROOT, fit.getLength(tree.getNodeByTaxId("2")), 1e-7);
        assertEquals("the two edges below the root are one chain, with one length between them", BELOW_ROOT,
                fit.getLength(tree.getNodeByTaxId("3")), 1e-7);
        // This root has two children, so how the chain below it divides between its two sides is not
        // determined and neither is any depth beneath it. A taxonomy root is usually not binary.
        assertTrue("the root is where every depth is measured from", fit.isDepthDetermined(fit.getRoot()));
        assertTrue("below a binary root no depth is determined",
                !fit.isDepthDetermined(tree.getNodeByTaxId("4")));
    }

    /**
     * A distance the tree cannot account for shows up as a residual, and it shows up at the nodes on that
     * pair's own path rather than everywhere.
     * <p>
     * Which distortions a tree can account for and which it cannot is itself worth stating. Adding to the
     * distance of two genomes that meet at the root is absorbed exactly, their two pendant edges growing
     * and the chain below the root shrinking to match; four genomes leave the fit that much freedom. What
     * no tree absorbs is a distortion across the quartet: additivity has the two larger of the three sums
     * {@code d(4,5) + d(6,7)}, {@code d(4,6) + d(5,7)} and {@code d(4,7) + d(5,6)} equal, and adding to
     * one pair alone of a crossing pair breaks that.
     */
    @Test
    public void testADistortedPairLeavesAResidualOnItsOwnPath() throws IOException {
        SmallTaxTree tree = buildTree();
        BranchFit fit = new BranchFit(tree, genomesOf(tree));
        // The pair of genome 4 and genome 6, which meet at the root, against genome 5 and genome 7.
        fit.fit((i, j) -> trueDistance(i, j) + (i == 0 && j == 2 ? 0.5 : 0));
        assertTrue("the distorted pair must leave something over, but the residual is " + fit.getResidual(),
                fit.getResidual() > 0.01);
        double onThePath = fit.getResidual(tree.getNodeByTaxId("4"));
        double offThePath = fit.getResidual(tree.getNodeByTaxId("5"));
        assertTrue("the residual belongs to the path of the pair that carries it, " + onThePath + " against "
                + offThePath, onThePath > offThePath);
    }

    /**
     * A chain of nodes with a single child each is one unknown: no pair of genomes separates its edges,
     * so only the length across the chain is determined and it is reported once.
     */
    @Test
    public void testAChainOfSingleChildrenIsOneUnknown() throws IOException {
        SmallTaxTree tree = buildTree();
        List<SmallTaxIdNode> genomes = new ArrayList<>();
        // Only one genome below 2, so 2 has a single child and its edge joins that of the genome.
        genomes.add(tree.getNodeByTaxId("4"));
        genomes.add(tree.getNodeByTaxId("6"));
        genomes.add(tree.getNodeByTaxId("7"));
        BranchFit fit = new BranchFit(tree, genomes);
        assertEquals("every unknown is reported at exactly one of its edges", fit.getUnknowns(),
                countUnknowns(fit));
        // Genome 4 is alone below node 2, and node 2 alone below the root beside node 3, so the edges of
        // 4, of 2 and of 3 all cross the same pairs and are one chain.
        assertEquals("the chain spans the edges of 4, of 2 and of 3", 3,
                fit.getChainLength(tree.getNodeByTaxId("4")));
        assertEquals("node 2 belongs to that chain", 3, fit.getChainLength(tree.getNodeByTaxId("2")));
        assertEquals("and so does node 3", 3, fit.getChainLength(tree.getNodeByTaxId("3")));
        assertEquals("the edges of the other two genomes stand alone", 1,
                fit.getChainLength(tree.getNodeByTaxId("6")));
    }

    /**
     * A root of three children or more fixes its own edges, so every depth beneath it is determined: the
     * three cross-sums of its subtrees solve for the three edges uniquely. That is the ordinary case for
     * a taxonomy, and the case a rooted drawing of the tree needs.
     */
    @Test
    public void testDepthsAreDeterminedBelowAMultifurcatingRoot() throws IOException {
        // The tree 1 -> {2, 3, 8}, 2 -> {4, 5}, 3 -> {6, 7}, with 8 a genome of its own below the root.
        int[][] edges = { { 1, 1 }, { 2, 1 }, { 3, 1 }, { 8, 1 }, { 4, 2 }, { 5, 2 }, { 6, 3 }, { 7, 3 } };
        SmallTaxTree tree = buildTree(edges);
        List<SmallTaxIdNode> genomes = new ArrayList<>();
        for (String taxId : new String[] { "4", "5", "6", "7", "8" }) {
            genomes.add(tree.getNodeByTaxId(taxId));
        }
        // The lengths: the pendant edges of the genomes, and the two inner edges below the root.
        double[] pendant = { 0.10, 0.20, 0.30, 0.40, 0.55 };
        double inner2 = 0.15;
        double inner3 = 0.25;
        BranchFit fit = new BranchFit(tree, genomes);
        fit.fit(new BranchFit.Distances() {
            @Override
            public double getDistance(int i, int j) {
                double res = pendant[i] + pendant[j];
                // What lies between each genome and the root, beyond its own edge, where the two do not
                // meet below the root.
                if (group(i) != group(j)) {
                    res += inner(i) + inner(j);
                }
                return res;
            }

            private int group(int genome) {
                return genome == 4 ? 2 : genome / 2;
            }

            private double inner(int genome) {
                return genome == 4 ? 0 : genome < 2 ? inner2 : inner3;
            }
        });
        assertEquals("the distances are of this tree", 0, fit.getResidual(), 1e-7);
        assertTrue("below a root of three children every depth is determined",
                fit.isDepthDetermined(tree.getNodeByTaxId("4")));
        assertEquals(inner2, fit.getLength(tree.getNodeByTaxId("2")), 1e-7);
        assertEquals(inner3, fit.getLength(tree.getNodeByTaxId("3")), 1e-7);
        assertEquals(inner2 + pendant[0], fit.getDepth(tree.getNodeByTaxId("4")), 1e-7);
        assertEquals(pendant[4], fit.getDepth(tree.getNodeByTaxId("8")), 1e-7);
    }

    private int countUnknowns(BranchFit fit) {
        int res = 0;
        for (SmallTaxIdNode node : fit.getNodes()) {
            if (fit.isChainRepresentative(node)) {
                res++;
            }
        }
        return res;
    }
}
