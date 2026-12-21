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
package org.metagene.genestrip.rsimu.sim;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * The plan of the samples to simulate: per sample, the genomes its reads are drawn from.
 * <p>
 * A line is {@code sample;taxon;depth;holdOut}. The taxon is a node of the database. A genome node
 * stands for its genome; any other node for every genome node below it, all in the same sample. The
 * depth is that of each genome. {@code holdOut} is {@code yes} or {@code no}, {@code yes} if left out:
 * whether the genomes are matched as if the database had been built without them. Several lines with
 * the same sample add to it, in the order of the file. Empty lines and lines starting with {@code #}
 * are skipped.
 */
public class SamplePlan {
    private final Map<String, List<Line>> lines;

    /**
     * Creates a plan of the given lines by sample.
     *
     * @param lines the lines by sample, in the order of the file
     */
    public SamplePlan(Map<String, List<Line>> lines) {
        this.lines = lines;
    }

    /**
     * Reads a plan file.
     *
     * @param file the file, gzipped or not
     * @return the plan
     * @throws IOException if reading fails
     */
    public static SamplePlan read(File file) throws IOException {
        Map<String, List<Line>> res = new LinkedHashMap<>();
        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(StreamProvider.getInputStreamForFile(file), StandardCharsets.UTF_8))) {
            String text;
            int no = 0;
            while ((text = reader.readLine()) != null) {
                no++;
                text = text.trim();
                if (text.isEmpty() || text.startsWith("#")) {
                    continue;
                }
                String[] parts = text.split(";", -1);
                if (parts.length < 3) {
                    throw new IllegalArgumentException(
                            "Line " + no + " of " + file + " has not sample, taxon and depth: " + text);
                }
                boolean holdOut = true;
                if (parts.length > 3 && !parts[3].trim().isEmpty()) {
                    String h = parts[3].trim().toLowerCase();
                    if (h.equals("no") || h.equals("false")) {
                        holdOut = false;
                    } else if (!h.equals("yes") && !h.equals("true")) {
                        throw new IllegalArgumentException(
                                "Line " + no + " of " + file + " has neither yes nor no for holding out: " + text);
                    }
                }
                res.computeIfAbsent(parts[0].trim(), s -> new ArrayList<>())
                        .add(new Line(parts[1].trim(), Double.parseDouble(parts[2].trim()), holdOut));
            }
        }
        return new SamplePlan(res);
    }

    /**
     * Returns the samples, in the order of the file.
     *
     * @return the sample names
     */
    public Set<String> getSamples() {
        return lines.keySet();
    }

    /**
     * Returns the lines of a sample.
     *
     * @param sample the sample
     * @return its lines
     */
    public List<Line> getLines(String sample) {
        return lines.get(sample);
    }

    /**
     * Returns the genomes of a sample on the tree of a database: each line's taxon resolved to its
     * genome nodes. A genome named by two lines is drawn twice.
     *
     * @param sample the sample
     * @param tree   the tree of the database
     * @return the genomes, in the order of the lines and of the tree below each
     */
    public List<Genome> getGenomes(String sample, SmallTaxTree tree) {
        List<Genome> res = new ArrayList<>();
        for (Line line : lines.get(sample)) {
            SmallTaxIdNode node = tree.getNodeByTaxId(line.getTaxon());
            if (node == null) {
                throw new IllegalArgumentException("Taxon " + line.getTaxon() + " of sample " + sample
                        + " is not in the database.");
            }
            List<SmallTaxIdNode> genomes = new ArrayList<>();
            collectGenomes(node, genomes);
            if (genomes.isEmpty()) {
                throw new IllegalArgumentException("Taxon " + line.getTaxon() + " of sample " + sample
                        + " has no genome node in the database; it needs genomeNodes=true.");
            }
            for (SmallTaxIdNode genome : genomes) {
                res.add(new Genome(genome, line));
            }
        }
        return res;
    }

    /**
     * Returns the genome nodes of all samples on the tree of a database, each once.
     *
     * @param tree the tree of the database
     * @return the genome nodes
     */
    public Set<SmallTaxIdNode> getAllGenomes(SmallTaxTree tree) {
        Set<SmallTaxIdNode> res = Collections.newSetFromMap(new IdentityHashMap<>());
        for (String sample : lines.keySet()) {
            for (Genome genome : getGenomes(sample, tree)) {
                res.add(genome.getNode());
            }
        }
        return res;
    }

    // The genome nodes at or below a node, in the order of the tree.
    private static void collectGenomes(SmallTaxIdNode node, List<SmallTaxIdNode> res) {
        if (node.getRankOrdinal() == Rank.GENOME.ordinal()) {
            res.add(node);
            return;
        }
        SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxIdNode child : children) {
                collectGenomes(child, res);
            }
        }
    }

    /**
     * A line of the plan.
     */
    public static class Line {
        private final String taxon;
        private final double depth;
        private final boolean holdOut;

        /**
         * Creates a line.
         *
         * @param taxon   the taxon
         * @param depth   the depth of each of its genomes
         * @param holdOut whether its genomes are held out
         */
        public Line(String taxon, double depth, boolean holdOut) {
            this.taxon = taxon;
            this.depth = depth;
            this.holdOut = holdOut;
        }

        /**
         * Returns the taxon.
         *
         * @return the tax id
         */
        public String getTaxon() {
            return taxon;
        }

        /**
         * Returns the depth of each of its genomes.
         *
         * @return the depth
         */
        public double getDepth() {
            return depth;
        }

        /**
         * Returns whether its genomes are held out.
         *
         * @return whether they are held out
         */
        public boolean isHoldOut() {
            return holdOut;
        }
    }

    /**
     * A genome of a sample.
     */
    public static class Genome {
        private final SmallTaxIdNode node;
        private final Line line;

        /**
         * Creates a genome of a sample.
         *
         * @param node its genome node
         * @param line the line it comes from
         */
        public Genome(SmallTaxIdNode node, Line line) {
            this.node = node;
            this.line = line;
        }

        /**
         * Returns its genome node.
         *
         * @return the node
         */
        public SmallTaxIdNode getNode() {
            return node;
        }

        /**
         * Returns the line it comes from.
         *
         * @return the line
         */
        public Line getLine() {
            return line;
        }
    }
}
