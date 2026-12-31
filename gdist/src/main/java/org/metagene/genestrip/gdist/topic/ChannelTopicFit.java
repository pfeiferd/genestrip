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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import org.apache.commons.math3.distribution.ChiSquaredDistribution;
import org.metagene.genestrip.match.SharedFractionEstimator;

/**
 * Fits the topic model with binomial channels to the counts of one sample.
 * <p>
 * A topic has a weight and a depth. At a node it carries a share {@code b = mu / (lambda D)} of the
 * node's k-mers, with {@code mu} its expected hits there, and a carried k-mer is hit Poisson(lambda)
 * times. The errors of all topics are one more component that carries every k-mer of a node. Observed
 * per node are the k-mers not hit, hit once, twice and three times or more, and the hits of the last
 * class. An EM iteration assigns hits and carried k-mers to the components. Then the depths follow, the
 * share {@code v} of an unknown member below its level, with a Beta prior of {@code tauV C / 2} hits on
 * either side, the weights, which maximise the likelihood with the assignments under a Dirichlet prior
 * from the spread {@code rho} (scale {@code tau}), and the error share {@code e}, with a prior centred
 * on what the mean error of the reads at the genome topics gives (strength {@code tau C}). What the row
 * of an unknown member puts on its level is spread over the nodes of the level as the sample's hits are.
 */
public class ChannelTopicFit {
    private static final double TINY = 1e-300;

    private final ChannelTopicModel model;
    private final double tau;
    private final double tauV;
    private final double sigma;
    private final int iterations;
    private final int k;
    private final double z;
    // The error share to take as given, or a negative value to fit it.
    private double givenErrorShare = -1;

    /**
     * Creates the fit.
     *
     * @param model      the model of the database
     * @param tau        the scale of the prior from the spread, and of the prior on {@code e}
     * @param tauV       the scale of the prior on the share of an unknown member below its level
     * @param sigma      the share of the k-mers of a genome changed in one base that the database stores
     * @param iterations the number of EM iterations
     * @param k          the k-mer size
     * @param confidence the confidence level of the intervals of the weights and the abundances
     */
    public ChannelTopicFit(ChannelTopicModel model, double tau, double tauV, double sigma, int iterations, int k,
                    double confidence) {
        this.model = model;
        this.tau = tau;
        this.tauV = tauV;
        this.sigma = sigma;
        this.iterations = iterations;
        this.k = k;
        this.z = SharedFractionEstimator.normalQuantile(1 - (1 - confidence) / 2);
    }

    /**
     * Sets the error share of a sample to a given value, which the fit then does not estimate.
     *
     * @param errorShare the error share, or a negative value to have it fitted
     */
    public void setGivenErrorShare(double errorShare) {
        this.givenErrorShare = errorShare;
    }

    /**
     * Returns whether the fit has a topic at every inner node with hits, the unknown member of that
     * node. A form that reads the ancestors off the result instead says no.
     *
     * @return whether the ancestors are topics of the fit
     */
    protected boolean withAncestorTopics() {
        return true;
    }

    /**
     * Returns the row by which a genome topic emits its hits without errors: the genome's own row here.
     * The topic carries a share of the k-mers of every node of the row, at its own depth.
     *
     * @param s      the sample
     * @param genome the genome
     * @return the row, which need not sum to one
     */
    protected ChannelTopicModel.Row cleanRow(Sample s, int genome) {
        return model.getGenomeRow(genome);
    }

    /**
     * Returns the field row of a genome topic: where its errors lie, and what its own row does not
     * keep. The field of the database here, whatever the sample.
     *
     * @param s      the sample
     * @param genome the genome
     * @return the row
     */
    protected ChannelTopicModel.Row fieldRow(Sample s, int genome) {
        return model.getFieldRow(genome);
    }

    /**
     * Settles the hits the E step gave the topics at a node among them. Nothing to settle here: they
     * stay as assigned.
     *
     * @param node   the node
     * @param from   the first entry of the node
     * @param to     the entry behind its last
     * @param eTopic the topic of each entry
     * @param nG     the number of the topics that are genomes, the first ones
     * @param mu     the hits each entry expects
     * @param hits   the hits each entry was assigned, changed in place
     * @param hitsE  per node, the hits the field component was assigned, changed in place at the node
     * @param own    per topic, the share of its hits without errors that lies on its own row
     */
    protected void settle(int node, int from, int to, int[] eTopic, int nG, double[] mu, double[] hits,
                          double[] hitsE, double[] own) {
    }

    /**
     * Returns the part of the row of an unknown member below its level: as the model has it here.
     *
     * @param down the part below the level as the model has it
     * @return the part to use, empty for none
     */
    protected ChannelTopicModel.Row ancestorRowBelow(ChannelTopicModel.Row down) {
        return down;
    }

    /**
     * Returns the number of EM iterations.
     *
     * @return the number
     */
    protected int getIterations() {
        return iterations;
    }

    /**
     * Returns a result that holds weights only: no depth, no share below, no error share, no intervals,
     * no abundances and no fit test. For a form that estimates none of these.
     *
     * @param taxIds  the tax ids of the nodes of the topics
     * @param root    the tax id of the root of the tree
     * @param nodes   the nodes of the topics
     * @param genomes the genome of each topic, -1 for a topic at an inner node
     * @param weights the weights
     * @param hits    the hits of the sample
     * @return the result
     */
    protected Result plainResult(String[] taxIds, String root, int[] nodes, int[] genomes, double[] weights,
                                 double hits) {
        int topics = nodes.length;
        double[] none = new double[topics];
        Arrays.fill(none, Double.NaN);
        Result res = new Result(taxIds, root, nodes, genomes, weights, none.clone(), new double[topics], 0, hits);
        res.weightLow = none.clone();
        res.weightHigh = none.clone();
        res.abundance = none.clone();
        res.abundanceLow = none.clone();
        res.abundanceHigh = none.clone();
        res.fitPValue = none.clone();
        res.ownRowShare = new double[topics];
        Arrays.fill(res.ownRowShare, 1);
        return res;
    }

    /**
     * Returns the model of the database the fit works on.
     *
     * @return the model
     */
    protected ChannelTopicModel getModel() {
        return model;
    }

    /**
     * Returns, per topic, the share of its hits without errors that lies on its own row; the rest lies
     * on the field row, where the errors lie. One for every topic here: a topic emits by its own row
     * and nothing but an error travels the field.
     *
     * @param s     the sample
     * @param tNode the node of each topic
     * @param nG    the number of the topics that are genomes, the first ones
     * @param rho   the spread of each genome topic
     * @param c     the hits of the sample
     * @return the shares
     */
    protected double[] ownRowShares(Sample s, int[] tNode, int nG, double[] rho, double c) {
        double[] res = new double[tNode.length];
        Arrays.fill(res, 1);
        return res;
    }

    /**
     * The counts of a sample per node of the model.
     */
    public static final class Sample {
        final double[] kmers;
        final double[] unique;
        final double[] once;
        final double[] twice;
        final double[] dbKMers;
        final double[] rho;
        final double[] meanError;
        final double[] runLength;
        double reads;

        /**
         * Creates empty counts: no hits, the k-mers of the database, no spread and no mean error.
         *
         * @param model the model
         */
        public Sample(ChannelTopicModel model) {
            int n = model.getNodeCount();
            kmers = new double[n];
            unique = new double[n];
            once = new double[n];
            twice = new double[n];
            dbKMers = new double[n];
            rho = new double[n];
            meanError = new double[n];
            for (int i = 0; i < n; i++) {
                dbKMers[i] = model.getDbKMers(i);
            }
            Arrays.fill(rho, Double.NaN);
            Arrays.fill(meanError, Double.NaN);
            runLength = new double[n];
            Arrays.fill(runLength, 1);
        }

        /**
         * Sets the counts of a node.
         *
         * @param node      the node
         * @param kmers     the hits, {@code kmers} of the match
         * @param unique    the k-mers hit, {@code unique kmers}
         * @param once      the k-mers hit once
         * @param twice     the k-mers hit twice
         * @param dbKMers   the k-mers the database holds at the node, or a negative value to keep it
         * @param rho       the spread, {@code genome distribution rho}, or {@code NaN}
         * @param meanError the mean error of the reads, {@code kmers mean error}, or {@code NaN}
         */
        public void set(int node, double kmers, double unique, double once, double twice, double dbKMers,
                        double rho, double meanError) {
            this.kmers[node] = kmers;
            this.unique[node] = unique;
            this.once[node] = once;
            this.twice[node] = twice;
            if (dbKMers >= 0) {
                this.dbKMers[node] = dbKMers;
            }
            this.rho[node] = rho;
            this.meanError[node] = meanError;
        }

        /**
         * Sets the number of reads with at least one k-mer counted, the draws of the intervals.
         *
         * @param reads the reads
         */
        public void setReads(double reads) {
            this.reads = reads;
        }

        /**
         * Sets the contigs of a node, the runs of its k-mers within reads: their number, mean length and
         * standard deviation of the length, in k-mers. They give the run length {@code b = sum l^2 / sum l}
         * of the node, the mean length of the run a hit k-mer lies in.
         *
         * @param node     the node
         * @param contigs  the number of contigs
         * @param mean     their mean length
         * @param stdDev   the standard deviation of their length
         */
        public void setContigs(int node, double contigs, double mean, double stdDev) {
            if (contigs > 0 && mean > 0 && !Double.isNaN(stdDev)) {
                runLength[node] = Math.max(1, (stdDev * stdDev + mean * mean) / mean);
            }
        }

        /**
         * Returns the run length of a node, 1 if its contigs are not known.
         *
         * @param node the node
         * @return the run length
         */
        public double getRunLength(int node) {
            return runLength[node];
        }

        /**
         * Returns the hits at a node.
         *
         * @param node the node
         * @return the hits
         */
        public double getKMers(int node) {
            return kmers[node];
        }
    }

    /**
     * The fitted topics of a sample.
     */
    public static final class Result {
        private final String[] taxIds;
        private final String rootTaxId;
        private final int[] node;
        private final int[] genome;
        private final double[] weight;
        private final double[] depth;
        private final double[] shareBelow;
        private final double errorShare;
        private final double hits;
        private double[] weightLow;
        private double[] weightHigh;
        private double[] abundance;
        private double[] abundanceLow;
        private double[] abundanceHigh;
        private double[] fitPValue;
        // Per topic, the share of its hits without errors that lay on its own row.
        private double[] ownRowShare;

        // The same, with the root behind the arrays: the two differ in their order alone.
        private Result(String[] taxIds, int[] node, int[] genome, double[] weight, double[] depth,
                       double[] shareBelow, String rootTaxId, double errorShare, double hits) {
            this(taxIds, rootTaxId, node, genome, weight, depth, shareBelow, errorShare, hits);
        }

        Result(String[] taxIds, String rootTaxId, int[] node, int[] genome, double[] weight, double[] depth,
               double[] shareBelow, double errorShare, double hits) {
            this.taxIds = taxIds;
            this.rootTaxId = rootTaxId;
            this.node = node;
            this.genome = genome;
            this.weight = weight;
            this.depth = depth;
            this.shareBelow = shareBelow;
            this.errorShare = errorShare;
            this.hits = hits;
        }

        public int getTopics() {
            return node.length;
        }

        /**
         * Returns a copy of this result with the weights of its topics replaced and further topics
         * appended, for a form that does not fit the topics at the ancestors but reads them off the
         * result. The appended topics have no depth, no share below and no interval.
         *
         * @param weights   the weights of the topics of this result, as many as it has
         * @param addTaxIds the tax ids of the topics to append
         * @param addNodes  their nodes
         * @param addWeight their weights
         * @return the result
         */
        Result append(double[] weights, String[] addTaxIds, int[] addNodes, double[] addWeight) {
            int T = node.length;
            int a = addNodes.length;
            String[] ids = Arrays.copyOf(taxIds, T + a);
            int[] nodes = Arrays.copyOf(node, T + a);
            int[] genomes = Arrays.copyOf(genome, T + a);
            double[] w = Arrays.copyOf(weights, T + a);
            double[] d = Arrays.copyOf(depth, T + a);
            double[] sb = Arrays.copyOf(shareBelow, T + a);
            for (int i = 0; i < a; i++) {
                ids[T + i] = addTaxIds[i];
                nodes[T + i] = addNodes[i];
                genomes[T + i] = -1;
                w[T + i] = addWeight[i];
                d[T + i] = Double.NaN;
                sb[T + i] = 0;
            }
            Result res = new Result(ids, nodes, genomes, w, d, sb, rootTaxId, errorShare, hits);
            res.ownRowShare = Arrays.copyOf(ownRowShare, T + a);
            Arrays.fill(res.ownRowShare, T, T + a, 1);
            res.weightLow = grow(weightLow, T + a);
            res.weightHigh = grow(weightHigh, T + a);
            res.abundance = grow(abundance, T + a);
            res.abundanceLow = grow(abundanceLow, T + a);
            res.abundanceHigh = grow(abundanceHigh, T + a);
            res.fitPValue = grow(fitPValue, T + a);
            return res;
        }

        // An array grown to a length, the new entries not a number.
        private double[] grow(double[] v, int len) {
            if (v == null) {
                return null;
            }
            int was = v.length;
            double[] res = Arrays.copyOf(v, len);
            Arrays.fill(res, was, len, Double.NaN);
            return res;
        }

        /** @return the tax id of the node of a topic */
        public String getTaxId(int t) {
            return taxIds[t];
        }

        /** @return the tax id of the root of the tree */
        public String getRootTaxId() {
            return rootTaxId;
        }

        // The topics per tax id of their node, made when first asked for.
        private Map<String, int[]> byTaxId;

        /**
         * Returns the topics at the node with a tax id: one unknown member, or the genomes sitting there.
         *
         * @param taxId the tax id
         * @return the topics, empty if there are none
         */
        public synchronized int[] getTopicsAt(String taxId) {
            if (byTaxId == null) {
                Map<String, List<Integer>> lists = new java.util.HashMap<>();
                for (int t = 0; t < taxIds.length; t++) {
                    lists.computeIfAbsent(taxIds[t], x -> new ArrayList<>()).add(t);
                }
                byTaxId = new java.util.HashMap<>();
                for (Map.Entry<String, List<Integer>> e : lists.entrySet()) {
                    byTaxId.put(e.getKey(), e.getValue().stream().mapToInt(Integer::intValue).toArray());
                }
            }
            int[] res = taxId == null ? null : byTaxId.get(taxId);
            return res == null ? new int[0] : res;
        }

        /** @return the node of a topic: the genome node of a genome, the node of an unknown member */
        public int getNode(int t) {
            return node[t];
        }

        /** @return the genome of a genome topic, -1 for an unknown member */
        public int getGenome(int t) {
            return genome[t];
        }

        public double getWeight(int t) {
            return weight[t];
        }

        public double getDepth(int t) {
            return depth[t];
        }

        /** @return the share of an unknown member's hits below its level, 0 for a genome */
        public double getShareBelow(int t) {
            return shareBelow[t];
        }

        public double getErrorShare() {
            return errorShare;
        }

        /**
         * Returns the p-value of the fit test of a genome topic: whether the hits the fit gives the genome
         * lie along its path as its row says.
         *
         * @param t the topic
         * @return the p-value, {@code NaN} for an unknown member or a topic of weight zero
         */
        public double getFitPValue(int t) {
            return fitPValue[t];
        }

        /** @return the lower bound of the interval of a weight, {@code NaN} without one */
        public double getWeightLow(int t) {
            return weightLow[t];
        }

        /** @return the upper bound of the interval of a weight, {@code NaN} without one */
        public double getWeightHigh(int t) {
            return weightHigh[t];
        }

        /** @return the abundance of a topic, its share of the organisms, {@code NaN} without a hold */
        public double getAbundance(int t) {
            return abundance[t];
        }

        /** @return the lower bound of the interval of an abundance, {@code NaN} without one */
        public double getAbundanceLow(int t) {
            return abundanceLow[t];
        }

        /** @return the upper bound of the interval of an abundance, {@code NaN} without one */
        public double getAbundanceHigh(int t) {
            return abundanceHigh[t];
        }

        public double getHits() {
            return hits;
        }

        /**
         * Returns the share of a topic's hits without errors that lay on its own row, the rest having
         * lain on the field row.
         *
         * @param t the topic
         * @return the share
         */
        public double getOwnRowShare(int t) {
            return ownRowShare[t];
        }
    }

    /**
     * Fits the model to a sample.
     *
     * @param s the counts
     * @return the topics, or {@code null} if the sample has no hits
     */
    public Result fit(Sample s) {
        int n = model.getNodeCount();
        double c = 0;
        for (int i = 0; i < n; i++) {
            c += s.kmers[i];
        }
        if (c <= 0) {
            return null;
        }
        final double C = c;
        double[] dn = new double[n];
        double[] n0 = new double[n];
        double[] n3 = new double[n];
        double[] s3 = new double[n];
        boolean[] act = new boolean[n];
        double sumS3 = 0;
        double sumN3 = 0;
        for (int i = 0; i < n; i++) {
            dn[i] = Math.max(s.dbKMers[i], s.unique[i]);
            n0[i] = dn[i] - s.unique[i];
            n3[i] = Math.max(s.unique[i] - s.once[i] - s.twice[i], 0);
            s3[i] = Math.max(s.kmers[i] - s.once[i] - 2 * s.twice[i], 0);
            act[i] = dn[i] > 0;
            sumS3 += s3[i];
            sumN3 += n3[i];
        }

        // The topics: genomes with hits at their node, then unknown members with hits at their level.
        List<Integer> topicNode = new ArrayList<>();
        List<Integer> topicGenome = new ArrayList<>();
        for (int g = 0; g < model.getGenomeCount(); g++) {
            if (s.kmers[model.getGenomeLeaf(g)] > 0) {
                topicNode.add(model.getGenomeLeaf(g));
                topicGenome.add(g);
            }
        }
        int nG = topicNode.size();
        List<ChannelTopicModel.AncestorRows> ancRows = new ArrayList<>();
        for (int a : withAncestorTopics() ? model.getInner() : new int[0]) {
            double atLevel = 0;
            for (int x : model.getLevel(a)) {
                atLevel += s.kmers[x];
            }
            if (atLevel <= 0) {
                continue;
            }
            ChannelTopicModel.AncestorRows rows = model.getAncestorRows(a);
            if (rows.getUp().sum() <= 0) {
                continue;
            }
            topicNode.add(a);
            topicGenome.add(-1);
            ancRows.add(rows);
        }
        int T = topicNode.size();
        int[] tNode = topicNode.stream().mapToInt(Integer::intValue).toArray();
        int[] tGenome = topicGenome.stream().mapToInt(Integer::intValue).toArray();

        // The spread of a genome: at the first node of its path that has one.
        double[] rhoG = new double[nG];
        double[] eg = new double[nG];
        for (int j = 0; j < nG; j++) {
            rhoG[j] = 1;
            for (int x = tNode[j]; x >= 0; x = model.getParent(x)) {
                if (!Double.isNaN(s.rho[x])) {
                    rhoG[j] = Math.min(1, s.rho[x]);
                    break;
                }
            }
            double m = s.meanError[tNode[j]];
            if (Double.isNaN(m)) {
                eg[j] = Double.NaN;
            } else {
                double eta = Math.min(Math.max(m, 0), 0.99);
                double eb = 1 - Math.pow(1 - eta, 1.0 / k);
                double p1 = k * eb * Math.pow(1 - eb, k - 1);
                eg[j] = p1 * sigma / (1 - eta + p1 * sigma);
            }
        }

        // The share of a topic's hits without errors that stays on its own row.
        final double[] own = ownRowShares(s, tNode, nG, rhoG, C);

        // The entries of the rows without errors: per topic, its nodes with the part at its level and
        // above (ru) and the part below (dl). A genome's row is all ru.
        List<int[]> entNodes = new ArrayList<>();
        List<double[]> entRu = new ArrayList<>();
        List<double[]> entDl = new ArrayList<>();
        ChannelTopicModel.Row[] errRows = new ChannelTopicModel.Row[T];
        boolean[] hasDL = new boolean[T];
        double[] ownShare = new double[nG];
        for (int t = 0; t < T; t++) {
            if (t < nG) {
                ChannelTopicModel.Row genomeRow = model.getGenomeRow(tGenome[t]);
                ChannelTopicModel.Row row = cleanRow(s, tGenome[t]);
                int[] nodes = new int[row.size()];
                double[] ru = new double[row.size()];
                for (int q = 0; q < row.size(); q++) {
                    nodes[q] = row.node(q);
                    ru[q] = row.sum() > 0 ? row.value(q) / row.sum() : 0;
                }
                // The depth of a genome topic is that of the k-mers it carries at its own node: its
                // hits there over them, which is the share of the genome's own row at the node.
                ownShare[t] = genomeRow.sum() > 0 ? genomeRow.get(tNode[t]) / genomeRow.sum() : 0;
                entNodes.add(nodes);
                entRu.add(ru);
                entDl.add(new double[nodes.length]);
                errRows[t] = fieldRow(s, tGenome[t]);
            } else {
                ChannelTopicModel.AncestorRows rows = ancRows.get(t - nG);
                ChannelTopicModel.Row up = levelBlock(rows.getUp(), model.getLevel(tNode[t]), s.kmers);
                ChannelTopicModel.Row down = ancestorRowBelow(rows.getDown());
                int[] nodes = new int[up.size() + down.size()];
                double[] ru = new double[nodes.length];
                double[] dl = new double[nodes.length];
                // The two parts lie on disjoint nodes.
                for (int q = 0; q < up.size(); q++) {
                    nodes[q] = up.node(q);
                    ru[q] = up.value(q);
                }
                for (int q = 0; q < down.size(); q++) {
                    nodes[up.size() + q] = down.node(q);
                    dl[up.size() + q] = down.value(q);
                }
                hasDL[t] = down.sum() > 0;
                entNodes.add(nodes);
                entRu.add(ru);
                entDl.add(dl);
                errRows[t] = rows.getErrors();
            }
        }
        // Flat entries, grouped by node.
        int E = 0;
        for (int[] nodes : entNodes) {
            E += nodes.length;
        }
        int[] eTopic = new int[E];
        int[] eNode = new int[E];
        double[] eRu = new double[E];
        double[] eDl = new double[E];
        int[] count = new int[n + 1];
        for (int t = 0; t < T; t++) {
            for (int x : entNodes.get(t)) {
                count[x + 1]++;
            }
        }
        for (int i = 0; i < n; i++) {
            count[i + 1] += count[i];
        }
        int[] start = count.clone();
        int[] fill = count.clone();
        for (int t = 0; t < T; t++) {
            int[] nodes = entNodes.get(t);
            for (int q = 0; q < nodes.length; q++) {
                int e = fill[nodes[q]]++;
                eTopic[e] = t;
                eNode[e] = nodes[q];
                eRu[e] = entRu.get(t)[q];
                eDl[e] = entDl.get(t)[q];
            }
        }

        // Genome topics per node, unknown member per node, for the prior from the spread.
        int[] topicAt = new int[n];
        Arrays.fill(topicAt, -1);
        List<List<Integer>> genomesAt = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            genomesAt.add(null);
        }
        for (int t = 0; t < T; t++) {
            if (t < nG) {
                if (genomesAt.get(tNode[t]) == null) {
                    genomesAt.set(tNode[t], new ArrayList<>());
                }
                genomesAt.get(tNode[t]).add(t);
            } else {
                topicAt[tNode[t]] = t;
            }
        }

        double e = givenErrorShare >= 0 ? givenErrorShare : 0.001;
        double[] v = new double[T];
        double[] th = new double[T];
        double[] lam = new double[T];
        double[] pen = new double[T];
        Arrays.fill(th, 1.0 / T);
        Arrays.fill(lam, Math.max(1, sumS3 / Math.max(sumN3, 1)));
        for (int t = 0; t < T; t++) {
            v[t] = hasDL[t] ? 0.015 : 0;
            if (t < nG) {
                pen[t] = tau * C * (1 - rhoG[t]);
            }
        }
        double[] cw = new double[n];
        for (int i = 0; i < n; i++) {
            cw[i] = classWeight(i, s);
        }
        double[] w = new double[n];
        double[] rn = new double[n];
        double[] r0 = new double[E];
        double[] mu = new double[E];
        double[] mue = new double[n];
        double[] hitsE = new double[n];
        double[] hits = new double[E];
        double[] carried = new double[E];
        int[] bottomUp = model.getBottomUp();

        for (int it = 0; it < iterations; it++) {
            // The prior from the spread of the unknown members: rho from the nodes below, weighted.
            for (int i : bottomUp) {
                List<Integer> gs = genomesAt.get(i);
                if (gs != null) {
                    double sw = 0;
                    double sr = 0;
                    for (int t : gs) {
                        sw += th[t];
                        sr += th[t] * rhoG[t];
                    }
                    w[i] = sw;
                    rn[i] = sw > 0 ? sr / sw : rhoG[gs.get(0)];
                    continue;
                }
                int[] kids = model.getKids(i);
                w[i] = 0;
                rn[i] = 0;
                if (kids.length == 0) {
                    continue;
                }
                double sm = 0;
                double sr = 0;
                for (int kid : kids) {
                    sm += w[kid];
                    sr += w[kid] * rn[kid];
                }
                rn[i] = sm > 0 ? sr / sm : 0;
                int t = topicAt[i];
                if (t >= 0) {
                    w[i] = th[t];
                    pen[t] = tau * C * (1 - rn[i]);
                } else {
                    w[i] = sm;
                }
            }
            // Expected hits.
            for (int q = 0; q < E; q++) {
                int t = eTopic[q];
                r0[q] = (1 - v[t]) * eRu[q] + v[t] * eDl[q];
                mu[q] = (1 - e) * own[t] * th[t] * C * r0[q];
            }
            Arrays.fill(mue, 0);
            for (int t = 0; t < T; t++) {
                ChannelTopicModel.Row re = errRows[t];
                double f = fieldShare(e, own[t]) * th[t] * C;
                for (int q = 0; q < re.size(); q++) {
                    mue[re.node(q)] += f * re.value(q);
                }
            }
            // E step per node.
            Arrays.fill(hitsE, 0);
            Arrays.fill(hits, 0);
            Arrays.fill(carried, 0);
            for (int i = 0; i < n; i++) {
                if (!act[i]) {
                    continue;
                }
                int from = start[i];
                int to = start[i + 1];
                if (to == from && mue[i] <= 0 && s.kmers[i] <= 0) {
                    continue;
                }
                eStep(i, from, to, eTopic, mu, lam, dn[i], mue[i], s.once[i], s.twice[i], s3[i], n0[i], n3[i],
                        hits, carried, hitsE);
                settle(i, from, to, eTopic, nG, mu, hits, hitsE, own);
            }
            // Hits per topic, the error hits back to the topics by their share of the error rows.
            double[] H = new double[T];
            double[] sumHits = new double[T];
            double[] sumCarried = new double[T];
            double[] nL = new double[T];
            double[] nU = new double[T];
            for (int q = 0; q < E; q++) {
                int t = eTopic[q];
                H[t] += hits[q];
                sumHits[t] += hits[q];
                sumCarried[t] += carried[q];
                if (eDl[q] > 0) {
                    nL[t] += hits[q];
                }
                if (eRu[q] > 0) {
                    nU[t] += hits[q];
                }
            }
            double totalE = 0;
            for (int i = 0; i < n; i++) {
                totalE += hitsE[i];
            }
            double[] travelled = new double[T];
            for (int t = 0; t < T; t++) {
                ChannelTopicModel.Row re = errRows[t];
                double f = fieldShare(e, own[t]) * th[t] * C;
                double add = 0;
                for (int q = 0; q < re.size(); q++) {
                    int x = re.node(q);
                    if (hitsE[x] > 0) {
                        add += re.value(q) * hitsE[x] / Math.max(mue[x], TINY);
                    }
                }
                H[t] += f * add;
                // Of the hits on the field row only the errors count for the error share, not what the
                // topic's own row did not keep.
                if (own[t] < 1) {
                    travelled[t] = f * add * (1 - e / Math.max(fieldShare(e, own[t]), TINY));
                    totalE -= travelled[t];
                }
            }
            totalE = Math.max(totalE, 0);
            // Depths: an unknown member's hits over its carried k-mers; a genome carries its own node in
            // full, so its depth is its hits there over the node's k-mers.
            for (int t = 0; t < T; t++) {
                if (t < nG) {
                    double atOwn = (1 - e) * own[t] * th[t] * C * ownShare[t] / Math.max(dn[tNode[t]], 1);
                    lam[t] = Math.max(atOwn, 1e-3);
                } else {
                    if (sumCarried[t] > 0) {
                        lam[t] = sumHits[t] / Math.max(sumCarried[t], TINY);
                    }
                    lam[t] = Math.max(lam[t], 1e-3);
                }
            }
            // The share below the level.
            double ps = tauV * C;
            for (int t = nG; t < T; t++) {
                v[t] = hasDL[t] ? (nL[t] + ps / 2) / Math.max(nL[t] + nU[t] + ps, TINY) : 0;
            }
            th = weights(H, pen, carried, lam, r0, eTopic, eNode, dn, act, e, C, nG, T, cw);
            // The error share, with its prior.
            double sw = 0;
            double se = 0;
            for (int j = 0; j < nG; j++) {
                if (!Double.isNaN(eg[j])) {
                    double wq = th[j] * rhoG[j];
                    sw += wq;
                    se += wq * eg[j];
                }
            }
            if (sw > 0) {
                double psE = tau * C;
                e = Math.min(0.5, (totalE + psE * se / sw) / (C + psE));
            } else {
                e = Math.min(0.5, totalE / C);
            }
            if (givenErrorShare >= 0) {
                e = givenErrorShare;
            }
            updateOwnRowShares(own, sumHits, travelled, nG, C);
        }
        String[] taxIds = new String[T];
        for (int t = 0; t < T; t++) {
            taxIds[t] = model.getNode(tNode[t]).getTaxId();
        }
        String root = null;
        for (int i = 0; i < n && root == null; i++) {
            if (model.getParent(i) < 0) {
                root = model.getNode(i).getTaxId();
            }
        }
        Result result = new Result(taxIds, root, tNode, tGenome, th, lam, v, e, C);
        result.ownRowShare = own;
        // The rows with errors at the fitted shares: psi = (1 - e) psi_0 + e psi_e.
        for (int q = 0; q < E; q++) {
            int t = eTopic[q];
            r0[q] = (1 - v[t]) * eRu[q] + v[t] * eDl[q];
        }
        intervals(result, s, eTopic, eNode, r0, errRows, e, tNode, own);
        fitTests(result, s, eTopic, eRu, hits, nG);
        return result;
    }

    // The fit test of every genome topic (Equation smoothyfit of the paper): the hits the last E step gave
    // the genome at the nodes of its path against its row, by the G statistic with as many degrees of
    // freedom as its path has nodes with k-mers, less one. The k-mers of a read enter together, so the
    // draws are the reads of the genome, R theta, not its hits: G is divided by the hits per read.
    private void fitTests(Result result, Sample s, int[] eTopic, double[] eRu, double[] hits, int nG) {
        int T = result.getTopics();
        result.fitPValue = new double[T];
        Arrays.fill(result.fitPValue, Double.NaN);
        double[] n = new double[nG];
        int[] cells = new int[nG];
        for (int q = 0; q < eTopic.length; q++) {
            int t = eTopic[q];
            if (t < nG && eRu[q] > 0) {
                n[t] += hits[q];
                cells[t]++;
            }
        }
        double[] g = new double[nG];
        for (int q = 0; q < eTopic.length; q++) {
            int t = eTopic[q];
            if (t < nG && eRu[q] > 0 && hits[q] > 0 && n[t] > 0) {
                g[t] += 2 * hits[q] * Math.log(hits[q] / (n[t] * eRu[q]));
            }
        }
        for (int t = 0; t < nG; t++) {
            double reads = s.reads * result.weight[t];
            if (result.weight[t] <= 0 || n[t] <= 0 || cells[t] < 2 || reads <= 0) {
                continue;
            }
            double perRead = Math.max(1, n[t] / reads);
            double stat = Math.max(0, g[t] / perRead);
            result.fitPValue[t] = 1 - new ChiSquaredDistribution(null, cells[t] - 1).cumulativeProbability(stat);
        }
    }

    /**
     * Returns the independent draws at a node for the interval of the weights. Here the reads, of which
     * the fit expects the share {@code q} at the node: {@code R q}, as in Equation smoothyinfo of the
     * paper.
     *
     * @param node the node
     * @param q    the share of the counts the fit expects at the node
     * @param s    the sample
     * @param allQ the shares of all nodes
     * @return the draws
     */
    protected double draws(int node, double q, Sample s, double[] allQ) {
        return s.reads * q;
    }

    /**
     * Returns the independent draws of the whole sample, for the constraint that the weights sum to one.
     * Here the reads.
     *
     * @param q the share of the counts the fit expects per node
     * @param s the sample
     * @return the draws
     */
    protected double totalDraws(double[] q, Sample s) {
        return s.reads;
    }

    /**
     * Returns the weight of a node's carried and not carried k-mers in the weights of the unknown
     * members. Here one: every k-mer counts.
     *
     * @param node the node
     * @param s    the sample
     * @return the weight
     */
    protected double classWeight(int node, Sample s) {
        return 1;
    }

    // The level of an unknown member as one block: what its row puts on its level (the node and the nodes
    // Genestrip-FT inserted below it) stays, but it is spread over the nodes of the level as the sample's
    // hits are, not as the mean of the members. A level of one node, as in Genestrip, is left as it is.
    private ChannelTopicModel.Row levelBlock(ChannelTopicModel.Row up, int[] level, double[] hits) {
        if (level == null || level.length < 2) {
            return up;
        }
        double mass = 0;
        double sum = 0;
        for (int x : level) {
            mass += up.get(x);
            sum += hits[x];
        }
        if (sum <= 0 || mass <= 0) {
            return up;
        }
        it.unimi.dsi.fastutil.ints.Int2DoubleOpenHashMap map = new it.unimi.dsi.fastutil.ints.Int2DoubleOpenHashMap();
        for (int q = 0; q < up.size(); q++) {
            map.put(up.node(q), up.value(q));
        }
        for (int x : level) {
            map.remove(x);
            if (hits[x] > 0) {
                map.put(x, mass * hits[x] / sum);
            }
        }
        return new ChannelTopicModel.Row(map);
    }

    /**
     * Updates, after an iteration, the share of each topic's hits without errors that lies on its own
     * row. They stay as they are here.
     *
     * @param own       the shares, changed in place
     * @param ownHits   the hits the iteration gave each topic on its own row
     * @param travelled the hits it gave each topic on the field row that are not errors
     * @param nG        the number of the topics that are genomes, the first ones
     * @param c         the hits of the sample
     */
    protected void updateOwnRowShares(double[] own, double[] ownHits, double[] travelled, int nG, double c) {
    }

    /**
     * Returns the share of a topic's hits that lies on the field row: its errors, and what its own row
     * does not keep.
     *
     * @param e   the error share of the sample
     * @param own the share of the hits without errors that lies on the topic's own row
     * @return the share
     */
    protected double fieldShare(double e, double own) {
        return e + (1 - e) * (1 - own);
    }

    // The intervals of the weights by the Fisher information over the reads (Equations smoothyinfo and
    // smoothyci of the paper), and the abundances theta / E with intervals by the delta method.
    private void intervals(Result result, Sample s, int[] eTopic, int[] eNode, double[] r0,
                           ChannelTopicModel.Row[] errRows, double e, int[] tNode, double[] own) {
        int T = result.getTopics();
        double[] th = result.weight;
        result.weightLow = new double[T];
        result.weightHigh = new double[T];
        result.abundance = new double[T];
        result.abundanceLow = new double[T];
        result.abundanceHigh = new double[T];
        Arrays.fill(result.weightLow, Double.NaN);
        Arrays.fill(result.weightHigh, Double.NaN);
        Arrays.fill(result.abundanceLow, Double.NaN);
        Arrays.fill(result.abundanceHigh, Double.NaN);
        // The abundances.
        double[] hold = new double[T];
        double wsum = 0;
        for (int t = 0; t < T; t++) {
            hold[t] = model.getHold(tNode[t]);
            if (th[t] > 0 && hold[t] > 0) {
                wsum += th[t] / hold[t];
            }
        }
        for (int t = 0; t < T; t++) {
            result.abundance[t] = th[t] <= 0 ? 0 : hold[t] > 0 && wsum > 0 ? th[t] / hold[t] / wsum : Double.NaN;
        }
        // The kept topics and their rows with errors.
        int[] keep = new int[T];
        Arrays.fill(keep, -1);
        int K = 0;
        for (int t = 0; t < T; t++) {
            if (th[t] > 0) {
                keep[t] = K++;
            }
        }
        if (K == 0 || s.reads <= 0) {
            return;
        }
        int n = model.getNodeCount();
        List<it.unimi.dsi.fastutil.ints.Int2DoubleOpenHashMap> psi = new ArrayList<>();
        for (int j = 0; j < K; j++) {
            psi.add(new it.unimi.dsi.fastutil.ints.Int2DoubleOpenHashMap());
        }
        for (int q = 0; q < eTopic.length; q++) {
            int j = keep[eTopic[q]];
            if (j >= 0 && r0[q] > 0) {
                psi.get(j).addTo(eNode[q], (1 - e) * own[eTopic[q]] * r0[q]);
            }
        }
        for (int t = 0; t < T; t++) {
            int j = keep[t];
            if (j < 0) {
                continue;
            }
            ChannelTopicModel.Row re = errRows[t];
            for (int q = 0; q < re.size(); q++) {
                if (re.value(q) > 0) {
                    psi.get(j).addTo(re.node(q), fieldShare(e, own[t]) * re.value(q));
                }
            }
        }
        double[] qn = new double[n];
        int[] keptTopic = new int[K];
        for (int t = 0; t < T; t++) {
            if (keep[t] >= 0) {
                keptTopic[keep[t]] = t;
            }
        }
        Map<Integer, List<double[]>> byNode = new java.util.HashMap<>();
        for (int j = 0; j < K; j++) {
            for (it.unimi.dsi.fastutil.ints.Int2DoubleMap.Entry en : psi.get(j).int2DoubleEntrySet()) {
                int x = en.getIntKey();
                qn[x] += th[keptTopic[j]] * en.getDoubleValue();
                byNode.computeIfAbsent(x, y -> new ArrayList<>()).add(new double[] { j, en.getDoubleValue() });
            }
        }
        double[][] info = new double[K][K];
        for (Map.Entry<Integer, List<double[]>> en : byNode.entrySet()) {
            double qx = qn[en.getKey()];
            if (qx <= 0) {
                continue;
            }
            double dx = draws(en.getKey(), qx, s, qn);
            List<double[]> list = en.getValue();
            for (double[] a : list) {
                for (double[] b : list) {
                    info[(int) a[0]][(int) b[0]] += dx * a[1] * b[1] / (qx * qx);
                }
            }
        }
        double total = totalDraws(qn, s);
        double[][] inv = invert(info);
        if (inv == null) {
            return;
        }
        for (int j = 0; j < K; j++) {
            int t = keptTopic[j];
            double var = inv[j][j] - th[t] * th[t] / total;
            if (var >= 0) {
                double sd = Math.sqrt(var);
                result.weightLow[t] = Math.max(0, th[t] - z * sd);
                result.weightHigh[t] = Math.min(1, th[t] + z * sd);
            }
        }
        // The abundance a = (theta / E) / W with W = sum theta / E: its gradient in theta is
        // (delta - a) / (E W); the term theta theta^T / R of the covariance drops out against it.
        if (wsum <= 0) {
            return;
        }
        double[] u = new double[K];
        for (int j = 0; j < K; j++) {
            int t = keptTopic[j];
            if (hold[t] <= 0 || Double.isNaN(result.abundance[t])) {
                continue;
            }
            double a = result.abundance[t];
            boolean ok = true;
            for (int i = 0; i < K; i++) {
                int ti = keptTopic[i];
                if (hold[ti] <= 0) {
                    ok = false;
                    break;
                }
                u[i] = ((i == j ? 1 : 0) - a) / (hold[ti] * wsum);
            }
            if (!ok) {
                continue;
            }
            double var = 0;
            for (int i = 0; i < K; i++) {
                double row = 0;
                for (int l = 0; l < K; l++) {
                    row += inv[i][l] * u[l];
                }
                var += u[i] * row;
            }
            if (var >= 0) {
                double sd = Math.sqrt(var);
                result.abundanceLow[t] = Math.max(0, a - z * sd);
                result.abundanceHigh[t] = Math.min(1, a + z * sd);
            }
        }
    }

    // The inverse of a matrix by Gauss-Jordan elimination with partial pivoting, null if it is singular.
    private double[][] invert(double[][] m) {
        int n = m.length;
        double[][] a = new double[n][2 * n];
        double scale = 0;
        for (int i = 0; i < n; i++) {
            System.arraycopy(m[i], 0, a[i], 0, n);
            a[i][n + i] = 1;
            for (int j = 0; j < n; j++) {
                scale = Math.max(scale, Math.abs(m[i][j]));
            }
        }
        for (int c = 0; c < n; c++) {
            int p = c;
            for (int r = c + 1; r < n; r++) {
                if (Math.abs(a[r][c]) > Math.abs(a[p][c])) {
                    p = r;
                }
            }
            if (Math.abs(a[p][c]) <= 1e-12 * scale) {
                return null;
            }
            double[] tmp = a[c];
            a[c] = a[p];
            a[p] = tmp;
            double d = a[c][c];
            for (int j = 0; j < 2 * n; j++) {
                a[c][j] /= d;
            }
            for (int r = 0; r < n; r++) {
                if (r != c && a[r][c] != 0) {
                    double f = a[r][c];
                    for (int j = 0; j < 2 * n; j++) {
                        a[r][j] -= f * a[c][j];
                    }
                }
            }
        }
        double[][] res = new double[n][n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(a[i], n, res[i], 0, n);
        }
        return res;
    }

    // The E step at a node: assigns the hits and the carried k-mers of the classes to the components,
    // the topics with entries at the node and the errors.
    private void eStep(int i, int from, int to, int[] eTopic, double[] mu, double[] lam, double d, double mue,
                       double h1, double h2, double s3, double n0, double n3, double[] hits, double[] carried,
                       double[] hitsE) {
        int m = to - from + 1;
        double[] b = new double[m];
        double[] lt = new double[m];
        for (int q = from; q < to; q++) {
            int j = q - from;
            double l = lam[eTopic[q]];
            double bb = mu[q] / (l * d);
            if (bb > 1) {
                lt[j] = mu[q] / d;
                b[j] = 1;
            } else {
                lt[j] = l;
                b[j] = bb;
            }
        }
        b[m - 1] = 1;
        lt[m - 1] = mue / d;
        double[] ex = new double[m];
        double[] p0 = new double[m];
        double[] q1 = new double[m];
        double[] q2 = new double[m];
        double[] r1 = new double[m];
        double[] r2 = new double[m];
        double lp0 = 0;
        double S1 = 0;
        double S2 = 0;
        double Q1 = 0;
        for (int j = 0; j < m; j++) {
            ex[j] = Math.exp(-lt[j]);
            p0[j] = 1 - b[j] + b[j] * ex[j];
            q1[j] = b[j] * lt[j] * ex[j];
            q2[j] = q1[j] * lt[j] / 2;
            double p = Math.max(p0[j], TINY);
            lp0 += Math.log(p);
            r1[j] = q1[j] / p;
            r2[j] = q2[j] / p;
            S1 += r1[j];
            S2 += r2[j];
            Q1 += r1[j] * r1[j];
        }
        double A0 = Math.exp(lp0);
        double P0 = A0;
        double P1 = A0 * S1;
        double P2 = A0 * (S2 + (S1 * S1 - Q1) / 2);
        double P3 = Math.max(1 - P0 - P1 - P2, TINY);
        double[] y3 = new double[m];
        double[] y1 = new double[m];
        double[] y2 = new double[m];
        double[] z = new double[m];
        double m3 = 0;
        for (int j = 0; j < m; j++) {
            double ar = A0 / Math.max(p0[j], TINY);
            double R1 = S1 - r1[j];
            double R2 = (S2 - r2[j]) + (R1 * R1 - (Q1 - r1[j] * r1[j])) / 2;
            double pr0 = ar;
            double pr1 = ar * R1;
            double pr2 = ar * R2;
            double ey = b[j] * lt[j];
            y1[j] = q1[j] * pr0 / Math.max(P1, TINY);
            y2[j] = (q1[j] * pr1 + 2 * q2[j] * pr0) / Math.max(P2, TINY);
            y3[j] = Math.max(ey - P1 * y1[j] - P2 * y2[j], 0) / P3;
            m3 += y3[j];
            double z0 = b[j] * ex[j] * pr0 / Math.max(P0, TINY);
            double z1 = (b[j] * ex[j] * pr1 + q1[j] * pr0) / Math.max(P1, TINY);
            double z2 = (b[j] * ex[j] * pr2 + q1[j] * pr1 + q2[j] * pr0) / Math.max(P2, TINY);
            double z3 = Math.max(b[j] - P0 * z0 - P1 * z1 - P2 * z2, 0) / P3;
            z[j] = n0 * z0 + h1 * z1 + h2 * z2 + n3 * z3;
        }
        m3 = Math.max(m3, TINY);
        for (int j = 0; j < m; j++) {
            double h = h1 * y1[j] + h2 * y2[j] + s3 * y3[j] / m3;
            if (j < m - 1) {
                hits[from + j] = h;
                carried[from + j] = z[j];
            } else {
                hitsE[i] = h;
            }
        }
    }

    // The weights from the whole likelihood: the hits of a topic as in the topic model, and for an
    // unknown member also its channel, b = theta a at every node, a = (1 - e) C psi / (lambda D), with
    // K of the D k-mers carried (binomial), the empty nodes included. A genome topic's cover does not
    // depend on its weight, since its depth grows with it. Maximised under sum theta = 1 with a Lagrange
    // multiplier nu: per topic (H + sum K - pen) / theta - sum (D - K) a / (1 - theta a) = nu.
    private double[] weights(double[] H, double[] pen, double[] carried, double[] lam, double[] r0, int[] eTopic,
                             int[] eNode, double[] dn, boolean[] act, double e, double C, int nG, int T,
                             double[] cw) {
        double[] A = new double[T];
        double sumA = 0;
        for (int t = 0; t < T; t++) {
            A[t] = Math.max(H[t] - pen[t], 0);
            sumA += A[t];
        }
        int E = eTopic.length;
        double[] a = new double[E];
        double[] dk = new double[E];
        double[] aa = A.clone();
        double[] ka = new double[T];
        double[] lim = new double[T];
        Arrays.fill(lim, Double.POSITIVE_INFINITY);
        double sumKa = 0;
        for (int q = 0; q < E; q++) {
            int t = eTopic[q];
            int x = eNode[q];
            if (t < nG || !act[x] || dn[x] <= 0 || r0[q] <= 0) {
                continue;
            }
            a[q] = (1 - e) * C * r0[q] / (lam[t] * dn[x]);
            ka[t] += cw[x] * carried[q];
            dk[q] = cw[x] * Math.max(dn[x] - carried[q], 0);
            if (dk[q] > 1e-9) {
                lim[t] = Math.min(lim[t], 1 / a[q]);
            }
        }
        for (int t = nG; t < T; t++) {
            if (A[t] > 0) {
                aa[t] += ka[t];
            }
            sumKa += ka[t];
            lim[t] = Math.min(lim[t] * (1 - 1e-9), 1);
        }
        double lo = 1e-6;
        double hi = Math.max(sumA + sumKa, 1) * 1e3;
        double[] th = null;
        for (int step = 0; step < 45; step++) {
            double nu = Math.sqrt(lo * hi);
            th = thetaOf(nu, A, aa, a, dk, eTopic, lim, nG, T);
            double sum = 0;
            for (double x : th) {
                sum += x;
            }
            if (sum > 1) {
                lo = nu;
            } else {
                hi = nu;
            }
        }
        th = thetaOf(Math.sqrt(lo * hi), A, aa, a, dk, eTopic, lim, nG, T);
        double sum = 0;
        for (double x : th) {
            sum += x;
        }
        if (sum > 0) {
            for (int t = 0; t < T; t++) {
                th[t] /= sum;
            }
        }
        return th;
    }

    private double[] thetaOf(double nu, double[] A, double[] aa, double[] a, double[] dk, int[] eTopic, double[] lim,
                             int nG, int T) {
        double[] th = new double[T];
        for (int t = 0; t < nG; t++) {
            th[t] = Math.min(A[t] / nu, 1);
        }
        double[] lo = new double[T];
        double[] hi = lim.clone();
        double[] g = new double[T];
        for (int step = 0; step < 40; step++) {
            for (int t = nG; t < T; t++) {
                double mid = (lo[t] + hi[t]) / 2;
                g[t] = aa[t] / Math.max(mid, TINY) - nu;
            }
            for (int q = 0; q < a.length; q++) {
                int t = eTopic[q];
                if (a[q] > 0) {
                    double mid = (lo[t] + hi[t]) / 2;
                    g[t] -= dk[q] * a[q] / Math.max(1 - mid * a[q], TINY);
                }
            }
            for (int t = nG; t < T; t++) {
                double mid = (lo[t] + hi[t]) / 2;
                if (g[t] > 0) {
                    lo[t] = mid;
                } else {
                    hi[t] = mid;
                }
            }
        }
        for (int t = nG; t < T; t++) {
            th[t] = aa[t] > 0 ? (lo[t] + hi[t]) / 2 : 0;
        }
        return th;
    }
}
