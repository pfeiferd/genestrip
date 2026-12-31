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
package org.metagene.genestrip.gdist;

import java.io.PrintStream;
import java.lang.annotation.Annotation;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.gdist.jaccard.TreeMethod;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.make.ConfigKey;
import org.metagene.genestrip.make.ConfigParamInfo;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The configuration keys of the genome distribution extension (gdist).
 */
public enum GDistConfigKey implements ConfigKey {
    /** The rank at which the genome distribution is measured. */
    @MDDescription("The rank at which the genome distribution is measured, `SPECIES` by default. One genome is laid out per node of that rank: its reference genome according to RefSeq's assembly summary among the genomes at or below the node, otherwise the longest of them. Every *k*-mer of that genome the database holds at the node or below gets a part, and a read counts in the node's histogram. Near-identical genomes leave little or nothing at their own data or genome nodes, as the update moves what they share up; at the species it is there to be measured. A data or genome node without a node of that rank above it is measured on its own. Changing it needs `gddb` to run again.")
    GD_RANK("rank", new GSConfigKey.RankConfigParamInfo(Rank.SPECIES),
            GDistGoalKey.GD_LAYOUT, GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE,
            GDistGoalKey.GDFT_DB, GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH),
    /** The number of equal parts a genome is divided into. */
    @MDDescription("The number of equal parts a genome is divided into for the histograms of `gdmatch`. A *k*-mer's part is stored in one byte per stored *k*-mer, which holds up to 254 parts. The default 240 is close to that and divides into 120, 80, 60, 48, 40, 30, 24, 20, 16, 15, 12, 10, 8, 6, 5, 4, 3 or 2 parts, so the histograms can be coarsened evenly. Changing it needs `gddb` to run again.")
    GD_BINS("bins", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 240),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** Whether the positions are computed and stored. */
    @MDDescription("Whether `gddb` and `gdftdb` compute and store the positions and the *k*-mers per part, which `gdmatch` and `gdftmatch` need.")
    GD_POSITIONS("positions", new ConfigParamInfo.BooleanConfigParamInfo(true),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** Whether the rows of the topic model are computed and stored. */
    @MDDescription("Whether `gddb` and `gdftdb` compute and store the rows of the topic model: per genome the update considered, its *k*-mers per node of the database. It makes the pass of `gdcompute` read every genome in the update's scope and look up all its *k*-mers, as the update does; turned off, the pass forms *k*-mers only for the genomes laid out for the positions.")
    GD_TOPIC_ROWS("topicRows", new ConfigParamInfo.BooleanConfigParamInfo(true),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** The number of coarse parts the column rho of gdmatch is computed on. */
    @MDDescription("The number of parts the histogram of a data or genome node is coarsened to for the column `genome distribution rho` of `gdmatch`: `1 / sum_j (p_j^2 / pi_j)`, with `p_j` the share of the reads in part `j` of the coarsened histogram and `pi_j` the share of the node's *k*-mers there. Part `b` of `gd.bins` falls into part `b * gd.rhoParts / gd.bins`, so the parts stay equal where `gd.rhoParts` divides `gd.bins`. A few reads cannot cover more parts than they are, so the number of parts sets how many reads a genome needs to reach a given `rho`: about `rho` times the parts its *k*-mers cover. Values above `gd.bins` are taken as `gd.bins`.")
    GD_RHO_PARTS("rhoParts", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 24),
            GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH),
    /** The most genomes gdjaccard computes a field for. */
    @MDDescription("The most genomes `gdjaccard` computes a Jaccard field for. The field holds five bytes per pair of genomes, about 250 MB for 10000 genomes; with more genomes than this the goal fails instead.")
    GD_JACCARD_MAX_GENOMES("jaccardMaxGenomes", new ConfigParamInfo.IntConfigParamInfo(2, 60000, 10000),
            GDistGoalKey.GD_JACCARD),
    /** Which tree the branch lengths are fitted to. */
    @MDDescription("Which database's tree `gdbranchfit`, `gdbranchfitsvg` and `gdplacementcsv` fit the branch lengths to: that of the database itself (`DB`), of the refined one of Genestrip-FT (`FTDB`, i.e. `loadftdb`) or of the one built on the tree estimated from the distances (`JACCARD_TREE_DB`, i.e. `loadgdjaccardtreedb`). Only the database chosen is loaded. On every one of them the system is overdetermined and the residuals say how tree-like the distances are; on `DB` and `FTDB` they also say something the distances did not go into, the tree being no product of them, whereas on `JACCARD_TREE_DB` the tree is, and what the fit adds there are the branch lengths that tree has none of.")
    GD_BRANCH_FIT_TREE("branchFitTree", new BranchFitTreeConfigParamInfo(BranchFitTree.DB),
            GDistGoalKey.GD_BRANCH_FIT, GDistGoalKey.GD_BRANCH_FIT_SVG, GDistGoalKey.GD_PLACEMENT_CSV),
    /** Whether the exact Jaccard index is taken instead of the estimate. */
    @MDDescription("Whether `gdjaccardtree`, `gdbranchfit`, `gdbranchfitsvg` and `gdplacementcsv` take the exact Jaccard index of every pair, as `gdtruejaccardcsv` computes it, instead of the estimate of `gdjaccard`. For evaluation: the same tree fitted to both says how much of the residual belongs to the estimate rather than to the sequences not being tree-like, and a tree clustered from the exact indices says the same of the topology --- with the database of `gdjaccardtreedb` and its quality following from it, so that the exact indices need no goals of their own. Off, `gdtruejaccardcsv` is not made.")
    GD_EXACT_JACCARD("exactJaccard", new ConfigParamInfo.BooleanConfigParamInfo(false),
            GDistGoalKey.GD_JACCARD_TREE, GDistGoalKey.GD_BRANCH_FIT, GDistGoalKey.GD_BRANCH_FIT_SVG,
            GDistGoalKey.GD_PLACEMENT_CSV),
    /** Whether gdbranchfit weights the pairs by how much of each was counted. */
    @MDDescription("Whether `gdbranchfit` weights each pair by the reciprocal variance its Jaccard index carries into the distance, rather than weighting every pair alike. What is known of that variance is how much of the pair was counted at its meeting node and how much estimated above it, which `gdjaccardcsv` reports as `meeting node`: the relative error of the index is taken as `gd.branchFitEstimatedError` for a pair estimated throughout, half of it where a share of a subtree was taken, and a tenth where the pair was counted, and the distance inherits it through its derivative in the index. A model of the error and not a measurement of it, but one that orders the pairs as they ought to be ordered.")
    GD_BRANCH_FIT_WEIGHTED("branchFitWeighted", new ConfigParamInfo.BooleanConfigParamInfo(false),
            GDistGoalKey.GD_BRANCH_FIT),
    /** The relative error of an estimated Jaccard index, for the weights of gdbranchfit. */
    @MDDescription("The relative error assumed of a Jaccard index arrived at by estimation throughout, which `gd.branchFitWeighted` turns into the weight of the pair. Without that option it is not used.")
    GD_BRANCH_FIT_ESTIMATED_ERROR("branchFitEstimatedError", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0.1, true),
            GDistGoalKey.GD_BRANCH_FIT),

    /** The least Jaccard index of a pair gdjaccardcsv writes. */
    @MDDescription("The least Jaccard index of a pair of genomes that `gdjaccardcsv` writes.")
    GD_JACCARD_CSV_MIN("jaccardCSVMin", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0),
            GDistGoalKey.GD_JACCARD_CSV, GDistGoalKey.GD_TRUE_JACCARD_CSV),

    /** Whether gdmatch and gdftmatch write the fit of the topic model. */
    @MDDescription("Whether `gdmatch` and `gdftmatch` write the fit of the topic model with binomial channels (`gdtopics`, `gdfttopics`) as the columns from `topic weight` to `topic error share` (see `gdmatch`); otherwise these stay empty. The fit needs the rows of the topic model (`gd.topicRows`), genome nodes (`genomeNodes`), the Jaccard field of `gdjaccard`, which in turn needs the *k*-mer index of Genestrip-FT, and `kmerHitCounterBits=2`.")
    GD_TOPICS("topics", new ConfigParamInfo.BooleanConfigParamInfo(false), GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH),

    /** Which form of the topic model gdtopics and gdfttopics fit. */
    @MDDescription("Which form of the topic model `gdtopics` and `gdfttopics` fit. `channel`: the topic model with binomial channels, the reads as the draws of the intervals. `contig`: the same with the contigs as the draws: the hits of a node come in runs, the contigs of `gdmatch`, of mean length `b = sum l^2 / sum l` for a hit *k*-mer, so they are worth `hits / b` draws. The reads stay the draws of the sample, as a read spreads its *k*-mers over several nodes, but the intervals of the weights and abundances divide them over the nodes in proportion to the expected hits over `b` rather than to the expected hits; in the weights of the unknown members the *k*-mers of a node count with `1 / b`. `pair`: one topic per genome and none at an ancestor. The hits of a genome topic are split by the cover `f` of the genome's own node, the share of its *k*-mers the organism in the sample holds as the endpoint estimate of `shared fraction` gives it from the hits and the distinct *k*-mers hit there: the share `f` lies on the genome's own row, the rest on the field row of `gdjaccard`, where the errors lie too. The share is fitted, starting from the cover. The form has no priors: `gd.topicTau` is unused as well. The weight of an ancestor is not fitted but read off the result, as the share that travelled the field summed over the pairs of genomes whose lowest common ancestor it is. `gd.topicTauV` is then unused. `basic`: the topic model without channels, errors and priors. The hits over the nodes are a mixture of the rows of the topics, a genome's own row and for an inner node the mean row of the genomes below it at the node and above, and the weights maximise the likelihood. The columns but `topic weight` stay empty.")
    GD_TOPIC_MODEL("topicModel", new TopicModelConfigParamInfo(TopicModel.CHANNEL), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The scale of the priors on the weights of the topic model and on its error share. */
    @MDDescription("The scale `tau` of the prior from the spread on the weights of the topic model: a topic loses `tau C (1 - rho)` of its hits, with `C` the hits of the sample and `rho` the spread of its genome, or for an unknown member the spread below it. It is also the strength, as `tau C` hits, of the prior on the error share, which is centred on what `kmers mean error` gives at the genome topics.")
    GD_TOPIC_TAU("topicTau", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0.004), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The scale of the prior on the share of an unknown member below its level. */
    @MDDescription("The scale `tauV` of the prior on the share `share below` of an unknown member's hits that lie below its level: a Beta prior with `tauV C / 2` hits on either side.")
    GD_TOPIC_TAU_V("topicTauV", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0.02), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether the pair form fits a topic at every inner node as well. */
    @MDDescription("Whether the `pair` form of `gd.topicModel` fits a topic at every inner node with hits beside the genome topics, as the `channel` form does, but with a row at its level and above only: what lies at the nodes of genomes is left to the genome topics. The weight reported at an inner node is then what was fitted there plus what the genome topics were credited with. `false`: no topic is fitted at an inner node.")
    GD_TOPIC_PAIR_ANCESTORS("topicPairAncestors", new ConfigParamInfo.BooleanConfigParamInfo(true), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether the pair form serves the genome topics before the topics at the inner nodes. */
    @MDDescription("Whether the `pair` form of `gd.topicModel`, with topics at the inner nodes (`gd.topicPairAncestors`), gives the hits of a node to the genome topics first: each takes the hits its own row lets it expect there, all of them scaled down alike where the node has fewer, and the topics at inner nodes share what is left in the proportions the fit gave them. A genome's weight then follows from the hits at its own node, where no topic at an inner node emits. `false`: all topics share the hits of a node as the fit assigns them.")
    GD_TOPIC_PAIR_GENOMES_FIRST("topicPairGenomesFirst", new ConfigParamInfo.BooleanConfigParamInfo(true), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether a genome topic of the pair form takes all hits at the genome's own node. */
    @MDDescription("Whether a genome topic of the `pair` form of `gd.topicModel` takes all hits at the genome's own node, so that what travels from other topics gets none there. `false`: they share the hits of the node as the fit assigns them.")
    GD_TOPIC_PAIR_OWN_NODE("topicPairOwnNode", new ConfigParamInfo.BooleanConfigParamInfo(false), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether the pair form serves a genome first only as far as its own node carries its row. */
    @MDDescription("How far the `pair` form of `gd.topicModel` serves a genome topic first at an inner node (`gd.topicPairGenomesFirst`). `false`: in full. `true`: with the share of the genome's row that lies at its own node; with the rest it takes what the fit assigns it there, so that a genome with little sequence of its own is weighed by its whole row.")
    GD_TOPIC_PAIR_BY_ROW("topicPairByRow", new ConfigParamInfo.BooleanConfigParamInfo(false), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether the pair form serves a genome first only with what its own node lets it expect. */
    @MDDescription("How much the `pair` form of `gd.topicModel` serves a genome topic first at an inner node (`gd.topicPairGenomesFirst`). `false`: what its weight in the fit lets it expect there. `true`: what the hits at its own node let it expect, the hits per *k*-mer there times its *k*-mers at the inner node; for what its weight lets it expect beyond that it competes with the topics at the inner nodes. Takes precedence over `gd.topicPairByRow`.")
    GD_TOPIC_PAIR_OWN_CLAIM("topicPairOwnClaim", new ConfigParamInfo.BooleanConfigParamInfo(false), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** Whether the claim of a genome from its own node is cut to the cover of that node. */
    @MDDescription("Whether the claim of `gd.topicPairOwnClaim` is multiplied by the cover of the genome's own node, the share of its *k*-mers the organism in the sample holds.")
    GD_TOPIC_PAIR_CLAIM_BY_COVER("topicPairClaimByCover", new ConfigParamInfo.BooleanConfigParamInfo(false), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The error share of the topic model, if it is given rather than fitted. */
    @MDDescription("The error share of the topic model taken as given, the share of the hits that are errors stored in the database; the fit then does not estimate it and its prior is unused. A negative value: the error share is fitted.")
    GD_TOPIC_ERROR_SHARE("topicErrorShare", new ConfigParamInfo.DoubleConfigParamInfo(-1, 1, -1), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The share of a genome's k-mers changed in one base that the database stores. */
    @MDDescription("The share `sigma` of the *k*-mers of a genome changed in one base that the database stores, for the centre of the prior on the error share of the topic model. rsimu measures it per genome with `rssigma`.")
    GD_TOPIC_SIGMA("topicSigma", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0.015), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The confidence level of the intervals of the topic model. */
    @MDDescription("The confidence level of the intervals of the topic model, from `topic weight low` to `topic weight high` and from `topic abundance low` to `topic abundance high`. The interval of a weight comes from the Fisher information with the reads that have a *k*-mer counted as the draws, that of an abundance from it by the delta method. A topic of weight zero has none.")
    GD_TOPIC_CONFIDENCE("topicConfidence", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0.95, true), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The number of EM iterations of the topic model. */
    @MDDescription("The number of EM iterations of the fit of the topic model.")
    GD_TOPIC_ITERATIONS("topicIterations", new ConfigParamInfo.IntConfigParamInfo(1, 100000, 400), GDistGoalKey.GD_TOPICS, GDistGoalKey.GDFT_TOPICS),

    /** The linkage of the clustering of gdjaccardtree. */
    @MDDescription("How `gdjaccardtree` merges clusters: the similarity of two clusters is that of their nearest (`SINGLE_LINKAGE`) or farthest (`COMPLETE_LINKAGE`) members, or the mean over the pairs of their members (`UPGMA`, each genome alike; `WPGMA`, each of the two merged clusters alike). `NJ` is neighbour joining on the evolutionary distances $1 - j^{1/k}$ instead, which assumes no clock.")
    GD_JACCARD_TREE_METHOD("jaccardTreeMethod", new TreeMethodConfigParamInfo(TreeMethod.UPGMA),
            GDistGoalKey.GD_JACCARD_TREE),
    /** Whether gdjaccardtree clusters the evolutionary distances rather than the Jaccard indices. */
    @MDDescription("Whether `gdjaccardtree` clusters the evolutionary distance $1 - j^{1/k}$ of a pair, as `gdjaccardcsv` reports it, rather than the Jaccard index $j$ itself. "
            + "The root is monotone in the index, so `SINGLE_LINKAGE` and `COMPLETE_LINKAGE` give the same tree either way, comparing values as they do and nothing else. `UPGMA` and `WPGMA` do not: they average, and the average of the distances is not the distance of the average --- being convex, the root makes a merged cluster look nearer than it is when the indices are averaged, so the two scales can order the next merge differently. `NJ` needs the distances, additivity being what it rests on, and clusters them whatever this says. "
            + "The distance is the scale the rest of the model is in --- the branch lengths of `gdbranchfit` and the placement of `gdplacementcsv` --- and the value of a cluster of `UPGMA` is meant to be the mean distance between its members, which the mean of the indices is not.")
    GD_JACCARD_TREE_DISTANCES("jaccardTreeDistances", new ConfigParamInfo.BooleanConfigParamInfo(true),
            GDistGoalKey.GD_JACCARD_TREE),

    /** The number of primer pairs the goal primer writes per tax id. */
    @MDDescription("The number of primer pairs the goal `primer` writes per tax id: the best rated ones whose amplicons do not overlap.")
    PRIMER_COUNT(null, "primerCount", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 10), GDistGoalKey.PRIMER),
    /** The minimum amplicon length of a primer pair. */
    @MDDescription("The minimum length of the amplicon of a primer pair found by the goal `primer`, primers included.")
    PRIMER_MIN_AMPLICON(null, "primerMinAmplicon", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 80), GDistGoalKey.PRIMER),
    /** The maximum amplicon length of a primer pair. */
    @MDDescription("The maximum length of the amplicon of a primer pair found by the goal `primer`, primers included. "
            + "The genome is searched in one pass with a window of this length.")
    PRIMER_MAX_AMPLICON(null, "primerMaxAmplicon", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 300), GDistGoalKey.PRIMER),
    /** The largest penalty a single primer may have. */
    @MDDescription("The largest penalty a single primer may have to be considered by the goal `primer`. A penalty of 0 "
            + "meets every rule; see the goal for the rules and their penalties. A higher value finds pairs in more places "
            + "at the price of worse primers and a longer search.")
    PRIMER_MAX_PENALTY(null, "primerMaxPenalty", new ConfigParamInfo.DoubleConfigParamInfo(0, Double.MAX_VALUE, 1), GDistGoalKey.PRIMER),
    /** The number of bases at a primer's 3' end that must match for a site in another genome. */
    @MDDescription("The number of bases at a primer's 3' end that must match exactly for the goal `primer` to count a site in another "
            + "genome where the primer could bind. Mismatches at the 3' end prevent the extension best, so the check starts there.")
    PRIMER_THREE_PRIME_ANCHOR(null, "primerThreePrimeAnchor", new ConfigParamInfo.IntConfigParamInfo(1, 31, 12), GDistGoalKey.PRIMER),
    /** The most mismatches of a whole primer at a site in another genome. */
    @MDDescription("The most mismatches of a whole primer, its 3' anchor included, for the goal `primer` to count a site in another "
            + "genome where the primer could bind.")
    PRIMER_MAX_MISMATCHES(null, "primerMaxMismatches", new ConfigParamInfo.IntConfigParamInfo(0, 31, 6), GDistGoalKey.PRIMER);

    private final String name;
    private final ConfigParamInfo<?> param;
    private final GoalKey[] forGoals;

    /** The forms of the topic model. */
    public enum TopicModel {
        /** Binomial channels, the reads as the draws. */
        CHANNEL("channel"),
        /** Binomial channels, the contigs as the draws. */
        CONTIG("contig"),
        /**
         * One topic per genome, its hits split by the spread between its own row and the field row,
         * with no topic at an ancestor: the weight of an ancestor is read off the fit afterwards,
         * from the pairs of genomes that meet at it.
         */
        PAIR("pair"),
        /** The basic topic model without channels: a mixture of the rows of the topics. */
        BASIC("basic");

        private final String name;

        TopicModel(String name) {
            this.name = name;
        }

        /**
         * Returns the name of the form in a configuration file.
         *
         * @return the name
         */
        public String getName() {
            return name;
        }

        /**
         * Returns the form of a name, or {@code null} if there is none.
         *
         * @param name the name
         * @return the form
         */
        public static TopicModel byName(String name) {
            for (TopicModel each : values()) {
                if (each.name.equalsIgnoreCase(name)) {
                    return each;
                }
            }
            return null;
        }
    }

    /** Parameter info for {@link TopicModel}. */
    public static class TopicModelConfigParamInfo extends ConfigParamInfo<TopicModel> {
        /**
         * Creates the info.
         *
         * @param defaultValue the default form
         */
        public TopicModelConfigParamInfo(TopicModel defaultValue) {
            super(defaultValue);
        }

        @Override
        public boolean isValueInRange(Object o) {
            return o instanceof TopicModel;
        }

        @Override
        protected TopicModel fromString(String s) {
            return TopicModel.byName(s);
        }

        @Override
        public String getMDDefaultValue() {
            TopicModel value = defaultValue();
            return value == null ? "" : value.getName();
        }

        @Override
        public String getMDRangeDescriptor() {
            StringBuilder builder = new StringBuilder();
            for (TopicModel value : TopicModel.values()) {
                if (builder.length() > 0) {
                    builder.append(", ");
                }
                builder.append('`').append(value.getName()).append('`');
            }
            return builder.toString();
        }

        @Override
        public String getTypeDescriptor() {
            return "nominal";
        }
    }

    /** The namespace of the keys, which their names are qualified with. */
    public static final String GD = "gd";

    GDistConfigKey(String name, ConfigParamInfo<?> param, GoalKey... forGoals) {
        this(GD, name, param, forGoals);
    }

    /**
     * Creates a key in a namespace other than {@link #GD}, whose name becomes {@code prefix + "." + name},
     * or a key that carries no namespace at all.
     *
     * @param prefix   the namespace the name is qualified with, or {@code null} for a name that is taken
     *                 as it stands
     * @param name     the name within that namespace
     * @param param    the parameter descriptor
     * @param forGoals the goals the key applies to
     */
    GDistConfigKey(String prefix, String name, ConfigParamInfo<?> param, GoalKey... forGoals) {
        this.name = prefix == null ? name : prefix + "." + name;
        this.param = param;
        this.forGoals = forGoals;
    }

    @Override
    public String getName() {
        return name;
    }

    @Override
    public ConfigParamInfo<?> getInfo() {
        return param;
    }

    @Override
    public boolean isForGoal(GoalKey forGoal) {
        if (forGoal == null) {
            return true;
        }
        for (GoalKey key : forGoals) {
            if (forGoal.equals(key)) {
                return true;
            }
        }
        return false;
    }

    @Override
    public String toString() {
        return name;
    }

    /**
     * Prints a Markdown table describing the gdist configuration keys that apply to the given goal (or
     * all of them if {@code filterGoalKey} is {@code null}).
     *
     * @param ps            the stream the Markdown table is written to
     * @param filterGoalKey the goal to filter keys by, or {@code null} to include all keys
     */
    public static void printMDConfigParamInfo(PrintStream ps, GoalKey filterGoalKey) {
        ps.println("|Name|Type|Value Range|Default|Description|For Goals|");
        ps.println("|-|-|-|-|-|-|");
        for (GDistConfigKey configKey : GDistConfigKey.values()) {
            if (configKey.isForGoal(filterGoalKey)) {
                ps.print("|`");
                ps.print(configKey.getName());
                ps.print("`|");
                ps.print(configKey.getInfo().getTypeDescriptor());
                ps.print('|');
                ps.print(configKey.getInfo().getMDRangeDescriptor());
                ps.print("|`");
                ps.print(configKey.getInfo().getMDDefaultValue());
                ps.print("`|");
                ps.print(description(configKey));
                ps.print('|');
                if (configKey.forGoals.length == 0) {
                    ps.print("all");
                } else {
                    for (int i = 0; i < configKey.forGoals.length; i++) {
                        ps.print(i > 0 ? ", `" : "`");
                        ps.print(configKey.forGoals[i].getName());
                        ps.print('`');
                    }
                }
                ps.println('|');
            }
        }
    }

    private static String description(GDistConfigKey configKey) {
        try {
            for (Annotation annotation : GDistConfigKey.class.getField(configKey.name()).getAnnotations()) {
                if (annotation instanceof MDDescription) {
                    return ((MDDescription) annotation).value();
                }
            }
        } catch (NoSuchFieldException e) {
            throw new RuntimeException(e);
        }
        return "";
    }

    /** The values of {@link #GD_JACCARD_TREE_METHOD}: the methods of {@link TreeMethod}. */
    public static class TreeMethodConfigParamInfo extends ConfigParamInfo<TreeMethod> {
        /**
         * Creates the descriptor.
         *
         * @param defaultValue the default method
         */
        public TreeMethodConfigParamInfo(TreeMethod defaultValue) {
            super(defaultValue);
        }

        @Override
        public boolean isValueInRange(Object o) {
            return o == null || o instanceof TreeMethod;
        }

        @Override
        protected TreeMethod fromString(String s) {
            return TreeMethod.valueOf(s);
        }

        @Override
        public String getMDRangeDescriptor() {
            StringBuilder builder = new StringBuilder();
            for (TreeMethod m : TreeMethod.values()) {
                if (builder.length() > 0) {
                    builder.append(", ");
                }
                builder.append('`').append(m.name()).append('`');
            }
            return builder.toString();
        }
    }

    /** Which database's tree the branch lengths are fitted to, for {@link #GD_BRANCH_FIT_TREE}. */
    public enum BranchFitTree {
        /** The tree of the database itself, i.e. the reference collection's own. */
        DB,
        /** The tree of the refined database of Genestrip-FT. */
        FTDB,
        /** The tree of the database built on the tree estimated from the distances. */
        JACCARD_TREE_DB
    }

    /** The values of {@link #GD_BRANCH_FIT_TREE}. */
    public static class BranchFitTreeConfigParamInfo extends ConfigParamInfo<BranchFitTree> {
        /**
         * Creates the descriptor.
         *
         * @param defaultValue the default tree
         */
        public BranchFitTreeConfigParamInfo(BranchFitTree defaultValue) {
            super(defaultValue);
        }

        @Override
        public boolean isValueInRange(Object o) {
            return o == null || o instanceof BranchFitTree;
        }

        @Override
        protected BranchFitTree fromString(String s) {
            return BranchFitTree.valueOf(s);
        }

        @Override
        public String getMDRangeDescriptor() {
            StringBuilder builder = new StringBuilder();
            for (BranchFitTree t : BranchFitTree.values()) {
                if (builder.length() > 0) {
                    builder.append(", ");
                }
                builder.append('`').append(t.name()).append('`');
            }
            return builder.toString();
        }
    }
}
