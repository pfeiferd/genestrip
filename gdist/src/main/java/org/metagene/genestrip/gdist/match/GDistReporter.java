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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.gdist.topic.ChannelTopicFit;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.io.PrintStream;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;

/**
 * Writes the CSV file of {@code match} with more columns at the end of each row. For a node the genome
 * distribution is measured at (see {@link GDistPositions#anchor}): {@value #COLUMN}, its histogram (see
 * {@link GDistCountsPerTaxid#getHistogram()}) as {@code [c1,c2,...]}; {@value #ENTROPY_RATIO_COLUMN}, its
 * entropy ratio; {@value #P_VALUE_COLUMN}, the p-value of its G-test against the node's k-mers per part;
 * {@value #RHO_COLUMN}, its {@code rho} on the coarse parts (these three see {@link GDistEntropy});
 * and {@value #SOURCE_COLUMN}, the tax id of the node the genome measured on is from, its genome node or
 * the data node of its taxon. All are empty for other tax ids.
 * <p>
 * For every tax id with k-mers in the database and hits, the columns of {@link NodeSplit} follow, of the
 * larger of the two parts the hits of the node are split into: {@value #LAMBDA_COLUMN}, its depth;
 * {@value #GENOME_SHARE_COLUMN}, the share of the node's k-mers one genome of its taxon carries, empty
 * without the rows of the topic model; {@value #SHARED_FRACTION_COLUMN}, the share of the k-mers a
 * genome has at the node that the organism in the sample holds, with its interval in
 * {@value #SHARED_FRACTION_LOW_COLUMN} and {@value #SHARED_FRACTION_HIGH_COLUMN}, the upper bound empty
 * where the hits do not bound it; and {@value #EVO_DISTANCE_COLUMN} with its bounds, the evolutionary
 * distance of the organism from the genomes of the tax id, {@code 1 - f^(1/k)} with {@code f} the
 * shared fraction, at most one.
 * <p>
 * For the database information the reporter adds {@value #SOURCE_COLUMN} as the last column.
 */
public class GDistReporter extends ResultReporter {
    /** The name of the column holding the histograms. */
    public static final String COLUMN = "genome distribution";
    /** The name of the column holding the entropy ratios. */
    public static final String ENTROPY_RATIO_COLUMN = "genome distribution entropy ratio";
    /** The name of the column holding the p-values of the G-tests. */
    public static final String P_VALUE_COLUMN = "genome distribution p-value";
    /** The name of the column holding rho. */
    public static final String RHO_COLUMN = "genome distribution rho";
    /** The name of the column holding the node the genome measured on is from. */
    public static final String SOURCE_COLUMN = "species genome";
    /** The name of the column holding the depth of the larger part of the hits of a node. */
    public static final String LAMBDA_COLUMN = "kmer depth";
    /** The name of the column holding the share of a node's k-mers one genome of its taxon carries. */
    public static final String GENOME_SHARE_COLUMN = "genome share";
    /** The name of the column holding the share of a genome's k-mers at the node that the organism holds. */
    public static final String SHARED_FRACTION_COLUMN = "genome shared fraction";
    /** The name of the column holding the lower bound of the interval of that share. */
    public static final String SHARED_FRACTION_LOW_COLUMN = SHARED_FRACTION_COLUMN + " low";
    /** The name of the column holding the upper bound of the interval of that share. */
    public static final String SHARED_FRACTION_HIGH_COLUMN = SHARED_FRACTION_COLUMN + " high";
    /** The name of the column holding the evolutionary distance from the genomes of the tax id. */
    public static final String EVO_DISTANCE_COLUMN = "genome evo distance";
    /** The column of the weight of the topics at a node. */
    public static final String TOPIC_WEIGHT_COLUMN = "topic weight";
    /** The columns of the interval of the weight. */
    public static final String TOPIC_WEIGHT_LOW_COLUMN = TOPIC_WEIGHT_COLUMN + " low";
    public static final String TOPIC_WEIGHT_HIGH_COLUMN = TOPIC_WEIGHT_COLUMN + " high";
    /** The column of the abundance of the topics at a node, their share of the organisms. */
    public static final String TOPIC_ABUNDANCE_COLUMN = "topic abundance";
    /** The columns of the interval of the abundance. */
    public static final String TOPIC_ABUNDANCE_LOW_COLUMN = TOPIC_ABUNDANCE_COLUMN + " low";
    public static final String TOPIC_ABUNDANCE_HIGH_COLUMN = TOPIC_ABUNDANCE_COLUMN + " high";
    /** The column of the depth of the topics at a node. */
    public static final String TOPIC_DEPTH_COLUMN = "topic depth";
    /** The column of the share of an unknown member's hits below its level. */
    public static final String TOPIC_SHARE_BELOW_COLUMN = "topic share below";
    /** The column of the error share of the sample, in the row of the root. */
    public static final String TOPIC_ERROR_SHARE_COLUMN = "topic error share";

    private static final DecimalFormat DF = new DecimalFormat("0.########", new DecimalFormatSymbols(Locale.US));

    private final int rhoParts;
    private final NodeSplit nodeSplit;
    private Map<String, String> sources;
    private Map<String, Double> genomeKMers;
    // The k of the result at hand.
    private int k;
    // The fit of the topic model to the result printed: per tax id the weight, the weighted depth, the
    // share below, the abundance, the bounds of weight and abundance and the number of topics; null
    // without a fit.
    private final Map<String, double[]> topics;
    private final double errorShare;
    private final String rootTaxId;

    /**
     * Creates the reporter.
     *
     * @param rhoParts   the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                   are taken as its number of parts
     * @param nodeSplit  the split of the hits of a node, for the columns from {@value #LAMBDA_COLUMN} on
     */
    public GDistReporter(int rhoParts, NodeSplit nodeSplit) {
        this(rhoParts, nodeSplit, null);
    }

    /**
     * Creates the reporter for one result with the fit of the topic model to it, which fills the columns
     * from {@value #TOPIC_WEIGHT_COLUMN} on.
     *
     * @param rhoParts  the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                  are taken as its number of parts
     * @param nodeSplit the split of the hits of a node, for the columns from {@value #LAMBDA_COLUMN} on
     * @param fit       the fit, or {@code null} to leave the columns of the topic model empty
     */
    public GDistReporter(int rhoParts, NodeSplit nodeSplit, ChannelTopicFit.Result fit) {
        this.rhoParts = rhoParts;
        this.nodeSplit = nodeSplit;
        if (fit == null) {
            topics = null;
            errorShare = Double.NaN;
            rootTaxId = null;
        } else {
            topics = new HashMap<>();
            for (int t = 0; t < fit.getTopics(); t++) {
                double[] v = topics.computeIfAbsent(fit.getTaxId(t), x -> new double[9]);
                v[0] += fit.getWeight(t);
                v[1] += fit.getWeight(t) * fit.getDepth(t);
                v[2] = fit.getShareBelow(t);
                v[3] += fit.getAbundance(t);
                v[4] = fit.getWeightLow(t);
                v[5] = fit.getWeightHigh(t);
                v[6] = fit.getAbundanceLow(t);
                v[7] = fit.getAbundanceHigh(t);
                v[8]++;
            }
            errorShare = fit.getErrorShare();
            rootTaxId = fit.getRootTaxId();
        }
    }

    /**
     * Sets, per tax id, the mean number of the node's k-mers that a genome at or below it carries, from
     * the rows of the topic model. Divided by the node's k-mers it gives {@value #GENOME_SHARE_COLUMN},
     * which the split of a node needs where a node holds more k-mers than one genome carries.
     *
     * @param genomeKMers the mean k-mers, or {@code null} to take every node as carried in full by one
     *                    genome
     */
    public void setGenomeKMers(Map<String, Double> genomeKMers) {
        this.genomeKMers = genomeKMers;
    }

    /**
     * Returns the share of a node's k-mers one genome of its taxon carries, see {@link #setGenomeKMers}.
     *
     * @param counts the node's counts
     * @return the share, or {@code NaN} if unknown
     */
    protected double genomeShare(CountsPerTaxid counts) {
        Double kmers = genomeKMers == null ? null : genomeKMers.get(counts.getTaxid());
        long n = counts.getDbKMers();
        return kmers == null || n <= 0 ? Double.NaN : Math.min(1, kmers / n);
    }

    @Override
    public void printMatchResult(MatchingResult res, PrintStream out) {
        k = res.getK();
        super.printMatchResult(res, out);
    }

    /**
     * Sets, for the database information, per tax id of a node measured at the tax id of the node its
     * genome is from.
     *
     * @param sources the tax ids, or {@code null} for none
     */
    public void setSources(Map<String, String> sources) {
        this.sources = sources;
    }

    @Override
    protected void printStoreHeaderEnd(PrintStream out) {
        out.print(SOURCE_COLUMN);
        out.print(';');
    }

    @Override
    protected void printStoreRowEnd(SmallTaxTree.SmallTaxIdNode node, PrintStream out) {
        String source = node == null || sources == null ? null : sources.get(node.getTaxId());
        if (source != null) {
            out.print(source);
        }
        out.print(';');
    }

    @Override
    protected void printHeaderEnd(PrintStream out) {
        out.print(COLUMN);
        out.print(';');
        out.print(ENTROPY_RATIO_COLUMN);
        out.print(';');
        out.print(P_VALUE_COLUMN);
        out.print(';');
        out.print(RHO_COLUMN);
        out.print(';');
        out.print(SOURCE_COLUMN);
        out.print(';');
        for (String column : new String[] { LAMBDA_COLUMN, GENOME_SHARE_COLUMN, SHARED_FRACTION_COLUMN,
                SHARED_FRACTION_LOW_COLUMN, SHARED_FRACTION_HIGH_COLUMN, EVO_DISTANCE_COLUMN,
                EVO_DISTANCE_COLUMN + " low", EVO_DISTANCE_COLUMN + " high", TOPIC_WEIGHT_COLUMN,
                TOPIC_WEIGHT_LOW_COLUMN, TOPIC_WEIGHT_HIGH_COLUMN, TOPIC_DEPTH_COLUMN, TOPIC_SHARE_BELOW_COLUMN,
                TOPIC_ABUNDANCE_COLUMN, TOPIC_ABUNDANCE_LOW_COLUMN, TOPIC_ABUNDANCE_HIGH_COLUMN,
                TOPIC_ERROR_SHARE_COLUMN }) {
            out.print(column);
            out.print(';');
        }
    }

    @Override
    protected void printRowEnd(CountsPerTaxid counts, PrintStream out) {
        long[] histogram = counts instanceof GDistCountsPerTaxid ? ((GDistCountsPerTaxid) counts).getHistogram() : null;
        if (histogram != null) {
            out.print('[');
            for (int i = 0; i < histogram.length; i++) {
                if (i > 0) {
                    out.print(',');
                }
                out.print(histogram[i]);
            }
            out.print(']');
        }
        out.print(';');
        long[] expected = histogram == null ? null : ((GDistCountsPerTaxid) counts).getExpected();
        GDistEntropy entropy = expected == null ? null : new GDistEntropy(histogram, expected);
        if (entropy != null) {
            printDouble(entropy.getEntropyRatio(), out);
        }
        out.print(';');
        if (entropy != null) {
            printDouble(entropy.getGTestPValue(), out);
        }
        out.print(';');
        double rho = entropy == null ? Double.NaN : entropy.getRho(rhoParts);
        if (entropy != null) {
            printDouble(rho, out);
        }
        out.print(';');
        GDistCountsPerTaxid gd = counts instanceof GDistCountsPerTaxid ? (GDistCountsPerTaxid) counts : null;
        if (gd != null && gd.getSource() != null) {
            out.print(gd.getSource());
        }
        out.print(';');
        double share = genomeShare(counts);
        NodeSplit.Split split = counts.getPos() == 0 ? null : nodeSplit.split(counts, share);
        NodeSplit.Part part = split == null ? null : split.getLarger();
        if (part == null) {
            out.print(";;;;;;;;");
        } else {
            printDouble(part.getDepth(), out);
            out.print(';');
            printDouble(share, out);
            out.print(';');
            printDouble(part.getCover(), out);
            out.print(';');
            printDouble(part.getCoverLow(), out);
            out.print(';');
            printDouble(part.getCoverHigh(), out);
            out.print(';');
            // A high share is a low distance, so the bounds change places. A share that is not bounded
            // above leaves a distance of nought possible.
            printDouble(evoDistance(part.getCover()), out);
            out.print(';');
            printDouble(evoDistance(part.getCoverHigh()), out);
            out.print(';');
            printDouble(evoDistance(part.getCoverLow()), out);
            out.print(';');
        }
        double[] topic = topics == null ? null : topics.get(counts.getTaxid());
        if (topic != null) {
            // Several topics at one node, genomes sitting there together, have no joint interval.
            boolean one = topic[8] == 1;
            printDouble(topic[0], out);
            out.print(';');
            printDouble(one ? topic[4] : Double.NaN, out);
            out.print(';');
            printDouble(one ? topic[5] : Double.NaN, out);
            out.print(';');
            if (topic[0] > 0) {
                printDouble(topic[1] / topic[0], out);
            }
            out.print(';');
            printDouble(topic[2], out);
            out.print(';');
            printDouble(topic[3], out);
            out.print(';');
            printDouble(one ? topic[6] : Double.NaN, out);
            out.print(';');
            printDouble(one ? topic[7] : Double.NaN, out);
            out.print(';');
        } else {
            out.print(";;;;;;;;");
        }
        if (topics != null && counts.getTaxid() != null && counts.getTaxid().equals(rootTaxId)) {
            printDouble(errorShare, out);
        }
        out.print(';');
    }

    /**
     * Returns the evolutionary distance that goes with a share of k-mers held: the share of positions at
     * which the organism differs if the k-mers it lacks were lost to point mutations alone.
     *
     * @param sharedFraction the share of a genome's k-mers at the node that the organism holds; taken as
     *                       one where it exceeds one
     * @return {@code 1 - f^(1/k)}, {@code NaN} if the share is unknown
     */
    protected double evoDistance(double sharedFraction) {
        if (Double.isNaN(sharedFraction) || sharedFraction < 0 || k <= 0) {
            return Double.NaN;
        }
        return 1 - Math.pow(Math.min(1, sharedFraction), 1.0 / k);
    }

    // An unknown value and one without a bound are both left empty: a shared fraction with a lower bound
    // but no upper one is one the hits do not bound, see NodeSplit.
    private static void printDouble(double value, PrintStream out) {
        if (!Double.isNaN(value) && !Double.isInfinite(value)) {
            out.print(DF.format(value));
        }
    }
}
