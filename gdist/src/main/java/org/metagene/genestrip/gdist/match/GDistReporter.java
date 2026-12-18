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
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.io.PrintStream;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Writes the CSV file of {@code match} with more columns at the end of each row. For a node the genome
 * distribution is measured at (see {@link GDistPositions#anchor}): {@value #COLUMN}, its histogram (see
 * {@link GDistCountsPerTaxid#getHistogram()}) as {@code [c1,c2,...]}; {@value #ENTROPY_RATIO_COLUMN}, its
 * entropy ratio; {@value #P_VALUE_COLUMN}, the p-value of its G-test against the node's k-mers per part;
 * {@value #RHO_COLUMN}, its {@code rho} on the coarse parts (these three see {@link GDistEntropy});
 * {@value #SOURCE_COLUMN}, the tax id of the node the genome measured on is from, its genome node or the
 * data node of its taxon; and {@value #SPECIES_DISTANCE_COLUMN} with its bounds, the evolutionary
 * distance of the sample from that genome (see {@link GDistCounter}). All are empty for other tax ids.
 * <p>
 * For every tax id with k-mers in the database and hits, the columns of the error model follow, see
 * {@link ReadErrorModel}: {@value #ERROR_RATE_COLUMN}, the sample's {@code mu}, the same in every row;
 * {@value #ERROR_KMERS_COLUMN}, the distinct k-mers hit taken as sequencing errors;
 * {@value #KMERS_CORRECTED_COLUMN} and {@value #UNIQUE_KMERS_CORRECTED_COLUMN}, the hits and distinct
 * k-mers hit without them; {@value #KMERS_ATTRIBUTED_COLUMN} and
 * {@value #UNIQUE_KMERS_ATTRIBUTED_COLUMN}, the same after the counts of a tax id judged bleed-through
 * were moved to its closest ancestor with counts, see {@link #moveBleedThrough};
 * {@value #LAMBDA_COLUMN}, the depth estimated from the corrected hits;
 * {@value #GENOME_SHARE_COLUMN}, the share of the node's k-mers one genome of its taxon carries, empty
 * without the rows of the topic model; {@value #CONSISTENCY_COLUMN}, the consistency {@code c} of the
 * corrected hits, with its interval in {@value #CONSISTENCY_LOW_COLUMN} and
 * {@value #CONSISTENCY_HIGH_COLUMN}, both empty where the hits do not bound it; and
 * {@value #VERDICT_COLUMN}.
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
    /** The name of the column holding the evolutionary distance from the genome measured on. */
    public static final String SPECIES_DISTANCE_COLUMN = "species evo distance";
    /** The name of the column holding the sample's mean hits of a k-mer made by a sequencing error. */
    public static final String ERROR_RATE_COLUMN = "seq. error mu";
    /** The name of the column holding the distinct k-mers hit that are taken as sequencing errors. */
    public static final String ERROR_KMERS_COLUMN = "seq. error kmers";
    /** The name of the column holding the hits without those of sequencing errors. */
    public static final String KMERS_CORRECTED_COLUMN = "kmers corrected";
    /** The name of the column holding the distinct k-mers hit without sequencing errors. */
    public static final String UNIQUE_KMERS_CORRECTED_COLUMN = "unique kmers corrected";
    /** The name of the column holding the hits attributed to the tax id. */
    public static final String KMERS_ATTRIBUTED_COLUMN = "kmers attributed";
    /** The name of the column holding the distinct k-mers attributed to the tax id. */
    public static final String UNIQUE_KMERS_ATTRIBUTED_COLUMN = "unique kmers attributed";
    /** The name of the column holding the depth estimated from the corrected hits. */
    public static final String LAMBDA_COLUMN = "kmer depth";
    /** The name of the column holding the share of a node's k-mers one genome of its taxon carries. */
    public static final String GENOME_SHARE_COLUMN = "genome share";
    /** The name of the column holding the consistency of the corrected hits. */
    public static final String CONSISTENCY_COLUMN = "kmer consistency";
    /** The name of the column holding the lower bound of the interval of the consistency. */
    public static final String CONSISTENCY_LOW_COLUMN = CONSISTENCY_COLUMN + " low";
    /** The name of the column holding the upper bound of the interval of the consistency. */
    public static final String CONSISTENCY_HIGH_COLUMN = CONSISTENCY_COLUMN + " high";
    /** The name of the column holding the verdict of the error model. */
    public static final String VERDICT_COLUMN = "error verdict";

    private static final DecimalFormat DF = new DecimalFormat("0.########", new DecimalFormatSymbols(Locale.US));

    private final int rhoParts;
    private final ReadErrorModel errorModel;
    private Map<String, String> sources;
    private Map<String, Double> genomeKMers;
    // The sample's mu, the estimate per tax id and the attributed counts, while its result is printed.
    private double mu = Double.NaN;
    private Map<String, ReadErrorModel.Estimate> estimates;
    private Map<String, double[]> attributed;

    /**
     * Creates the reporter.
     *
     * @param rhoParts   the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                   are taken as its number of parts
     * @param errorModel the error model of the columns from {@value #ERROR_RATE_COLUMN} on
     */
    public GDistReporter(int rhoParts, ReadErrorModel errorModel) {
        this.rhoParts = rhoParts;
        this.errorModel = errorModel;
    }

    /**
     * Sets, per tax id, the mean number of the node's k-mers that a genome at or below it carries, from
     * the rows of the topic model. Divided by the node's k-mers it gives {@value #GENOME_SHARE_COLUMN},
     * which the error model needs where a node holds more k-mers than one genome carries.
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

    /**
     * Estimates the sample's {@code mu} from all its nodes before the rows are printed, see
     * {@link ReadErrorModel#estimateMu}.
     */
    @Override
    public void printMatchResult(MatchingResult res, PrintStream out) {
        Collection<CountsPerTaxid> all = res.getTaxid2Stats().values();
        mu = errorModel.estimateMu(all);
        estimates = new HashMap<>();
        attributed = new HashMap<>();
        for (CountsPerTaxid counts : all) {
            if (counts.getPos() == 0) {
                continue;
            }
            ReadErrorModel.Estimate estimate = errorModel.estimate(counts, mu, genomeShare(counts), rho(counts));
            if (estimate == null) {
                continue;
            }
            estimates.put(counts.getTaxid(), estimate);
            if (!Double.isNaN(estimate.getUniqueKMersCorrected())) {
                attributed.put(counts.getTaxid(),
                        new double[] { estimate.getKMersCorrected(), estimate.getUniqueKMersCorrected() });
            }
        }
        moveBleedThrough(all);
        super.printMatchResult(res, out);
    }

    /**
     * Moves the corrected counts of every tax id judged bleed-through to the closest ancestor that has
     * counts of its own, so that {@value #KMERS_ATTRIBUTED_COLUMN} and
     * {@value #UNIQUE_KMERS_ATTRIBUTED_COLUMN} hold them. Those hits are sequence of an organism in the
     * sample that the database knows only from this tax id; had it known the organism, the update would
     * have put the k-mers at the lowest common ancestor of the two. Walking up reaches it: a tax id
     * deeper than that ancestor is judged bleed-through as well and passes them on. The deepest tax ids
     * are done first, so what a tax id passes on carries what it received.
     *
     * @param all the counts of the sample's tax ids
     */
    protected void moveBleedThrough(Collection<CountsPerTaxid> all) {
        Map<String, String> parents = new HashMap<>();
        List<CountsPerTaxid> deepestFirst = new ArrayList<>(all);
        for (CountsPerTaxid counts : all) {
            parents.put(counts.getTaxid(), counts.getParentTaxId());
        }
        deepestFirst.sort((a, b) -> Integer.compare(b.getLevel(), a.getLevel()));
        for (CountsPerTaxid counts : deepestFirst) {
            ReadErrorModel.Estimate estimate = estimates.get(counts.getTaxid());
            double[] own = attributed.get(counts.getTaxid());
            if (estimate == null || own == null || own[1] <= 0
                    || estimate.getVerdict() != ReadErrorModel.Verdict.BLEED_THROUGH) {
                continue;
            }
            for (String parent = parents.get(counts.getTaxid()); parent != null; parent = parents.get(parent)) {
                double[] up = attributed.get(parent);
                if (up != null) {
                    up[0] += own[0];
                    up[1] += own[1];
                    break;
                }
            }
            own[0] = 0;
            own[1] = 0;
        }
    }

    /**
     * Returns how far the hits of a tax id spread over its genome for the error model to judge by, see
     * {@link GDistEntropy#getRho}. A few reads cannot cover more parts of the genome than they are, so
     * below {@link ReadErrorModel#getRhoMin()} times the parts they cannot reach that value however
     * they spread. There {@code rho} tells a thin cover from hits in one place no better than the
     * counts do, and the error model is not to judge by it.
     *
     * @param counts the counts of the tax id
     * @return {@code rho}, or {@code NaN} if the tax id has no histogram or too few reads in it
     */
    protected double rho(CountsPerTaxid counts) {
        if (!(counts instanceof GDistCountsPerTaxid)) {
            return Double.NaN;
        }
        long[] histogram = ((GDistCountsPerTaxid) counts).getHistogram();
        long[] expected = histogram == null ? null : ((GDistCountsPerTaxid) counts).getExpected();
        if (expected == null) {
            return Double.NaN;
        }
        long reads = 0;
        for (long r : histogram) {
            reads += r;
        }
        if (reads < errorModel.getRhoMin() * Math.min(rhoParts, histogram.length)) {
            return Double.NaN;
        }
        return new GDistEntropy(histogram, expected).getRho(rhoParts);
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
        out.print(SPECIES_DISTANCE_COLUMN);
        out.print(';');
        out.print(SPECIES_DISTANCE_COLUMN + " low");
        out.print(';');
        out.print(SPECIES_DISTANCE_COLUMN + " high");
        out.print(';');
        for (String column : new String[] { ERROR_RATE_COLUMN, ERROR_KMERS_COLUMN, KMERS_CORRECTED_COLUMN,
                UNIQUE_KMERS_CORRECTED_COLUMN, KMERS_ATTRIBUTED_COLUMN, UNIQUE_KMERS_ATTRIBUTED_COLUMN,
                LAMBDA_COLUMN, GENOME_SHARE_COLUMN, CONSISTENCY_COLUMN,
                CONSISTENCY_LOW_COLUMN, CONSISTENCY_HIGH_COLUMN, VERDICT_COLUMN }) {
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
        double[] distance = gd == null ? new double[] { Double.NaN, Double.NaN, Double.NaN } : gd.getSpeciesEvoDistance();
        for (double d : distance) {
            printDouble(d, out);
            out.print(';');
        }
        printDouble(mu, out);
        out.print(';');
        double share = genomeShare(counts);
        ReadErrorModel.Estimate estimate = estimates == null ? null : estimates.get(counts.getTaxid());
        if (estimate == null) {
            out.print(";;;;;;;;;;;");
        } else {
            printDouble(estimate.getErrorKMers(), out);
            out.print(';');
            printDouble(estimate.getKMersCorrected(), out);
            out.print(';');
            printDouble(estimate.getUniqueKMersCorrected(), out);
            out.print(';');
            double[] moved = attributed == null ? null : attributed.get(counts.getTaxid());
            printDouble(moved == null ? Double.NaN : moved[0], out);
            out.print(';');
            printDouble(moved == null ? Double.NaN : moved[1], out);
            out.print(';');
            printDouble(estimate.getLambda(), out);
            out.print(';');
            printDouble(share, out);
            out.print(';');
            printDouble(estimate.getConsistency(), out);
            out.print(';');
            printDouble(estimate.getConsistencyLow(), out);
            out.print(';');
            printDouble(estimate.getConsistencyHigh(), out);
            out.print(';');
            if (estimate.getVerdict() != null) {
                out.print(estimate.getVerdict());
            }
            out.print(';');
        }
    }

    // An unknown value and one without a bound are both left empty: a consistency with a lower bound
    // but no upper one is one the hits do not bound, see ReadErrorModel.
    private static void printDouble(double value, PrintStream out) {
        if (!Double.isNaN(value) && !Double.isInfinite(value)) {
            out.print(DF.format(value));
        }
    }
}
