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
import org.metagene.genestrip.match.MDCDescription;
import org.metagene.genestrip.gdist.topic.ChannelTopicFit;

/**
 * The counts of a tax id with, for a node the genome distribution is measured at, the reads per part of
 * its genome (see {@link GDistCounter}). Reads without a k-mer with a position, or with an ambiguous one
 * only, are counted apart.
 * <p>
 * The histogram is only allocated once a read is counted, as most tax ids get none.
 */
public class GDistCountsPerTaxid extends CountsPerTaxid {
    private static final long serialVersionUID = 1L;

    /** The number of parts a genome is divided into. */
    private final int bins;
    /** The reads per part of the genome, {@code null} until a read is counted. */
    private long[] histogram;
    /** The reads without a k-mer with a position. */
    private long withoutPosition;
    /** The reads whose k-mers with a position are all ambiguous. */
    private long ambiguous;
    /** The node's k-mers per part of the genome, the expected distribution of the reads. */
    private long[] expected;
    /** The tax id of the node the genome measured on is from, for a node the distribution is measured at. */
    private String source;

    // What the columns gdist adds are computed from, set before the result is printed; not part of the
    // counts.
    private transient GDistNodeReport report;

    /**
     * Creates the counts; see {@link CountsPerTaxid#CountsPerTaxid(int, String, int)}.
     *
     * @param level            the level of the tax id in the tree
     * @param taxid            the tax id
     * @param maxReadSizeBytes the largest read size in bytes
     * @param bins             the number of parts a genome is divided into
     */
    public GDistCountsPerTaxid(int level, String taxid, int maxReadSizeBytes, int bins) {
        super(level, taxid, maxReadSizeBytes);
        this.bins = bins;
    }

    /**
     * Counts a read by the value its k-mer has in the positions.
     *
     * @param value {@link GDistPositions#NONE}, {@code 1..bins} for a part, or {@link GDistPositions#AMBIGUOUS}
     */
    public synchronized void countRead(int value) {
        if (value == GDistPositions.NONE) {
            withoutPosition++;
        } else if (value == GDistPositions.AMBIGUOUS) {
            ambiguous++;
        } else {
            if (histogram == null) {
                histogram = new long[bins];
            }
            histogram[value - 1]++;
        }
    }

    /**
     * Adds counts made elsewhere, by a {@link GDistCounter} for this tax id.
     *
     * @param histogram       the reads per part, {@code bins} long
     * @param withoutPosition the reads without a k-mer with a position
     * @param ambiguous       the reads with a k-mer with an ambiguous position only
     */
    public synchronized void addCounts(long[] histogram, long withoutPosition, long ambiguous) {
        if (histogram.length != bins) {
            throw new IllegalArgumentException("Expected " + bins + " parts, got " + histogram.length);
        }
        boolean any = false;
        for (long c : histogram) {
            any |= c > 0;
        }
        if (any) {
            if (this.histogram == null) {
                this.histogram = new long[bins];
            }
            for (int i = 0; i < bins; i++) {
                this.histogram[i] += histogram[i];
            }
        }
        this.withoutPosition += withoutPosition;
        this.ambiguous += ambiguous;
    }

    /**
     * Returns the reads per part of the genome.
     *
     * @return a copy of the histogram, or {@code null} if no read was counted in a part
     */
    public synchronized long[] getHistogram() {
        return histogram == null ? null : histogram.clone();
    }

    /**
     * Sets the k-mers the database stores at this node per part of the genome: the distribution its
     * histogram should follow if the reads come evenly from the whole genome, since a read counts in
     * the part of its k-mer at this node.
     *
     * @param expected the k-mers per part, {@code bins} long, or {@code null} if not known
     */
    public synchronized void setExpected(long[] expected) {
        if (expected != null && expected.length != bins) {
            throw new IllegalArgumentException("Expected " + bins + " parts, got " + expected.length);
        }
        this.expected = expected;
    }

    /**
     * Returns the k-mers the database stores at this node per part of the genome.
     *
     * @return the k-mers per part, or {@code null} if not known
     */
    public synchronized long[] getExpected() {
        return expected;
    }

    /**
     * Sets the tax id of the node the genome measured on is from: the genome laid out for this node, at
     * its genome node or the data node of its taxon.
     *
     * @param source the tax id, or {@code null}
     */
    public synchronized void setSource(String source) {
        this.source = source;
    }

    /**
     * Returns the tax id of the node the genome measured on is from.
     *
     * @return the tax id, or {@code null} if this node is not measured at
     */
    public synchronized String getSource() {
        return source;
    }

    /**
     * Returns the reads counted whose k-mer had no position.
     *
     * @return the number of reads without a position
     */
    public synchronized long getWithoutPosition() {
        return withoutPosition;
    }

    /**
     * Returns the reads counted whose k-mer had an ambiguous position.
     *
     * @return the number of reads with an ambiguous position
     */
    public synchronized long getAmbiguous() {
        return ambiguous;
    }

    /**
     * Sets what the columns gdist adds are computed from, before the result is printed.
     *
     * @param report the report, or {@code null} to leave the columns empty
     */
    public synchronized void setReport(GDistNodeReport report) {
        this.report = report;
    }

    private NodeSplit.Part part() {
        return report == null ? null : report.getPart();
    }

    // The topics at the node, empty without a fit.
    private int[] topics() {
        return report == null || report.getFit() == null ? new int[0] : report.getFit().getTopicsAt(getTaxid());
    }

    // The topic at the node if there is one only: several, genomes sitting there together, have no joint
    // interval or test.
    private int singleTopic() {
        int[] ts = topics();
        return ts.length == 1 ? ts[0] : -1;
    }

    /**
     * Returns the value of the column {@code genome distribution}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2001, name = "genome distribution", desc = "For a node the genome distribution is measured at (`gd.rank`) with reads, the reads per part of its genome as `[c1,c2,...]`. A read counts at every such node it has a *k*-mer at or below, in every part of the genome that one of these *k*-mers lies in, once per part, so a long read may count in several parts; the class of the read is not asked, and a read without a class counts as well.")
    public synchronized String getGenomeDistribution() {
        long[] h = getHistogram();
        if (h == null) {
            return null;
        }
        StringBuilder b = new StringBuilder("[");
        for (int i = 0; i < h.length; i++) {
            if (i > 0) {
                b.append(',');
            }
            b.append(h[i]);
        }
        return b.append(']').toString();
    }

    /**
     * Returns the value of the column {@code genome distribution entropy ratio}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2002, name = "genome distribution entropy ratio", desc = "`exp(H - E[H])`, with `H` the entropy of the `genome distribution` and `E[H]` the entropy expected for as many reads drawn from the node's *k*-mers per part; about one where the reads spread over the genome as its *k*-mers do, small where they cluster in a few parts.")
    public synchronized double getEntropyRatio() {
        GDistEntropy e = report == null ? null : report.getEntropy();
        return e == null ? Double.NaN : e.getEntropyRatio();
    }

    /**
     * Returns the value of the column {@code genome distribution p-value}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2003, name = "genome distribution p-value", desc = "The p-value of the G-test of the `genome distribution` against the node's *k*-mers per part, an approximation that wants about five reads per part.")
    public synchronized double getDistributionPValue() {
        GDistEntropy e = report == null ? null : report.getEntropy();
        return e == null ? Double.NaN : e.getGTestPValue();
    }

    /**
     * Returns the value of the column {@code genome distribution rho}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2004, name = "genome distribution rho", desc = "`1 / sum_j (p_j^2 / pi_j)` on the `genome distribution` coarsened to `gd.rhoParts` parts, with `p_j` the share of the reads and `pi_j` the share of the node's *k*-mers in part `j`; between zero and one; not corrected for the number of reads, so small for a few reads as for reads that cluster, and close to one for many reads spread as the *k*-mers are.")
    public synchronized double getRho() {
        GDistEntropy e = report == null ? null : report.getEntropy();
        return e == null ? Double.NaN : e.getRho(report.getRhoParts());
    }

    /**
     * Returns the value of the column {@code species genome}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2005, name = "species genome", desc = "The tax id of the node the genome measured on for the `genome distribution` is from.")
    public synchronized String getSpeciesGenome() {
        return getSource();
    }

    /**
     * Returns the value of the column {@code kmer depth}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2006, name = "kmer depth", desc = "The hits of a tax id are split into a deep and a thin part, and this and the following columns are of the larger part: the mean hits of a *k*-mer of that part. The split needs `kmerHitCounterBits=2`; without it there is one part, read from all hits.")
    public synchronized double getKMerDepth() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : p.getDepth();
    }

    /**
     * Returns the value of the column {@code genome share}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2007, name = "genome share", desc = "The share of the tax id's *k*-mers a genome at or below it carries on average, from the rows of the topic model (`gd.topicRows`); empty without them, which counts as one.")
    public synchronized double getGenomeShare() {
        return part() == null ? Double.NaN : report.getShare();
    }

    /**
     * Returns the value of the column {@code genome shared fraction}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2008, name = "genome shared fraction", desc = "The share of the *k*-mers a genome has at the tax id that the organism in the sample holds, the part's *k*-mers, hit or not, over those of a genome; above one where more are hit than one genome carries.")
    public synchronized double getGenomeSharedFraction() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : p.getCover();
    }

    /**
     * Returns the value of the column {@code genome shared fraction low}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2009, name = "genome shared fraction low", desc = "The lower bound of the confidence interval of `genome shared fraction` (`sharedFractionConfidence`), with the hits per *k*-mer taken as Poisson, so too narrow rather than too wide where the cover is uneven.")
    public synchronized double getGenomeSharedFractionLow() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : p.getCoverLow();
    }

    /**
     * Returns the value of the column {@code genome shared fraction high}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2010, name = "genome shared fraction high", desc = "The upper bound of that interval; empty where the hits do not bound the share, as when every *k*-mer was hit once.")
    public synchronized double getGenomeSharedFractionHigh() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : p.getCoverHigh();
    }

    /**
     * Returns the value of the column {@code genome evo distance}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2011, name = "genome evo distance", desc = "The evolutionary distance of the organism from the genomes of the tax id, `1 - f^(1/k)` with `f` the `genome shared fraction`, taken as one where it exceeds one; the share of positions at which the organism differs if the *k*-mers it lacks were lost to point mutations alone.")
    public synchronized double getGenomeEvoDistance() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : report.evoDistance(p.getCover());
    }

    /**
     * Returns the value of the column {@code genome evo distance low}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2012, name = "genome evo distance low", desc = "The lower bound of `genome evo distance`, from the upper bound of `genome shared fraction`; nought where that is not bounded.")
    public synchronized double getGenomeEvoDistanceLow() {
        // A high share is a low distance, so the bounds change places. A share that is not bounded above
        // leaves a distance of nought possible.
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : report.evoDistance(p.getCoverHigh());
    }

    /**
     * Returns the value of the column {@code genome evo distance high}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2013, name = "genome evo distance high", desc = "The upper bound of `genome evo distance`, from the lower bound of `genome shared fraction`.")
    public synchronized double getGenomeEvoDistanceHigh() {
        NodeSplit.Part p = part();
        return p == null ? Double.NaN : report.evoDistance(p.getCoverLow());
    }

    /**
     * Returns the value of the column {@code topic weight}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2014, name = "topic weight", desc = "With `gd.topics`: the weight of the topics at the node in the topic model with binomial channels (`gdtopics`), the genome at a genome node and the unknown member at an inner node of the taxonomy, their share of the hits without errors; the weights of a sample sum to one.")
    public synchronized double getTopicWeight() {
        int[] ts = topics();
        if (ts.length == 0) {
            return Double.NaN;
        }
        double w = 0;
        for (int t : ts) {
            w += report.getFit().getWeight(t);
        }
        return w;
    }

    /**
     * Returns the value of the column {@code topic weight low}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2015, name = "topic weight low", desc = "The lower bound of the interval of `topic weight` (`gd.topicConfidence`), from the Fisher information with the classified reads as the draws; none for a weight of zero.")
    public synchronized double getTopicWeightLow() {
        int t = singleTopic();
        return t < 0 ? Double.NaN : report.getFit().getWeightLow(t);
    }

    /**
     * Returns the value of the column {@code topic weight high}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2016, name = "topic weight high", desc = "The upper bound of that interval.")
    public synchronized double getTopicWeightHigh() {
        int t = singleTopic();
        return t < 0 ? Double.NaN : report.getFit().getWeightHigh(t);
    }

    /**
     * Returns the value of the column {@code topic depth}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2017, name = "topic depth", desc = "The depth of the topics at the node, the mean hits of a *k*-mer they carry.")
    public synchronized double getTopicDepth() {
        int[] ts = topics();
        double w = 0;
        double d = 0;
        for (int t : ts) {
            w += report.getFit().getWeight(t);
            d += report.getFit().getWeight(t) * report.getFit().getDepth(t);
        }
        return w > 0 ? d / w : Double.NaN;
    }

    /**
     * Returns the value of the column {@code topic share below}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2018, name = "topic share below", desc = "For an unknown member, the share of its hits below its level.")
    public synchronized double getTopicShareBelow() {
        int[] ts = topics();
        return ts.length == 0 ? Double.NaN : report.getFit().getShareBelow(ts[0]);
    }

    /**
     * Returns the value of the column {@code topic abundance}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2019, name = "topic abundance", desc = "The share of the organisms: the weight over the hold of one organism of the topic (the *k*-mers one genome holds at the node and above, for an inner node averaged over its species and within a species weighted by these *k*-mers), normalised over all topics; the abundances sum to one.")
    public synchronized double getTopicAbundance() {
        int[] ts = topics();
        if (ts.length == 0) {
            return Double.NaN;
        }
        double a = 0;
        for (int t : ts) {
            a += report.getFit().getAbundance(t);
        }
        return a;
    }

    /**
     * Returns the value of the column {@code topic abundance low}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2020, name = "topic abundance low", desc = "The lower bound of the interval of `topic abundance`, from that of the weights by the delta method; it leaves out how far the hold of one organism varies within the topic.")
    public synchronized double getTopicAbundanceLow() {
        int t = singleTopic();
        return t < 0 ? Double.NaN : report.getFit().getAbundanceLow(t);
    }

    /**
     * Returns the value of the column {@code topic abundance high}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2021, name = "topic abundance high", desc = "The upper bound of that interval.")
    public synchronized double getTopicAbundanceHigh() {
        int t = singleTopic();
        return t < 0 ? Double.NaN : report.getFit().getAbundanceHigh(t);
    }

    /**
     * Returns the value of the column {@code topic fit p-value}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2022, name = "topic fit p-value", desc = "For a genome, the p-value of the test whether the hits the fit gives it lie along its path as its row says, by the G statistic with the reads of the genome as the draws; a small value says the organism is a relative of the genome rather than the genome.")
    public synchronized double getTopicFitPValue() {
        int t = singleTopic();
        return t < 0 ? Double.NaN : report.getFit().getFitPValue(t);
    }

    /**
     * Returns the value of the column {@code topic error share}.
     *
     * @return the value, {@code NaN} or {@code null} if there is none
     */
    @MDCDescription(pos = 2023, name = "topic error share", desc = "In the row of the root, the share of the sample's hits that sequencing errors made.")
    public synchronized double getTopicErrorShare() {
        ChannelTopicFit.Result fit = report == null ? null : report.getFit();
        return fit != null && getTaxid() != null && getTaxid().equals(fit.getRootTaxId()) ? fit.getErrorShare()
                : Double.NaN;
    }
}
