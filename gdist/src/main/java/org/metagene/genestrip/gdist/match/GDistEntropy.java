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

import org.apache.commons.math3.distribution.ChiSquaredDistribution;

/**
 * How evenly the reads of a node spread over its genome, measured against the distribution of the
 * node's k-mers over the parts of the genome. A read counts in the part of one of its k-mers at or
 * below the node (see {@link GDistCounter}), so if reads come evenly from the whole genome, the
 * histogram follows the k-mers the database holds per part, and not the length of the parts.
 * <p>
 * An instance holds one node's histogram and k-mers per part and gives three measures, each computed
 * once when first asked for. The entropy ratio is {@code exp(H - E[H])}, with {@code H} the entropy of
 * the histogram and {@code E[H]} the entropy expected for the same number of reads drawn from the
 * k-mer distribution: about one where the reads spread as expected, small where they cluster in a
 * few parts. Comparing with the expected entropy rather than the largest possible one keeps a node
 * with few reads from looking clustered only because few parts can be hit. The p-value is that of
 * the G-test of the histogram against the k-mer distribution, with one degree of freedom less than
 * the parts holding k-mers; it is an approximation that wants about five reads per such part.
 * <p>
 * The third, {@code rho}, is the spread the topic model reads: {@code 1 / sum_j (p_j^2 / pi_j)}, on
 * the histogram coarsened to fewer parts, with {@code p_j} the share of the reads in part {@code j}
 * and {@code pi_j} the share of the node's k-mers there. It is the effective number of parts the
 * reads cover, relative to the parts the k-mers cover, lies between zero and one, and is one only if
 * the reads lie as the k-mers do. With {@code chi^2 = sum_j (p_j - pi_j)^2 / pi_j} it is
 * {@code 1 / (1 + chi^2)}. Unlike the entropy ratio it is not corrected for the number of reads: a
 * few reads cannot reach more parts than they are, so {@code rho} is small for them as it is for
 * reads that cluster. Many reads spread as the k-mers are bring it close to one. The coarser the
 * parts, the fewer reads a genome needs to reach a given {@code rho}.
 */
public final class GDistEntropy {
    // Standard deviations the summation over a binomial reaches on either side of its mean.
    private static final double SDS = 12;

    private final long[] histogram;
    private final long[] expected;
    private final long reads;
    private final long kmers;
    private final double entropy;
    // Computed when first asked for.
    private double expectedEntropy = Double.NaN;
    private double pValue = Double.NaN;
    private boolean pValueDone;

    /**
     * Creates the measures of one node.
     *
     * @param histogram the reads per part
     * @param expected  the k-mers per part, as many parts as the histogram has
     */
    public GDistEntropy(long[] histogram, long[] expected) {
        if (histogram.length != expected.length) {
            throw new IllegalArgumentException("Histogram and k-mers differ in parts: " + histogram.length
                    + " and " + expected.length);
        }
        this.histogram = histogram;
        this.expected = expected;
        reads = sum(histogram);
        kmers = sum(expected);
        entropy = entropy(histogram);
    }

    /**
     * Returns the number of reads in the histogram.
     *
     * @return the reads
     */
    public long getReads() {
        return reads;
    }

    /**
     * Returns the entropy (natural logarithm) of the histogram.
     *
     * @return the entropy, {@code 0} without reads
     */
    public double getEntropy() {
        return entropy;
    }

    /**
     * Returns the expected entropy of the histogram of as many reads drawn independently from the k-mers
     * per part. The count of each part is binomial, so the expectation is summed part by part, each
     * over its binomial distribution.
     *
     * @return the expected entropy
     */
    public double getExpectedEntropy() {
        if (Double.isNaN(expectedEntropy)) {
            double h = 0;
            if (reads > 1) {
                for (long e : expected) {
                    if (e > 0) {
                        h += expectedTerm(reads, (double) e / kmers);
                    }
                }
            }
            expectedEntropy = h;
        }
        return expectedEntropy;
    }

    /**
     * Returns {@code exp(H - E[H])}: the effective number of parts the reads cover, relative to the
     * number expected for as many reads drawn from the k-mers per part.
     *
     * @return the ratio, or {@code NaN} if there are no reads or no k-mers
     */
    public double getEntropyRatio() {
        return reads == 0 || kmers == 0 ? Double.NaN : Math.exp(entropy - getExpectedEntropy());
    }

    /**
     * Returns the p-value of the G-test of the histogram against the k-mers per part:
     * {@code G = 2 sum c ln(c / (n p))}, chi-squared with one degree of freedom less than the parts
     * that hold k-mers.
     *
     * @return the p-value, or {@code NaN} if there are no reads, or fewer than two parts hold k-mers, or
     *         a read lies in a part without k-mers
     */
    public double getGTestPValue() {
        if (!pValueDone) {
            pValueDone = true;
            int parts = 0;
            double g = 0;
            for (int i = 0; i < histogram.length; i++) {
                if (expected[i] > 0) {
                    parts++;
                    if (histogram[i] > 0) {
                        g += histogram[i] * Math.log(histogram[i] / (reads * ((double) expected[i] / kmers)));
                    }
                } else if (histogram[i] > 0) {
                    return pValue;
                }
            }
            if (reads > 0 && parts >= 2) {
                pValue = 1 - new ChiSquaredDistribution(null, parts - 1).cumulativeProbability(Math.max(0, 2 * g));
            }
        }
        return pValue;
    }

    /**
     * Returns {@code 1 / sum_j (p_j^2 / pi_j)} on the histogram and the k-mers coarsened to the given
     * number of parts, with {@code p_j} the share of the reads and {@code pi_j} the share of the k-mers
     * in part {@code j}: the effective number of parts the reads cover, relative to the parts the
     * node's k-mers cover.
     *
     * @param parts the number of coarse parts; more than the histogram has are taken as its number
     * @return {@code rho}, between zero and one, or {@code NaN} if there are no reads or no k-mers;
     *         zero if a read lies in a part without k-mers
     */
    public double getRho(int parts) {
        if (reads == 0 || kmers == 0) {
            return Double.NaN;
        }
        int p = Math.min(parts, histogram.length);
        long[] h = coarsen(histogram, p);
        long[] e = coarsen(expected, p);
        double sum = 0;
        for (int j = 0; j < p; j++) {
            if (h[j] > 0) {
                if (e[j] == 0) {
                    return 0;
                }
                double share = (double) h[j] / reads;
                sum += share * share / ((double) e[j] / kmers);
            }
        }
        return 1 / sum;
    }

    /**
     * Coarsens counts per part to fewer parts: part {@code b} of {@code n} falls into part
     * {@code b * parts / n}, so that the coarse parts are equal where {@code parts} divides {@code n}.
     *
     * @param counts the counts per part
     * @param parts  the number of coarse parts, between one and the length of {@code counts}
     * @return the counts per coarse part
     */
    static long[] coarsen(long[] counts, int parts) {
        if (parts < 1 || parts > counts.length) {
            throw new IllegalArgumentException("Cannot coarsen " + counts.length + " parts to " + parts);
        }
        long[] res = new long[parts];
        for (int b = 0; b < counts.length; b++) {
            res[(int) ((long) b * parts / counts.length)] += counts[b];
        }
        return res;
    }

    private static double entropy(long[] counts) {
        long n = sum(counts);
        double h = 0;
        for (long c : counts) {
            if (c > 0) {
                double p = (double) c / n;
                h -= p * Math.log(p);
            }
        }
        return h;
    }

    // E[-(X/n) ln(X/n)] for X binomial(n, p), summed outward from the mode.
    private static double expectedTerm(long n, double p) {
        if (p >= 1) {
            return 0;
        }
        double sd = Math.sqrt(n * p * (1 - p));
        long mode = Math.min(n, (long) Math.floor((n + 1) * p));
        long lo = Math.max(0, (long) Math.floor(mode - SDS * sd - 10));
        long hi = Math.min(n, (long) Math.ceil(mode + SDS * sd + 10));
        double ratio = p / (1 - p);
        // Unnormalized probabilities relative to the mode, by the ratio of successive terms.
        double sumW = 0;
        double sumWF = 0;
        double w = 1;
        for (long x = mode; x <= hi; x++) {
            if (x > mode) {
                w *= (double) (n - x + 1) / x * ratio;
            }
            sumW += w;
            sumWF += w * f(x, n);
        }
        w = 1;
        for (long x = mode - 1; x >= lo; x--) {
            w *= (double) (x + 1) / (n - x) / ratio;
            sumW += w;
            sumWF += w * f(x, n);
        }
        return sumWF / sumW;
    }

    private static double f(long x, long n) {
        if (x == 0) {
            return 0;
        }
        double q = (double) x / n;
        return -q * Math.log(q);
    }

    private static long sum(long[] values) {
        long s = 0;
        for (long v : values) {
            s += v;
        }
        return s;
    }
}
