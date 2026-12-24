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

/**
 * The topic model with binomial channels with contigs as the draws. The k-mers of a read are hit
 * together, in runs, the contigs of a node. Its run length {@code b = sum l^2 / sum l} is the mean
 * length of the run a hit k-mer lies in, so the {@code c} hits of a node are worth about {@code c / b}
 * independent draws within the node. A read spreads its k-mers over several nodes of its path, though, so
 * the reads {@code R} stay the draws of the sample, and the contigs divide them over the nodes: the
 * interval of the weights takes {@code R (q / b) / sum_m (q_m / b_m)} draws at a node, with {@code q}
 * the share of the counts the fit expects there, in place of {@code R q}. In the weights of the unknown members the carried and not carried
 * k-mers of a node count with {@code 1 / b}. A node without hits has the run length of the sample, the
 * hits over their draws.
 */
public class ContigChannelTopicFit extends ChannelTopicFit {
    // The sample the run length of the sample was computed for, and that run length.
    private Sample runSample;
    private double sampleRun;

    /**
     * Creates the fit; see {@link ChannelTopicFit#ChannelTopicFit}.
     *
     * @param model      the model of the database
     * @param tau        the scale of the prior from the spread, and of the prior on {@code e}
     * @param tauV       the scale of the prior on the share of an unknown member below its level
     * @param sigma      the share of the k-mers of a genome changed in one base that the database stores
     * @param iterations the number of EM iterations
     * @param k          the k-mer size
     * @param confidence the confidence level of the intervals of the weights and the abundances
     */
    public ContigChannelTopicFit(ChannelTopicModel model, double tau, double tauV, double sigma, int iterations,
                                 int k, double confidence) {
        super(model, tau, tauV, sigma, iterations, k, confidence);
    }

    /**
     * Returns the run length of a node: its own where it has hits, else that of the sample.
     *
     * @param node the node
     * @param s    the sample
     * @return the run length
     */
    protected double runLength(int node, Sample s) {
        return s.getKMers(node) > 0 ? s.getRunLength(node) : sampleRunLength(s);
    }

    /**
     * Returns the run length of the sample: its hits over their draws.
     *
     * @param s the sample
     * @return the run length, at least one
     */
    protected synchronized double sampleRunLength(Sample s) {
        if (runSample != s) {
            double hits = 0;
            double draws = 0;
            for (int i = 0; i < s.kmers.length; i++) {
                if (s.kmers[i] > 0) {
                    hits += s.kmers[i];
                    draws += s.kmers[i] / s.getRunLength(i);
                }
            }
            sampleRun = draws > 0 ? Math.max(1, hits / draws) : 1;
            runSample = s;
        }
        return sampleRun;
    }

    // The shares q the norm below was computed for, and sum_m q_m / b_m.
    private double[] normQ;
    private double norm;

    private synchronized double norm(double[] q, Sample s) {
        if (normQ != q) {
            double sum = 0;
            for (int i = 0; i < q.length; i++) {
                if (q[i] > 0) {
                    sum += q[i] / runLength(i, s);
                }
            }
            norm = sum;
            normQ = q;
        }
        return norm;
    }

    // The reads stay the draws of the sample: a read spreads its k-mers over several nodes of its path,
    // as a contig at each, so the contigs of different nodes are not independent. The contigs say only
    // how the reads divide over the nodes: in proportion to q / b, the expected hits over the run length.
    @Override
    protected double draws(int node, double q, Sample s, double[] allQ) {
        double n = norm(allQ, s);
        return n > 0 ? s.reads * (q / runLength(node, s)) / n : 0;
    }

    @Override
    protected double totalDraws(double[] q, Sample s) {
        return s.reads;
    }

    @Override
    protected double classWeight(int node, Sample s) {
        return 1 / runLength(node, s);
    }
}
