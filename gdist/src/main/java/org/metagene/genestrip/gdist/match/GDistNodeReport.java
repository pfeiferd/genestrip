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

import org.metagene.genestrip.gdist.topic.ChannelTopicFit;

/**
 * What the columns gdist adds to a node of a match are computed from, set on its counts before the result
 * is printed: the measures of its genome distribution, the larger part of the split of its hits and the
 * fit of the topic model to the sample. The getters of {@link GDistCountsPerTaxid} read from it.
 */
public class GDistNodeReport {
    private final GDistEntropy entropy;
    private final int rhoParts;
    private final NodeSplit.Part part;
    private final double share;
    private final int k;
    private final ChannelTopicFit.Result fit;

    /**
     * Creates the report.
     *
     * @param entropy  the measures of the genome distribution, or {@code null} without one
     * @param rhoParts the parts the distribution is coarsened to for {@code rho}
     * @param part     the larger part of the split of the hits, or {@code null} without one
     * @param share    the share of the node's k-mers one genome of its taxon carries, {@code NaN} if unknown
     * @param k        the k-mer size
     * @param fit      the fit of the topic model to the sample, or {@code null} without one
     */
    public GDistNodeReport(GDistEntropy entropy, int rhoParts, NodeSplit.Part part, double share, int k,
                           ChannelTopicFit.Result fit) {
        this.entropy = entropy;
        this.rhoParts = rhoParts;
        this.part = part;
        this.share = share;
        this.k = k;
        this.fit = fit;
    }

    public GDistEntropy getEntropy() {
        return entropy;
    }

    public int getRhoParts() {
        return rhoParts;
    }

    public NodeSplit.Part getPart() {
        return part;
    }

    public double getShare() {
        return share;
    }

    public ChannelTopicFit.Result getFit() {
        return fit;
    }

    /**
     * Returns the evolutionary distance that goes with a share of k-mers held: the share of positions at
     * which the organism differs if the k-mers it lacks were lost to point mutations alone.
     *
     * @param sharedFraction the share of a genome's k-mers at the node that the organism holds; taken as
     *                       one where it exceeds one
     * @return {@code 1 - f^(1/k)}, {@code NaN} if the share is unknown
     */
    public double evoDistance(double sharedFraction) {
        if (Double.isNaN(sharedFraction) || sharedFraction < 0 || k <= 0) {
            return Double.NaN;
        }
        return 1 - Math.pow(Math.min(1, sharedFraction), 1.0 / k);
    }
}
