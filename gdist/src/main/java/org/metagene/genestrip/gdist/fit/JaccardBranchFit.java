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

import java.util.ArrayList;
import java.util.List;

import org.metagene.genestrip.gdist.goals.eval.ExactJaccard;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Fits the branch lengths of a tree to the evolutionary distances of the pairs of its genomes, as a
 * field of Jaccard indices gives them: what {@link BranchFit} needs, read off a {@link GDistJaccard}.
 * The genomes are those of the field sitting at a genome node, one per node.
 */
public class JaccardBranchFit {
    private final int k;
    private final boolean weighted;
    private final double estimatedError;

    private final List<Integer> fieldIndices = new ArrayList<>();
    private final List<SmallTaxIdNode> genomes = new ArrayList<>();
    // The exact indices to fit instead of the estimated ones, or null.
    private ExactJaccard exact;
    private int estimatedInstead;

    /**
     * Creates the fit.
     *
     * @param k              the length of the k-mers, for the distance of a Jaccard index
     * @param weighted       whether the pairs are weighted by how much of each was counted rather than
     *                       estimated, instead of being weighted alike
     * @param estimatedError the relative error assumed of an index arrived at by estimation throughout
     */
    public JaccardBranchFit(int k, boolean weighted, double estimatedError) {
        this.k = k;
        this.weighted = weighted;
        this.estimatedError = estimatedError;
    }

    /**
     * Has the exact Jaccard index of a pair fitted in place of the estimate wherever the given indices
     * hold that pair. For evaluation: it says how much of the residual belongs to the estimate rather
     * than to the sequences.
     *
     * @param exact the exact indices, or {@code null} for the estimate throughout
     */
    public void setExact(ExactJaccard exact) {
        this.exact = exact;
    }

    /**
     * Returns how many pairs the last fit took the estimate for although the exact indices were given,
     * i.e. how many of them those indices did not hold.
     *
     * @return the number of pairs
     */
    public int getEstimatedInstead() {
        return estimatedInstead;
    }

    /**
     * Returns the Jaccard index of two genomes as the fit takes it: the exact one where it is to hand and
     * the estimate otherwise.
     *
     * @param jaccard the field of estimated indices
     * @param i       the one genome, by its index among those of the fit
     * @param j       the other genome
     * @return the index
     */
    protected double index(GDistJaccard jaccard, int i, int j) {
        if (exact != null) {
            Double own = exact.get(genomes.get(i).getTaxId(), genomes.get(j).getTaxId());
            if (own != null) {
                return own;
            }
            estimatedInstead++;
        }
        return jaccard.get(fieldIndices.get(i), fieldIndices.get(j));
    }

    /**
     * Returns the genomes the fit covers, the leaves of the tree it fits, in the order the fit takes
     * them. Empty before {@link #fit(SmallTaxTree, GDistJaccard)}.
     *
     * @return the nodes of the genomes
     */
    public List<SmallTaxIdNode> getGenomes() {
        return genomes;
    }

    /**
     * Fits the branch lengths of a tree to the distances of the genomes of a field.
     *
     * @param tree    the tree whose branches are fitted
     * @param jaccard the field of Jaccard indices
     * @return the fit, its lengths and residuals computed
     */
    public BranchFit fit(SmallTaxTree tree, GDistJaccard jaccard) {
        fieldIndices.clear();
        genomes.clear();
        for (int g = 0; g < jaccard.getGenomes(); g++) {
            SmallTaxIdNode node = tree.getNodeByTaxId(jaccard.getNodeTaxId(g));
            if (node != null && node.getRankOrdinal() == Rank.GENOME.ordinal() && jaccard.getIndexAtNode(g) == 0) {
                fieldIndices.add(g);
                genomes.add(node);
            }
        }
        if (genomes.size() < 4) {
            throw new IllegalStateException("The fit needs at least four genomes at genome nodes, and the"
                    + " Jaccard field holds " + genomes.size() + ": with fewer, the branch lengths are read off"
                    + " the distances rather than fitted to them and no residual arises.");
        }
        estimatedInstead = 0;
        BranchFit res = new BranchFit(tree, genomes);
        res.fit(new BranchFit.Distances() {
            @Override
            public double getDistance(int i, int j) {
                return distance(index(jaccard, i, j));
            }

            @Override
            public double getWeight(int i, int j) {
                if (!weighted) {
                    return 1;
                }
                return weight(jaccard.get(fieldIndices.get(i), fieldIndices.get(j)),
                        jaccard.getKind(fieldIndices.get(i), fieldIndices.get(j)));
            }
        });
        return res;
    }

    /**
     * Returns the evolutionary distance of a Jaccard index, {@code 1 - j^(1/k)}, as {@code gdjaccardcsv}
     * gives it.
     *
     * @param jaccard the index
     * @return the distance
     */
    public double distance(double jaccard) {
        return 1 - Math.pow(Math.max(0, Math.min(1, jaccard)), 1.0 / k);
    }

    /**
     * Returns the weight of a pair's distance, the reciprocal of the variance its Jaccard index carries
     * into it.
     * <p>
     * What is known of that variance is how much of the pair's shared k-mers was counted and how much
     * estimated, which the kind of the index says: a pair counted at its meeting node carries the error
     * of the index alone, one scaled there carries the error of the share taken of a subtree as well, and
     * one estimated throughout rests on the independence assumption entirely. Taking the relative error
     * of the index as {@code e} for an estimated pair, half of it for a scaled one and a tenth for a
     * counted one, the distance inherits it through {@code dd/dj = -(1/k) j^(1/k - 1)}, so that
     * {@code sigma_d = (1/k) j^(1/k) e} and the weight is its reciprocal squared. A model and not a
     * measurement: it orders the pairs by how much of each is counted, which is the ordering that
     * matters, and takes the scale of the error from one configured number.
     *
     * @param jaccard the Jaccard index of the pair
     * @param kind    how it was arrived at, as {@link GDistJaccard} records it
     * @return the weight, greater for a pair more of which was counted
     */
    public double weight(double jaccard, byte kind) {
        double relative = kind == GDistJaccard.COUNTED ? estimatedError / 10
                : kind == GDistJaccard.SCALED ? estimatedError / 2 : estimatedError;
        double sigma = Math.pow(Math.max(1e-12, Math.min(1, jaccard)), 1.0 / k) * relative / k;
        return 1 / (sigma * sigma);
    }
}
