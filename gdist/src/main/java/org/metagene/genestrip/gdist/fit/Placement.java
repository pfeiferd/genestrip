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

import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Places a genome that a fitted tree does not contain on the edge of it that the measured distances
 * support: the use the independence of the distances from the taxonomy is good for beyond reassurance.
 * A genome whose position is not known can be entered into a database at a guess, and where it belongs
 * is then read off the sequences rather than off the guess.
 * <p>
 * An edge is a candidate for carrying the genome, and what each candidate costs is read as follows. The
 * genome hangs by a branch of length {@code x} from a point that divides the candidate edge into
 * {@code x1} towards the parent and {@code x2} towards the child; the distance from there to a genome of
 * the tree is then {@code x + x1 + D(parent, h)} for a genome outside the candidate's subtree and
 * {@code x + x2 + D(child, h)} for one inside it, {@code D} being the fitted distance. That is linear in
 * {@code x} and {@code x1}, the two are fitted to the measured distances by least squares under
 * {@code x >= 0} and {@code 0 <= x1 <= } the edge's length, and the candidate's cost is the residual that
 * remains. The edge of least cost is the placement the sequences support.
 * <p>
 * The tree itself is not refitted for each candidate: the edge is divided and nothing else moves, so the
 * distances between the genomes already there are unaffected and the candidates differ in the residual
 * over the new genome's own pairs alone, which is the comparison wanted. The candidates are the edges
 * along the path from the nearest genome by measured distance up to the root --- the genome as the
 * nearest one's sister, as the sister of its species, of its genus, and so on. A placement outside that
 * lineage is not considered, the nearest genome being the one the sequences put it closest to.
 */
public class Placement {
    /** What a candidate edge costs, and what the genome's branch would be if it were chosen. */
    public static class Candidate {
        private final SmallTaxIdNode node;
        private final double residual;
        private final double branch;
        private final double towardsParent;

        Candidate(SmallTaxIdNode node, double residual, double branch, double towardsParent) {
            this.node = node;
            this.residual = residual;
            this.branch = branch;
            this.towardsParent = towardsParent;
        }

        /**
         * Returns the node whose edge to its parent would carry the genome.
         *
         * @return the node
         */
        public SmallTaxIdNode getNode() {
            return node;
        }

        /**
         * Returns the root-mean-square residual over the new genome's pairs if it were placed here.
         *
         * @return the residual
         */
        public double getResidual() {
            return residual;
        }

        /**
         * Returns the length of the branch the genome would hang by.
         *
         * @return the length
         */
        public double getBranch() {
            return branch;
        }

        /**
         * Returns how far down the candidate edge, from its parent, the genome would be attached.
         *
         * @return the length towards the parent
         */
        public double getTowardsParent() {
            return towardsParent;
        }
    }

    /** The measured distances of the genome being placed to the genomes of the tree. */
    public interface Distances {
        /**
         * Returns the measured distance of the genome being placed to a genome of the tree.
         *
         * @param genome the genome of the tree, by its index among them
         * @return the distance
         */
        double getDistance(int genome);
    }

    private final BranchFit fit;
    private final List<SmallTaxIdNode> genomes;

    /**
     * Creates the placement on a fitted tree.
     *
     * @param fit     the tree with its branch lengths fitted, which does not contain the genome to place
     * @param genomes the genomes of that tree, in the order the distances take them
     */
    public Placement(BranchFit fit, List<SmallTaxIdNode> genomes) {
        this.fit = fit;
        this.genomes = genomes;
    }

    /**
     * Returns the candidate edges, the best first.
     *
     * @param distances the measured distances of the genome being placed to the genomes of the tree
     * @return the candidates, in order of what they cost, or empty where the tree has no genome
     */
    public List<Candidate> place(Distances distances) {
        List<Candidate> res = new ArrayList<>();
        int nearest = nearest(distances);
        if (nearest < 0) {
            return res;
        }
        for (SmallTaxIdNode node = genomes.get(nearest); node != null && node != fit.getRoot();
                node = node.getParent()) {
            res.add(cost(node, distances));
        }
        res.sort((one, other) -> Double.compare(one.getResidual(), other.getResidual()));
        return res;
    }

    /**
     * Returns the genome of the tree nearest to the one being placed.
     *
     * @param distances the measured distances
     * @return its index among the genomes, or -1 where there is none
     */
    public int nearest(Distances distances) {
        int res = -1;
        double best = Double.POSITIVE_INFINITY;
        for (int i = 0; i < genomes.size(); i++) {
            double d = distances.getDistance(i);
            if (d < best) {
                best = d;
                res = i;
            }
        }
        return res;
    }

    /**
     * Returns what it costs to attach the genome to the edge from a node to its parent.
     *
     * @param node      the node whose edge is the candidate
     * @param distances the measured distances
     * @return the candidate
     */
    protected Candidate cost(SmallTaxIdNode node, Distances distances) {
        double edge = fit.getLength(node);
        SmallTaxIdNode parent = node.getParent();
        int n = genomes.size();
        // Per genome: whether it lies outside the candidate's subtree, and what the fixed part of the
        // distance to it is, so that the prediction is x + sign * x1 + constant.
        double[] constant = new double[n];
        double[] sign = new double[n];
        double[] measured = new double[n];
        for (int i = 0; i < n; i++) {
            boolean below = isBelow(genomes.get(i), node);
            sign[i] = below ? -1 : 1;
            constant[i] = below ? edge + fit.getDistance(node, genomes.get(i))
                    : fit.getDistance(parent, genomes.get(i));
            measured[i] = distances.getDistance(i);
        }
        double[] solution = solve(constant, sign, measured, edge);
        double x = solution[0];
        double towardsParent = solution[1];
        double sum = 0;
        for (int i = 0; i < n; i++) {
            double r = x + sign[i] * towardsParent + constant[i] - measured[i];
            sum += r * r;
        }
        return new Candidate(node, n == 0 ? 0 : Math.sqrt(sum / n), x, towardsParent);
    }

    // Whether a node lies at or below another.
    private boolean isBelow(SmallTaxIdNode node, SmallTaxIdNode of) {
        for (SmallTaxIdNode n = node; n != null; n = n.getParent()) {
            if (n == of) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns the branch of the genome and the part of the candidate edge above the point it attaches at,
     * fitted to the measured distances by least squares: the two unknowns of
     * {@code x + sign * x1 + constant}, held to {@code x >= 0} and {@code 0 <= x1 <= edge}. With two
     * unknowns and a box, the solution is the unconstrained one where that lies inside the box, and
     * otherwise the best point of a side of it, of which there are four to try.
     *
     * @param constant the fixed part of the predicted distance to each genome
     * @param sign     whether the part towards the parent is added or subtracted, per genome
     * @param measured the measured distance to each genome
     * @param edge     the length of the candidate edge
     * @return the branch and the part towards the parent
     */
    protected double[] solve(double[] constant, double[] sign, double[] measured, double edge) {
        int n = measured.length;
        if (n == 0) {
            return new double[] { 0, 0 };
        }
        // The normal equations of sum (x + sign * x1 + constant - measured)^2 in (x, x1).
        double sumSign = 0;
        double sumRest = 0;
        double sumSignRest = 0;
        for (int i = 0; i < n; i++) {
            double rest = constant[i] - measured[i];
            sumSign += sign[i];
            sumRest += rest;
            sumSignRest += sign[i] * rest;
        }
        double[] best = null;
        double bestError = Double.POSITIVE_INFINITY;
        // n x + sumSign x1 = -sumRest ; sumSign x + n x1 = -sumSignRest
        double determinant = (double) n * n - sumSign * sumSign;
        if (Math.abs(determinant) > 1e-12) {
            double x = (-sumRest * n + sumSignRest * sumSign) / determinant;
            double x1 = (-sumSignRest * n + sumRest * sumSign) / determinant;
            if (x >= 0 && x1 >= 0 && x1 <= edge) {
                best = new double[] { x, x1 };
                bestError = error(constant, sign, measured, x, x1);
            }
        }
        // The sides of the box: either unknown held at one of its bounds, the other fitted alone.
        for (double x1 : new double[] { 0, edge }) {
            double x = Math.max(0, (-sumRest - sumSign * x1) / n);
            double error = error(constant, sign, measured, x, x1);
            if (error < bestError) {
                bestError = error;
                best = new double[] { x, x1 };
            }
        }
        double x1 = Math.max(0, Math.min(edge, -sumSignRest / n));
        double error = error(constant, sign, measured, 0, x1);
        if (error < bestError) {
            best = new double[] { 0, x1 };
        }
        return best;
    }

    private double error(double[] constant, double[] sign, double[] measured, double x, double x1) {
        double res = 0;
        for (int i = 0; i < measured.length; i++) {
            double r = x + sign[i] * x1 + constant[i] - measured[i];
            res += r * r;
        }
        return res;
    }
}
