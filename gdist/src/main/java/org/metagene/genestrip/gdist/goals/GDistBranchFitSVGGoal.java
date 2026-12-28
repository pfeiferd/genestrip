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
package org.metagene.genestrip.gdist.goals;

import java.io.IOException;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.Locale;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.fit.BranchFit;
import org.metagene.genestrip.gdist.goals.eval.ExactJaccard;
import org.metagene.genestrip.gdist.fit.JaccardBranchFit;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.goals.refseq.SVGTaxTreeGoal;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.EvoDistanceEstimator;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Draws the database's tree as {@code svgtaxtree} does, but with the branch lengths {@code gdbranchfit}
 * fits to the measured distances of the genomes in place of the distance portions the estimate over the
 * database's own counters gives. The indentation of a node is then the length of its branch as the fit
 * determines it, and the distance printed beside it is its distance from the root rather than the
 * largest distance to a genome below it.
 * <p>
 * Set beside the tree of {@code gdjaccardtreesvg}, which is the tree the distances imply, this is
 * the same distances read on the tree the reference collection gives: the one asks what tree the
 * sequences say, the other how well the established tree accounts for them. A branch of a chain the
 * distances cannot tell apart carries the length of the chain at its last edge and nothing at the
 * others, as the CSV of {@code gdbranchfit} reports it.
 *
 * @param <P> the project type
 */
public class GDistBranchFitSVGGoal<P extends GSProject> extends SVGTaxTreeGoal<P> {
    private final GDistJaccardGoal<P> jaccardGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<Database, P> ftDBGoal;
    private final ObjectGoal<Database, P> jaccardTreeDBGoal;
    private final ObjectGoal<ExactJaccard, P> exactGoal;
    // Computed once per drawing: the indentation needs it before the distances are asked for.
    private BranchFit fit;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param jaccardGoal the goal of the Jaccard field
     * @param dbGoal      the goal loading the database, for its tree
     * @param ftDBGoal    the goal loading the refined database of Genestrip-FT, for its tree
     * @param jaccardTreeDBGoal the goal loading the database built on the estimated tree, for its tree
     * @param exactGoal   the goal of the exact Jaccard indices, for {@code gd.branchFitExact}
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistBranchFitSVGGoal(P project, GoalKey key, GDistJaccardGoal<P> jaccardGoal,
                                 ObjectGoal<Database, P> dbGoal, ObjectGoal<Database, P> ftDBGoal,
                                 ObjectGoal<Database, P> jaccardTreeDBGoal, ObjectGoal<ExactJaccard, P> exactGoal, Goal<P>... deps) {
        super(project, key, dbGoal, Goal.append(deps, jaccardGoal, ftDBGoal, jaccardTreeDBGoal, exactGoal));
        this.jaccardGoal = jaccardGoal;
        this.dbGoal = dbGoal;
        this.ftDBGoal = ftDBGoal;
        this.jaccardTreeDBGoal = jaccardTreeDBGoal;
        this.exactGoal = exactGoal;
    }


    /**
     * Returns the exact Jaccard indices to fit instead of the estimated ones, or {@code null} where
     * {@code gd.branchFitExact} is off.
     *
     * @return the indices, or {@code null}
     */
    protected ExactJaccard getExact() {
        if (!booleanConfigValue(GDistConfigKey.GD_EXACT_JACCARD)) {
            return null;
        }
        ExactJaccard res = exactGoal.get();
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Fitting the exact Jaccard index of " + res.getPairs()
                    + " pairs in place of the estimate.");
        }
        return res;
    }

    @Override
    public boolean isWeakDependency(Goal<P> toGoal) {
        // The exact indices are computed only where they are asked for.
        return super.isWeakDependency(toGoal)
                || (toGoal == exactGoal && !booleanConfigValue(GDistConfigKey.GD_EXACT_JACCARD));
    }

    /**
     * Returns the database whose tree the branch lengths are fitted to, which
     * {@code gd.branchFitTree} chooses. Being object goals, only the one asked for is loaded.
     *
     * @return the database
     */
    protected Database getFitDatabase() {
        switch ((GDistConfigKey.BranchFitTree) configValue(GDistConfigKey.GD_BRANCH_FIT_TREE)) {
            case FTDB:
                return ftDBGoal.get();
            case JACCARD_TREE_DB:
                return jaccardTreeDBGoal.get();
            default:
                return dbGoal.get();
        }
    }

    /**
     * Returns the tree the branch lengths are fitted to, that of {@link #getFitDatabase()}.
     *
     * @return the tree
     */
    protected SmallTaxTree getFitTree() {
        return getFitDatabase().getTaxTree();
    }

    /**
     * Returns the tree drawn, which is the one the lengths are fitted to.
     *
     * @return the tree
     */
    @Override
    protected SmallTaxTree getTaxTree() {
        return getFitTree();
    }

    /**
     * Returns the k-mers per tax id of the database drawn, so that the counts beside the nodes are those
     * of the tree shown and not of another database's.
     *
     * @return the k-mers per tax id
     */
    @Override
    protected it.unimi.dsi.fastutil.objects.Object2LongMap<String> getStats() {
        return getFitDatabase().getStats();
    }


    /**
     * Returns {@code true}: the drawing is of the fitted lengths, so the indentation follows them and not
     * the stored k-mers, whatever {@code svgNodeIndentBasis} says.
     *
     * @return {@code true}
     */
    @Override
    protected boolean isDistanceIndent() {
        return true;
    }

    /**
     * Returns {@code null}: every node is indented by its fitted length, the genomes included, since the
     * fit has a length for each of them and it is the pendant edges that an incomplete assembly shows up
     * in.
     *
     * @return {@code null}
     */
    @Override
    protected Rank getDistanceIndentBelowRank() {
        return null;
    }

    /**
     * Returns the fitted lengths as the distances of the drawing: per node its distance from the root and
     * the length of the branch from its parent to itself.
     *
     * @return the distances, by the node
     */
    @Override
    protected Map<SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> getDistances() {
        BranchFit fit = getFit();
        SmallTaxTree tree = getFitTree();
        Map<SmallTaxIdNode, Double> deepest = deepest(fit);
        Map<SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> res = new HashMap<>();
        for (SmallTaxIdNode node : tree) {
            double depth = fit.getDepth(node);
            double length = fit.isChainRepresentative(node) ? fit.getLength(node) : 0;
            res.put(node, new EvoDistanceEstimator.DistanceInfo(node, depth, length, branch(fit, node, deepest)));
        }
        return res;
    }

    /**
     * Returns the fit, made once for the drawing.
     *
     * @return the fit
     */
    protected BranchFit getFit() {
        if (fit == null) {
            GDistJaccard jaccard;
            try {
                jaccard = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
            if (jaccard == null) {
                throw new IllegalStateException("No Jaccard field in " + jaccardGoal.getFile());
            }
            JaccardBranchFit jaccardFit = new JaccardBranchFit(intConfigValue(GSConfigKey.KMER_SIZE),
                    booleanConfigValue(GDistConfigKey.GD_BRANCH_FIT_WEIGHTED),
                    doubleConfigValue(GDistConfigKey.GD_BRANCH_FIT_ESTIMATED_ERROR));
            jaccardFit.setExact(getExact());
            fit = jaccardFit.fit(getFitTree(), jaccard);
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Drawing " + fit.getUnknowns() + " fitted branch lengths of "
                        + fit.getNodes().size() + " nodes; the distances leave a root-mean-square residual of "
                        + String.format(Locale.US, "%.6g", fit.getResidual()) + " over " + fit.getPairs()
                        + " pairs.");
            }
        }
        return fit;
    }

    /**
     * Returns the pixels per unit of fitted length: what {@code svgNodeIndentFactor} says where it is
     * set, and otherwise a factor of its own, since a length in units of mutation per base has no scale
     * in common with the share of a maximum the k-mer indentation uses. The factor derived puts the
     * genome farthest from the root at sixty lines' width from it, whatever the distances happen to be,
     * so that the drawing fills its width at any scale of divergence.
     *
     * @param fontSize the font size of the drawing
     * @return the factor
     */
    @Override
    protected double getNodeIndentFactor(int fontSize) {
        double configured = super.getNodeIndentFactor(fontSize);
        if (configured > 0) {
            return configured;
        }
        double deepest = 0;
        BranchFit own = getFit();
        for (SmallTaxIdNode node : own.getNodes()) {
            deepest = Math.max(deepest, own.getDepth(node));
        }
        return deepest > 0 ? 60.0 * fontSize / deepest : 0;
    }

    /**
     * Returns the greatest depth below each node of the fit, for the branch the drawing marks as the
     * longest path.
     *
     * @param fit the fit
     * @return the greatest depth below each node
     */
    protected Map<SmallTaxIdNode, Double> deepest(BranchFit fit) {
        Map<SmallTaxIdNode, Double> res = new IdentityHashMap<>();
        // The nodes have a parent before its children, so going backwards has the children done first.
        for (int i = fit.getNodes().size() - 1; i >= 0; i--) {
            SmallTaxIdNode node = fit.getNodes().get(i);
            double max = fit.getDepth(node);
            for (SmallTaxIdNode child : fit.getChildren(node)) {
                max = Math.max(max, res.getOrDefault(child, 0.0));
            }
            res.put(node, max);
        }
        return res;
    }

    /**
     * Returns the child of a node that the deepest genome below it lies under, which is the branch the
     * drawing marks.
     *
     * @param fit     the fit
     * @param node    the node
     * @param deepest the greatest depth below each node
     * @return the child, or {@code null} where the node has none in the fit
     */
    protected SmallTaxIdNode branch(BranchFit fit, SmallTaxIdNode node, Map<SmallTaxIdNode, Double> deepest) {
        SmallTaxIdNode res = null;
        double max = -1;
        for (SmallTaxIdNode child : fit.getChildren(node)) {
            double below = deepest.getOrDefault(child, 0.0);
            if (below > max) {
                max = below;
                res = child;
            }
        }
        return res;
    }
}
