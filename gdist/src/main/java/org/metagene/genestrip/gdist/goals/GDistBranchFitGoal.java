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

import java.io.BufferedOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.util.Collections;
import java.util.List;
import java.util.Locale;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.fit.BranchFit;
import org.metagene.genestrip.gdist.goals.eval.ExactJaccard;
import org.metagene.genestrip.gdist.fit.JaccardBranchFit;
import org.metagene.genestrip.gdist.match.BranchFitReporter;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.goals.DBInfoGoal;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Fits the lengths of the branches of the database's tree to the evolutionary distances of the pairs of
 * its genomes and writes the result as a CSV file, one line per node of the tree the fit covers.
 * <p>
 * The tree is not altered and nothing is clustered: the question the fit asks is how well the tree the
 * reference collection gives accounts for the measured distances, and the residual of each node is the
 * answer. A node whose pairs are fitted closely is a node the sequences support; one whose residual is
 * large is a node where the grouping and the <i>k</i>-mers disagree, and the fit says by how much and
 * where.
 *
 * @param <P> the project type
 */
public class GDistBranchFitGoal<P extends GSProject> extends DBInfoGoal<P> {
    private final GDistJaccardGoal<P> jaccardGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<Database, P> ftDBGoal;
    private final ObjectGoal<Database, P> jaccardTreeDBGoal;
    private final ObjectGoal<ExactJaccard, P> exactGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param csvFile     the CSV file to write
     * @param jaccardGoal the goal of the Jaccard field
     * @param dbGoal      the goal loading the database, for its tree
     * @param ftDBGoal    the goal loading the refined database of Genestrip-FT, for its tree
     * @param jaccardTreeDBGoal the goal loading the database built on the estimated tree, for its tree
     * @param exactGoal   the goal of the exact Jaccard indices, for {@code gd.branchFitExact}
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistBranchFitGoal(P project, GoalKey key, File csvFile, GDistJaccardGoal<P> jaccardGoal,
                              ObjectGoal<Database, P> dbGoal, ObjectGoal<Database, P> ftDBGoal,
                              ObjectGoal<Database, P> jaccardTreeDBGoal, ObjectGoal<ExactJaccard, P> exactGoal, Goal<P>... deps) {
        super(project, key, csvFile, dbGoal, Goal.append(deps, jaccardGoal, ftDBGoal, jaccardTreeDBGoal, exactGoal));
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
     * Returns the database the report is about, which is also the one whose tree the lengths are fitted
     * to: the stored k-mers of a node and the fitted length of its branch then belong to one and the same
     * tree, which is the whole point of reporting them side by side.
     *
     * @return the database
     */
    @Override
    protected Database getDatabase() {
        return getFitDatabase();
    }

    /**
     * Fits the branch lengths and returns the reporter that writes them beside the stored k-mers.
     *
     * @return the reporter
     */
    @Override
    protected ResultReporter createReporter() {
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
        BranchFit fit = jaccardFit.fit(getDatabase().getTaxTree(), jaccard);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Fitted " + fit.getUnknowns() + " branch lengths of " + fit.getNodes().size()
                    + " nodes to the distances of " + jaccardFit.getGenomes().size() + " genomes: they leave a"
                    + " root-mean-square residual of " + String.format(Locale.US, "%.6g", fit.getResidual())
                    + " over " + fit.getPairs() + " pairs.");
        }
        return new BranchFitReporter(fit);
    }

}
