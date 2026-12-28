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
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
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
public class GDistBranchFitGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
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
        super(project, key, Goal.append(deps, jaccardGoal, dbGoal, ftDBGoal, jaccardTreeDBGoal, exactGoal));
        this.csvFile = csvFile;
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


    @Override
    public List<File> getFiles() {
        return Collections.singletonList(csvFile);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        GDistJaccard jaccard = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(),
                GDistDBFile.JACCARD_ENTRY);
        if (jaccard == null) {
            throw new IllegalStateException("No Jaccard field in " + jaccardGoal.getFile());
        }
        SmallTaxTree tree = getFitTree();
        JaccardBranchFit jaccardFit = new JaccardBranchFit(intConfigValue(GSConfigKey.KMER_SIZE),
                booleanConfigValue(GDistConfigKey.GD_BRANCH_FIT_WEIGHTED),
                doubleConfigValue(GDistConfigKey.GD_BRANCH_FIT_ESTIMATED_ERROR));
        jaccardFit.setExact(getExact());
        BranchFit fit = jaccardFit.fit(tree, jaccard);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Fitted " + fit.getUnknowns() + " branch lengths of " + fit.getNodes().size()
                    + " nodes to the distances of " + jaccardFit.getGenomes().size() + " genomes: they leave a"
                    + " root-mean-square residual of " + String.format(Locale.US, "%.6g", fit.getResidual())
                    + " over " + fit.getPairs() + " pairs.");
        }
        write(file, fit, tree);
    }

    /**
     * Writes the fit as a CSV file: a first line for the tree as a whole, then one per node of it below
     * the root.
     *
     * @param file the file to write
     * @param fit  the fit
     * @param tree the tree of the database
     * @throws IOException if the file cannot be written
     */
    protected void write(File file, BranchFit fit, SmallTaxTree tree) throws IOException {
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid;name;rank;parent taxid;chain;length;depth;pairs;rms residual;");
            out.print("TOTAL;;;;");
            out.print(fit.getUnknowns());
            out.print(";;;");
            out.print(fit.getPairs());
            out.print(';');
            out.print(String.format(Locale.US, "%.6g", fit.getResidual()));
            out.println(';');
            for (SmallTaxIdNode node : fit.getNodes()) {
                if (node == fit.getRoot()) {
                    continue;
                }
                out.print(node.getTaxId());
                out.print(';');
                out.print(node.getName() == null ? "" : node.getName().replace(';', ','));
                out.print(';');
                out.print(node.getRank() == null ? "" : node.getRank().getName());
                out.print(';');
                out.print(node.getParent() == null ? "" : node.getParent().getTaxId());
                out.print(';');
                out.print(fit.getChainLength(node));
                out.print(';');
                // The length belongs to the chain, so it is written at one edge of the chain only.
                if (fit.isChainRepresentative(node)) {
                    out.print(String.format(Locale.US, "%.6g", fit.getLength(node)));
                }
                out.print(';');
                if (fit.isDepthDetermined(node)) {
                    out.print(String.format(Locale.US, "%.6g", fit.getDepth(node)));
                }
                out.print(';');
                out.print(fit.getPairs(node));
                out.print(';');
                out.print(String.format(Locale.US, "%.6g", fit.getResidual(node)));
                out.println(';');
            }
        }
    }

}
