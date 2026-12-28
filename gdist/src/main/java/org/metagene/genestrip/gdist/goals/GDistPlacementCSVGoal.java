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
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Locale;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.fit.BranchFit;
import org.metagene.genestrip.gdist.goals.eval.ExactJaccard;
import org.metagene.genestrip.gdist.fit.JaccardBranchFit;
import org.metagene.genestrip.gdist.fit.Placement;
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
 * Places every genome of the database on the tree of the others and writes where the measured distances
 * put it, one line per genome: the genome is left out of the tree, the branch lengths of what remains are
 * fitted to the distances of the remaining pairs, and the genome is then attached to the edge its own
 * distances support, as {@link Placement} decides it.
 * <p>
 * Leaving each genome out in turn is how the placement is measured rather than used: the tree already
 * says where the genome belongs, so the placement can be set against it, and the column {@code steps}
 * gives the number of edges between the two. What the tree says is read as the lowest ancestor of the
 * genome that holds another genome as well --- where the collection attaches it among the other genomes,
 * which is the only part of its position that survives taking it out. Its own parent usually does not: a
 * strain or species node carrying that one genome is pruned with it, and there would be no edge to place
 * it on that answered to its parent at all. The use the method is for is the same procedure with a
 * genome the collection does not contain --- a newly sequenced organism entered at a guess, or a draft
 * assembly held back from a backbone of finished ones --- and nothing in the procedure distinguishes the
 * two cases.
 *
 * @param <P> the project type
 */
public class GDistPlacementCSVGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
    private final GDistJaccardGoal<P> jaccardGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<Database, P> ftDBGoal;
    private final ObjectGoal<Database, P> jaccardTreeDBGoal;
    private final ObjectGoal<ExactJaccard, P> exactGoal;
    // Whether the genome placed last went inside the clade it belongs to, for the count in the log.
    private boolean lastWithin;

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
    public GDistPlacementCSVGoal(P project, GoalKey key, File csvFile, GDistJaccardGoal<P> jaccardGoal,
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
        // Over all the genomes first, to have the list of them and the field's index of each.
        jaccardFit.fit(tree, jaccard);
        List<SmallTaxIdNode> all = new ArrayList<>(jaccardFit.getGenomes());
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Placing each of " + all.size() + " genomes on the tree of the others, which is"
                    + " fitted anew for every one of them.");
        }
        int right = 0;
        int within = 0;
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid;name;nearest taxid;nearest name;nearest distance;placed at taxid;placed at name;"
                    + "placed at rank;branch;residual;next best taxid;next best residual;belongs below taxid;"
                    + "belongs below name;belongs below rank;steps;within;");
            for (int left = 0; left < all.size(); left++) {
                right += place(out, tree, jaccard, jaccardFit, all, left) ? 1 : 0;
                within += lastWithin ? 1 : 0;
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info(right + " of " + all.size() + " genomes placed exactly where the tree attaches"
                    + " them among the others, and " + within + " inside that clade at all.");
        }
    }

    /**
     * Places one genome on the tree of the others and writes the line for it.
     *
     * @param out         where to write
     * @param tree        the tree of the database
     * @param jaccard     the Jaccard field
     * @param jaccardFit  the fit, for the distances of a pair
     * @param all         the genomes
     * @param left        the index of the genome left out and placed
     * @return whether it was placed on an edge below its own parent
     */
    protected boolean place(PrintStream out, SmallTaxTree tree, GDistJaccard jaccard, JaccardBranchFit jaccardFit,
                            List<SmallTaxIdNode> all, int left) {
        SmallTaxIdNode genome = all.get(left);
        List<SmallTaxIdNode> rest = new ArrayList<>(all);
        rest.remove(left);
        BranchFit fit = new BranchFit(tree, rest);
        int[] fieldOf = new int[rest.size()];
        for (int i = 0; i < rest.size(); i++) {
            fieldOf[i] = jaccard.getGenome(rest.get(i).getTaxId(), 0);
        }
        int leftField = jaccard.getGenome(genome.getTaxId(), 0);
        fit.fit(new BranchFit.Distances() {
            @Override
            public double getDistance(int i, int j) {
                return jaccardFit.distance(jaccard.get(fieldOf[i], fieldOf[j]));
            }

            @Override
            public double getWeight(int i, int j) {
                return booleanConfigValue(GDistConfigKey.GD_BRANCH_FIT_WEIGHTED)
                        ? jaccardFit.weight(jaccard.get(fieldOf[i], fieldOf[j]),
                                jaccard.getKind(fieldOf[i], fieldOf[j]))
                        : 1;
            }
        });
        Placement placement = new Placement(fit, rest);
        Placement.Distances distances = i -> jaccardFit.distance(jaccard.get(leftField, fieldOf[i]));
        List<Placement.Candidate> candidates = placement.place(distances);
        int nearest = placement.nearest(distances);
        Placement.Candidate best = candidates.isEmpty() ? null : candidates.get(0);
        SmallTaxIdNode anchor = anchor(genome, all);
        int steps = best == null || anchor == null ? -1 : steps(tree, best.getNode().getParent(), anchor);
        print(out, genome.getTaxId(), genome.getName());
        print(out, nearest < 0 ? "" : rest.get(nearest).getTaxId(), nearest < 0 ? "" : rest.get(nearest).getName());
        out.print(nearest < 0 ? "" : String.format(Locale.US, "%.6g", distances.getDistance(nearest)));
        out.print(';');
        print(out, best == null ? "" : best.getNode().getTaxId(), best == null ? "" : best.getNode().getName());
        out.print(best == null || best.getNode().getRank() == null ? "" : best.getNode().getRank().getName());
        out.print(';');
        out.print(best == null ? "" : String.format(Locale.US, "%.6g", best.getBranch()));
        out.print(';');
        out.print(best == null ? "" : String.format(Locale.US, "%.6g", best.getResidual()));
        out.print(';');
        Placement.Candidate next = candidates.size() > 1 ? candidates.get(1) : null;
        out.print(next == null ? "" : next.getNode().getTaxId());
        out.print(';');
        out.print(next == null ? "" : String.format(Locale.US, "%.6g", next.getResidual()));
        out.print(';');
        print(out, anchor == null ? "" : anchor.getTaxId(), anchor == null ? "" : anchor.getName());
        out.print(anchor == null || anchor.getRank() == null ? "" : anchor.getRank().getName());
        out.print(';');
        out.print(steps);
        out.print(';');
        // Whether the genome was attached inside the subtree it belongs under, rather than beside or
        // above it: a placement one edge deeper than the node itself is still within the right clade.
        lastWithin = best != null && anchor != null && best.getNode() != anchor
                && isBelow(best.getNode(), anchor);
        out.print(lastWithin ? "yes" : "no");
        out.println(';');
        return steps == 0;
    }

    /**
     * Returns the node the collection attaches a genome below, among the other genomes: the lowest
     * ancestor of it that holds another genome as well. The nodes between that one and the genome carry
     * no other genome and are pruned from the tree when the genome is left out of it, so they are no part
     * of where the placement could put it.
     *
     * @param genome the genome left out
     * @param all    the genomes
     * @return the node, or {@code null} where no other genome shares an ancestor with it
     */
    protected SmallTaxIdNode anchor(SmallTaxIdNode genome, List<SmallTaxIdNode> all) {
        for (SmallTaxIdNode node = genome.getParent(); node != null; node = node.getParent()) {
            for (SmallTaxIdNode other : all) {
                if (other != genome && isBelow(other, node)) {
                    return node;
                }
            }
        }
        return null;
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

    private void print(PrintStream out, String taxId, String name) {
        out.print(taxId);
        out.print(';');
        out.print(name == null ? "" : name.replace(';', ','));
        out.print(';');
    }

    /**
     * Returns the number of edges between two nodes of the tree, nought where they are the same node.
     *
     * @param tree  the tree
     * @param node1 the one node
     * @param node2 the other node
     * @return the number of edges, or -1 where either is missing
     */
    protected int steps(SmallTaxTree tree, SmallTaxIdNode node1, SmallTaxIdNode node2) {
        if (node1 == null || node2 == null) {
            return -1;
        }
        SmallTaxIdNode meet = tree.getLowestCommonAncestor(node1, node2);
        int res = 0;
        for (SmallTaxIdNode n = node1; n != meet && n != null; n = n.getParent()) {
            res++;
        }
        for (SmallTaxIdNode n = node2; n != meet && n != null; n = n.getParent()) {
            res++;
        }
        return res;
    }
}
