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

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.refseq.SVGTaxTreeGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.tax.SmallTaxTree;

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import it.unimi.dsi.fastutil.objects.Object2LongOpenHashMap;

/**
 * Draws the tree of {@code gdjaccardranktree} as {@code svgtaxtree} draws the taxonomy. The tree has no
 * k-mers, so the nodes show none and no distances.
 *
 * @param <P> the project type
 */
public class GDistJaccardTreeSVGGoal<P extends GSProject> extends SVGTaxTreeGoal<P> {
    private final ObjectGoal<SmallTaxTree, P> treeGoal;

    /**
     * Creates the goal.
     *
     * @param project  the project
     * @param key      the key of the goal
     * @param treeGoal the goal of the tree
     * @param deps     further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardTreeSVGGoal(P project, GoalKey key, ObjectGoal<SmallTaxTree, P> treeGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, treeGoal));
        this.treeGoal = treeGoal;
    }

    @Override
    protected SmallTaxTree getTaxTree() {
        return treeGoal.get();
    }

    @Override
    protected Object2LongMap<String> getStats() {
        return new Object2LongOpenHashMap<>();
    }

    @Override
    protected int getK() {
        return 1;
    }
}
