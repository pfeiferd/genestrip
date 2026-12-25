/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.Collection;

import org.junit.Test;
import org.metagene.genestrip.AbstractGenDocFiles;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.gdist.GDistGoalKey;
import org.metagene.genestrip.make.FileDownloadGoal;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Writes the graph of the goals of all modules, {@code GoalGraphAll.gv.txt} in the directory above the
 * module's, and renders it as {@code GoalGraphAll.svg}. The maker of rsimu holds the goals of core, ft,
 * gdist and rsimu. Every goal is drawn with all its dependencies, filled in the colour of its module; the
 * user goals are bold, weak dependencies (on object goals) dotted. The setup goals, on which nearly
 * everything depends, are left out.
 */
// Rendered as a test because normally not needed - just for releases...
public class GenAllGoalGraph {
    /**
     * Writes and renders the graph.
     *
     * @throws IOException if writing or rendering fails
     */
    @Test
    public void writeAllGoalGraph() throws IOException {
        File moduleDir = new File(System.getProperty("project.directory", "."));
        File dir = moduleDir.getAbsoluteFile().getParentFile();
        RSimuMaker<RSimuProject> maker = new RSimuMaker<>(new RSimuProject(new GSCommon(new File(dir, "data")),
                "virus", null, null, null, null, null, null, null, null, null, false));
        File graphFile = new File(dir, "GoalGraphAll.gv.txt");
        try (PrintStream ps = new PrintStream(graphFile)) {
            printGraph(maker.getGoals(), ps);
        }
        AbstractGenDocFiles.writeSVGFile(graphFile);
    }

    private void printGraph(Collection<? extends Goal<?>> goals, PrintStream ps) {
        ps.println("digraph goals {");
        ps.println("rankdir=\"BT\"");
        ps.println("fontname=\"Helvetica,Arial,sans-serif\"");
        ps.println("node [fontname=\"Helvetica,Arial,sans-serif\", shape=box, style=\"rounded,filled\"]");
        printLegend(ps);
        for (Goal<?> goal : goals) {
            GoalKey key = goal.getKey();
            if (isOmitted(key)) {
                continue;
            }
            ps.print(key.getName());
            ps.print(" [label=\"");
            if (goal instanceof ObjectGoal) {
                ps.print("o:");
            } else if (goal instanceof FileDownloadGoal) {
                ps.print("d:");
            } else if (goal instanceof FileGoal) {
                ps.print("f:");
            }
            ps.print(key.getName());
            ps.print("\" fillcolor=\"");
            ps.print(color(key));
            ps.print("\"");
            if (isUserGoal(key)) {
                ps.print(" style=\"rounded,filled,bold\" penwidth=2");
            }
            ps.println("];");
        }
        for (Goal<?> goal : goals) {
            if (isOmitted(goal.getKey())) {
                continue;
            }
            for (Goal<?> to : goal.getDependencies()) {
                if (to == null || isOmitted(to.getKey())) {
                    continue;
                }
                ps.print(goal.getKey().getName());
                ps.print(" -> ");
                ps.print(to.getKey().getName());
                if (isWeak(goal, to)) {
                    ps.print(" [style=dotted]");
                }
                ps.println(";");
            }
        }
        ps.println("}");
    }

    private void printLegend(PrintStream ps) {
        ps.println("subgraph cluster_legend { label=\"modules\"; style=rounded;");
        ps.println("legend_core [label=\"core\" fillcolor=\"" + color(GSGoalKey.SETUP) + "\"];");
        ps.println("legend_ft [label=\"ft\" fillcolor=\"" + color(FTGoalKey.FTSETUP) + "\"];");
        ps.println("legend_gdist [label=\"gdist\" fillcolor=\"" + color(GDistGoalKey.GD_DB) + "\"];");
        ps.println("legend_rsimu [label=\"rsimu\" fillcolor=\"" + color(RSimuGoalKey.values()[0]) + "\"];");
        ps.println("}");
    }

    // The colour of a goal's module.
    private String color(GoalKey key) {
        if (key instanceof RSimuGoalKey) {
            return "#f6d8ae";
        } else if (key instanceof GDistGoalKey) {
            return "#cfe8cf";
        } else if (key instanceof FTGoalKey) {
            return "#d6e4f5";
        }
        return "#eeeeee";
    }

    private boolean isUserGoal(GoalKey key) {
        if (key instanceof GSGoalKey) {
            return ((GSGoalKey) key).isForUser();
        } else if (key instanceof FTGoalKey) {
            return ((FTGoalKey) key).isForUser();
        } else if (key instanceof GDistGoalKey) {
            return ((GDistGoalKey) key).isForUser();
        } else if (key instanceof RSimuGoalKey) {
            return ((RSimuGoalKey) key).isForUser();
        }
        return false;
    }

    @SuppressWarnings({ "unchecked", "rawtypes" })
    private boolean isWeak(Goal goal, Goal to) {
        return goal.isWeakDependency(to);
    }

    private boolean isOmitted(GoalKey key) {
        return GSGoalKey.SETUP.equals(key) || FTGoalKey.FTSETUP.equals(key);
    }
}
