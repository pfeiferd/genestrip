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
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistIsolateJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Writes the exact Jaccard indices of the isolates of {@code gdisolatejaccard} as a CSV file, one line per
 * pair: the isolate, the other genome, their distinct k-mers, the k-mers they share and the Jaccard index.
 * The column {@code nearest} marks, for each isolate, the genome below its hook outside the isolates it is
 * nearest to.
 *
 * @param <P> the project type
 */
public class GDistIsolateJaccardCSVGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
    private final GDistIsolateJaccardGoal<P> isolateJaccardGoal;
    private final ObjectGoal<Database, P> dbGoal;

    /**
     * Creates the goal.
     *
     * @param project            the project
     * @param key                the key of the goal
     * @param csvFile            the file to write
     * @param isolateJaccardGoal the goal of the exact indices
     * @param dbGoal             the goal loading the database, for the names
     * @param deps               further goals this goal depends on
     */
    @SafeVarargs
    public GDistIsolateJaccardCSVGoal(P project, GoalKey key, File csvFile,
                                      GDistIsolateJaccardGoal<P> isolateJaccardGoal, ObjectGoal<Database, P> dbGoal,
                                      Goal<P>... deps) {
        super(project, key, Goal.append(deps, isolateJaccardGoal, dbGoal));
        this.csvFile = csvFile;
        this.isolateJaccardGoal = isolateJaccardGoal;
        this.dbGoal = dbGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(csvFile);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        GDistIsolateJaccard exact = (GDistIsolateJaccard) GDistDBFile.readEntry(isolateJaccardGoal.getFile(),
                GDistDBFile.ISOLATE_JACCARD_ENTRY);
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        Map<String, Integer> nearest = exact == null ? Collections.<String, Integer>emptyMap() : exact.getNearest();
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("isolate taxid;isolate;taxid;name;isolate kmers;kmers;shared kmers;jaccard index;nearest");
            for (int i = 0; exact != null && i < exact.size(); i++) {
                out.print(exact.getTaxId1(i));
                out.print(';');
                out.print(name(tree, exact.getTaxId1(i)));
                out.print(';');
                out.print(exact.getTaxId2(i));
                out.print(';');
                out.print(name(tree, exact.getTaxId2(i)));
                out.print(';');
                out.print(exact.getKMers1(i));
                out.print(';');
                out.print(exact.getKMers2(i));
                out.print(';');
                out.print(exact.getShared(i));
                out.print(';');
                out.print(String.format(Locale.US, "%.6g", exact.getJaccard(i)));
                out.print(';');
                Integer n = nearest.get(exact.getTaxId1(i));
                out.println(n != null && n == i ? "yes" : "");
            }
        }
    }

    private String name(SmallTaxTree tree, String taxId) {
        SmallTaxIdNode n = tree.getNodeByTaxId(taxId);
        return n == null || n.getName() == null ? "" : n.getName().replace(';', ',');
    }
}
