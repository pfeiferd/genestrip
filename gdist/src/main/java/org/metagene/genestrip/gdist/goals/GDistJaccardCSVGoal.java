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
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Writes the Jaccard field of the database file as a CSV file, one line per pair of genomes.
 *
 * @param <P> the type of the project
 */
public class GDistJaccardCSVGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
    private final GDistJaccardGoal<P> jaccardGoal;
    private final ObjectGoal<Database, P> dbGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the goal key
     * @param csvFile     the file to write
     * @param jaccardGoal the goal adding the field to the database file
     * @param dbGoal      the goal loading the database, for the names of the nodes
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardCSVGoal(P project, GoalKey key, File csvFile, GDistJaccardGoal<P> jaccardGoal,
                               ObjectGoal<Database, P> dbGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, jaccardGoal, dbGoal));
        this.csvFile = csvFile;
        this.jaccardGoal = jaccardGoal;
        this.dbGoal = dbGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(csvFile);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        GDistJaccard jaccard = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        double min = doubleConfigValue(GDistConfigKey.GD_JACCARD_CSV_MIN);
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid 1;genome 1;name 1;taxid 2;genome 2;name 2;jaccard index;distance;meeting node");
            for (int i = 0; i < jaccard.getGenomes(); i++) {
                for (int j = i + 1; j < jaccard.getGenomes(); j++) {
                    double value = jaccard.get(i, j);
                    if (value >= min) {
                        printGenome(out, tree, jaccard, i);
                        printGenome(out, tree, jaccard, j);
                        out.print(String.format(Locale.US, "%.6g", value));
                        out.print(';');
                        out.print(String.format(Locale.US, "%.6g", distance(value, k)));
                        out.print(';');
                        out.println(GDistJaccard.kindName(jaccard.getKind(i, j)));
                    }
                }
            }
        }
    }

    /**
     * Returns the evolutionary distance of two genomes from their Jaccard index: the k-th root
     * {@code 1 - j^(1/k)}, the share of differing k-mers over the union of the two read as a rate of
     * mutations.
     *
     * @param jaccard the Jaccard index
     * @param k       the length of the k-mers
     * @return the distance
     */
    protected double distance(double jaccard, int k) {
        return 1 - Math.pow(Math.max(0, jaccard), 1.0 / k);
    }

    /**
     * Prints the columns naming a genome.
     *
     * @param out     where to print
     * @param tree    the tree of the database
     * @param jaccard the field
     * @param genome  the genome
     */
    protected void printGenome(PrintStream out, SmallTaxTree tree, GDistJaccard jaccard, int genome) {
        String taxId = jaccard.getNodeTaxId(genome);
        SmallTaxTree.SmallTaxIdNode node = tree.getNodeByTaxId(taxId);
        out.print(taxId);
        out.print(';');
        out.print(jaccard.getIndexAtNode(genome));
        out.print(';');
        out.print(node == null || node.getName() == null ? "" : node.getName().replace(';', ','));
        out.print(';');
    }
}
