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
package org.metagene.genestrip.gdist.goals.eval;

import java.io.BufferedOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.goals.GDistJaccardGoal;

import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Writes the exact Jaccard index of every pair of genomes, as {@code gdtruejaccard} counts it, beside the
 * estimate of {@code gdjaccard}, as a CSV file: the k-mers of either genome, the k-mers they share, both
 * indices and both evolutionary distances, and how the estimate was arrived at. One line per pair with
 * either index of at least {@code gd.jaccardCSVMin}.
 *
 * @param <P> the project type
 */
public class GDistTrueJaccardCSVGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
    private final ObjectGoal<ExactJaccard, P> exactGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final GDistJaccardGoal<P> jaccardGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param csvFile     the CSV file to write
     * @param exactGoal   the goal counting the exact Jaccard indices
     * @param dbGoal      the goal loading the database of Genestrip, for the names of the genomes
     * @param jaccardGoal the goal of the estimated Jaccard field
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistTrueJaccardCSVGoal(P project, GoalKey key, File csvFile, ObjectGoal<ExactJaccard, P> exactGoal,
                                   ObjectGoal<Database, P> dbGoal, GDistJaccardGoal<P> jaccardGoal,
                                   Goal<P>... deps) {
        super(project, key, Goal.append(deps, exactGoal, dbGoal, jaccardGoal));
        this.csvFile = csvFile;
        this.exactGoal = exactGoal;
        this.dbGoal = dbGoal;
        this.jaccardGoal = jaccardGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(csvFile);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        ExactJaccard exact = exactGoal.get();
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        GDistJaccard estimate = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(),
                GDistDBFile.JACCARD_ENTRY);
        double min = doubleConfigValue(GDistConfigKey.GD_JACCARD_CSV_MIN);
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        List<String> genomes = exact.getGenomes();
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid 1;name 1;taxid 2;name 2;kmers 1;kmers 2;shared kmers;true jaccard index;"
                    + "estimated jaccard index;true distance;estimated distance;meeting node");
            for (int a = 0; a < genomes.size(); a++) {
                for (int b = a + 1; b < genomes.size(); b++) {
                    String taxId1 = genomes.get(a);
                    String taxId2 = genomes.get(b);
                    Double own = exact.get(taxId1, taxId2);
                    if (own == null) {
                        continue;
                    }
                    double truth = own;
                    int ea = estimate == null ? -1 : estimate.getGenome(taxId1, 0);
                    int eb = estimate == null ? -1 : estimate.getGenome(taxId2, 0);
                    double est = ea < 0 || eb < 0 ? Double.NaN : estimate.get(ea, eb);
                    if (truth < min && !(est >= min)) {
                        continue;
                    }
                    printGenome(out, tree.getNodeByTaxId(taxId1), taxId1);
                    printGenome(out, tree.getNodeByTaxId(taxId2), taxId2);
                    out.print(exact.getSize(taxId1));
                    out.print(';');
                    out.print(exact.getSize(taxId2));
                    out.print(';');
                    out.print(exact.getShared(taxId1, taxId2));
                    out.print(';');
                    out.print(String.format(Locale.US, "%.6g", truth));
                    out.print(';');
                    if (!Double.isNaN(est)) {
                        out.print(String.format(Locale.US, "%.6g", est));
                    }
                    out.print(';');
                    out.print(String.format(Locale.US, "%.6g", distance(truth, k)));
                    out.print(';');
                    if (!Double.isNaN(est)) {
                        out.print(String.format(Locale.US, "%.6g", distance(est, k)));
                    }
                    out.print(';');
                    if (!Double.isNaN(est)) {
                        out.print(GDistJaccard.kindName(estimate.getKind(ea, eb)));
                    }
                    out.println();
                }
            }
        }
    }

    /**
     * Returns the evolutionary distance of two genomes from their Jaccard index, {@code 1 - j^(1/k)}, as
     * {@code gdjaccardcsv} gives it.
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
     * @param out    where to print
     * @param genome the node of the genome, or {@code null} where the tree no longer holds it
     * @param taxId  its tax id
     */
    protected void printGenome(PrintStream out, SmallTaxIdNode genome, String taxId) {
        out.print(taxId);
        out.print(';');
        out.print(genome == null || genome.getName() == null ? "" : genome.getName().replace(';', ','));
        out.print(';');
    }
}
