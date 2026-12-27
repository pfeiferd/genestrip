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
import org.metagene.genestrip.gdist.jaccard.GenomeKMers;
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
 * Computes the true Jaccard index of every pair of genomes of the database, to set beside the estimate of
 * {@code gdjaccard}, and writes both as a CSV file.
 * <p>
 * The genomes are read from the fasta files {@code extractrefseqfasta} writes to the project's fasta
 * folder, one per contig, as listed by {@code extractrefseqcsv}: a contig belongs to the genome node of the database named by the genome part of
 * its accession. A genome's k-mers
 * are taken as the database takes them: canonical, with the dust filter ({@code maxDust}) and the sampling
 * ({@code kMerSampling}) of the database, without the adapter k-mers; of a FASTQ file, the reads of an
 * isolate hooked in by {@code additional.txt}, only those met at least twice in the file, exactly where
 * the database uses a Bloom filter. The isolates are compared as genomes. Only
 * genomes at genome nodes are compared.
 * <p>
 * The pairs are counted as follows: for each genome a, in turn, the sorted array of its k-mers is made;
 * then each genome b after it is read and each of its distinct k-mers is looked up in that array. So no
 * more than one genome's array and one genome's k-mers are held at a time.
 *
 * @param <P> the project type
 */
public class GDistTrueJaccardCSVGoal<P extends GSProject> extends FileGoal<P> {
    private final File csvFile;
    private final FileGoal<P> extractCSVGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final GDistJaccardGoal<P> jaccardGoal;
    private final ObjectGoal<AdapterKMers, P> adapterKMersGoal;
    private final ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param csvFile     the CSV file to write
     * @param extractCSVGoal the goal writing the CSV file of the contigs {@code extractrefseqfasta} writes,
     *                    with their tax ids
     * @param dbGoal      the goal loading the database of Genestrip
     * @param jaccardGoal the goal of the estimated Jaccard field
     * @param adapterKMersGoal the goal of the adapter k-mers the database leaves out
     * @param additionalGoal   the goal of the additional fastas, for the files of the isolates
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistTrueJaccardCSVGoal(P project, GoalKey key, File csvFile, FileGoal<P> extractCSVGoal,
                                   ObjectGoal<Database, P> dbGoal, GDistJaccardGoal<P> jaccardGoal,
                                   ObjectGoal<AdapterKMers, P> adapterKMersGoal,
                                   ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, extractCSVGoal, dbGoal, jaccardGoal, adapterKMersGoal, additionalGoal));
        this.adapterKMersGoal = adapterKMersGoal;
        this.additionalGoal = additionalGoal;
        this.csvFile = csvFile;
        this.extractCSVGoal = extractCSVGoal;
        this.dbGoal = dbGoal;
        this.jaccardGoal = jaccardGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(csvFile);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        GenomeKMers reader = new GenomeKMers(getProject(), adapterKMersGoal.get());
        Map<String, String> accessions = reader.contigs(extractCSVGoal.getFiles().get(0));
        Map<SmallTaxIdNode, List<File>> genomeFiles = reader.genomeFiles(tree, accessions);
        if (reader.getUnassigned() > 0 && getLogger().isWarnEnabled()) {
            getLogger().warn(reader.getUnassigned() + " contigs extracted belong to no genome node of the database.");
        }
        reader.addIsolates(tree, genomeFiles, additionalGoal.get());
        List<SmallTaxIdNode> genomes = new ArrayList<>(genomeFiles.keySet());
        GDistJaccard estimate = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
        double min = doubleConfigValue(GDistConfigKey.GD_JACCARD_CSV_MIN);
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("True Jaccard indices of " + genomes.size() + " genomes, from " + accessions.size()
                    + " contigs extracted and the isolates.");
        }
        long[] sizes = new long[genomes.size()];
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid 1;name 1;taxid 2;name 2;kmers 1;kmers 2;shared kmers;true jaccard index;"
                    + "estimated jaccard index;true distance;estimated distance;meeting node");
            for (int a = 0; a < genomes.size(); a++) {
                long[] kmersA = reader.kmers(genomeFiles.get(genomes.get(a)));
                sizes[a] = kmersA.length;
                for (int b = a + 1; b < genomes.size(); b++) {
                    long[] kmersB = reader.kmers(genomeFiles.get(genomes.get(b)));
                    sizes[b] = kmersB.length;
                    long shared = reader.shared(kmersA, kmersB);
                    long union = sizes[a] + sizes[b] - shared;
                    double truth = union == 0 ? 0 : (double) shared / union;
                    int ea = estimate == null ? -1 : estimate.getGenome(genomes.get(a).getTaxId(), 0);
                    int eb = estimate == null ? -1 : estimate.getGenome(genomes.get(b).getTaxId(), 0);
                    double est = ea < 0 || eb < 0 ? Double.NaN : estimate.get(ea, eb);
                    if (truth >= min || est >= min) {
                        printGenome(out, genomes.get(a));
                        printGenome(out, genomes.get(b));
                        out.print(sizes[a]);
                        out.print(';');
                        out.print(sizes[b]);
                        out.print(';');
                        out.print(shared);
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

    protected void printGenome(PrintStream out, SmallTaxIdNode genome) {
        out.print(genome.getTaxId());
        out.print(';');
        out.print(genome.getName() == null ? "" : genome.getName().replace(';', ','));
        out.print(';');
    }
}
