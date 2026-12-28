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

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Counts the exact Jaccard index of every pair of genomes of the database, to set beside the estimate of
 * {@code gdjaccard} and to fit or cluster in its place.
 * <p>
 * The genomes are read from the fasta files {@code extractrefseqfasta} writes to the project's fasta
 * folder, one per contig, as listed by {@code extractrefseqcsv}: a contig belongs to the genome node of
 * the database named by the genome part of its accession. A genome's k-mers are taken as the database
 * takes them: canonical, with the dust filter ({@code maxDust}) and the sampling ({@code kMerSampling}) of
 * the database, without the adapter k-mers; of a FASTQ file, the reads of an isolate hooked in by
 * {@code additional.txt}, only those met at least twice in the file, exactly where the database uses a
 * Bloom filter. The isolates are compared as genomes. Only genomes at genome nodes are compared.
 * <p>
 * The pairs are counted as follows: for each genome a, in turn, the sorted array of its k-mers is made;
 * then each genome b after it is read and each of its distinct k-mers is looked up in that array. So no
 * more than one genome's array and one genome's k-mers are held at a time --- and every genome is read
 * once per genome before it, which is the work that makes this evaluation and not a method.
 *
 * @param <P> the project type
 */
public class GDistTrueJaccardGoal<P extends GSProject> extends ObjectGoal<ExactJaccard, P> {
    private final FileGoal<P> extractCSVGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<AdapterKMers, P> adapterKMersGoal;
    private final ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param extractCSVGoal   the goal writing the CSV file of the contigs {@code extractrefseqfasta}
     *                         writes, with their tax ids
     * @param dbGoal           the goal loading the database of Genestrip, for its tree
     * @param adapterKMersGoal the goal of the adapter k-mers the database leaves out
     * @param additionalGoal   the goal of the additional fastas, for the files of the isolates
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public GDistTrueJaccardGoal(P project, GoalKey key, FileGoal<P> extractCSVGoal, ObjectGoal<Database, P> dbGoal,
                                ObjectGoal<AdapterKMers, P> adapterKMersGoal,
                                ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal, Goal<P>... deps) {
        super(project, key, append(deps, extractCSVGoal, dbGoal, adapterKMersGoal, additionalGoal));
        this.extractCSVGoal = extractCSVGoal;
        this.dbGoal = dbGoal;
        this.adapterKMersGoal = adapterKMersGoal;
        this.additionalGoal = additionalGoal;
    }

    @Override
    protected void doMakeThis() {
        try {
            SmallTaxTree tree = dbGoal.get().getTaxTree();
            GenomeKMers reader = new GenomeKMers(getProject(), adapterKMersGoal.get());
            Map<String, String> accessions = reader.contigs(extractCSVGoal.getFiles().get(0));
            Map<SmallTaxIdNode, List<File>> genomeFiles = reader.genomeFiles(tree, accessions);
            if (reader.getUnassigned() > 0 && getLogger().isWarnEnabled()) {
                getLogger().warn(reader.getUnassigned()
                        + " contigs extracted belong to no genome node of the database.");
            }
            reader.addIsolates(tree, genomeFiles, additionalGoal.get());
            List<SmallTaxIdNode> genomes = new ArrayList<>(genomeFiles.keySet());
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Counting the exact Jaccard index of " + genomes.size() + " genomes, from "
                        + accessions.size() + " contigs extracted and the isolates.");
            }
            ExactJaccard res = new ExactJaccard();
            long[] sizes = new long[genomes.size()];
            for (int a = 0; a < genomes.size(); a++) {
                long[] kmersA = reader.kmers(genomeFiles.get(genomes.get(a)));
                sizes[a] = kmersA.length;
                if (a == 0) {
                    res.addGenome(genomes.get(0).getTaxId(), sizes[0]);
                }
                for (int b = a + 1; b < genomes.size(); b++) {
                    long[] kmersB = reader.kmers(genomeFiles.get(genomes.get(b)));
                    sizes[b] = kmersB.length;
                    if (a == 0) {
                        res.addGenome(genomes.get(b).getTaxId(), sizes[b]);
                    }
                    res.setShared(genomes.get(a).getTaxId(), genomes.get(b).getTaxId(),
                            reader.shared(kmersA, kmersB));
                }
            }
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Counted " + res.getPairs() + " pairs of " + res.getGenomes().size()
                        + " genomes.");
            }
            set(res);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }
}
