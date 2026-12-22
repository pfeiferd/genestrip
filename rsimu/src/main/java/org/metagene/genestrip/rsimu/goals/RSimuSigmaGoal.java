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
package org.metagene.genestrip.rsimu.goals;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.RSimuProject;
import org.metagene.genestrip.rsimu.match.HoldOutCarriers;
import org.metagene.genestrip.rsimu.sim.GenomeFastaReader;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.rsimu.sim.SubstitutionVariants;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.util.CGAT;

/**
 * Measures, for every genome of a sample, the share {@code sigma} of its k-mers changed in one base that
 * the database stores: every k-mer of the genome changed at every position to each other base and looked
 * up. A sequencing error that changes one base of a k-mer gives a hit with this chance. The database is
 * taken as the sample sees it, without the genomes its plan holds out (with
 * {@link RSimuConfigKey#RS_HOLD_OUT_EXACT}, by their carriers). Writes one CSV file per sample to the
 * project's {@code csv} directory, one row per genome.
 *
 * @param <P> the project type
 */
public class RSimuSigmaGoal<P extends RSimuProject> extends FileListGoal<P> {
    /** The columns of the CSV file of a sample, one row per genome. */
    public static final String[] CSV_COLUMNS = { "sample", "genome", "taxon", "hold out", "kmers", "variants",
            "stored", "sigma" };

    private final ObjectGoal<SamplePlan, P> planGoal;
    private final ObjectGoal<Database, P> storeGoal;
    private final RSimuSamplesGoal<P> samplesGoal;
    private final ObjectGoal<HoldOutCarriers, P> carriersGoal;
    private final Map<File, String> fileToSample;
    private KMerStore<SmallTaxTree.SmallTaxIdNode> store;

    /**
     * Creates the goal.
     *
     * @param project      the project
     * @param key          the goal key
     * @param planGoal     the goal of the sample plan
     * @param storeGoal    the goal loading the database
     * @param samplesGoal  the goal drawing the samples, which knows the extracted contigs of a genome
     * @param carriersGoal the goal of the carriers of the held-out k-mers, asked for with
     *                     {@link RSimuConfigKey#RS_HOLD_OUT_EXACT} where a sample holds a genome out
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public RSimuSigmaGoal(P project, GoalKey key, ObjectGoal<SamplePlan, P> planGoal, ObjectGoal<Database, P> storeGoal,
                          RSimuSamplesGoal<P> samplesGoal, ObjectGoal<HoldOutCarriers, P> carriersGoal,
                          Goal<P>... deps) {
        super(project, key, (List<File>) null, Goal.append(deps, planGoal, storeGoal));
        this.planGoal = planGoal;
        this.storeGoal = storeGoal;
        this.samplesGoal = samplesGoal;
        this.carriersGoal = carriersGoal;
        fileToSample = new LinkedHashMap<>();
    }

    @Override
    protected void provideFiles() {
        for (String sample : planGoal.get().getSamples()) {
            File csv = getProject().getOutputFile(getKey().getName(), sample, null, GSFileType.CSV, false);
            addFile(csv);
            fileToSample.put(csv, sample);
        }
    }

    @Override
    protected void makeFile(File file) throws IOException {
        String sample = fileToSample.get(file);
        Database database = storeGoal.get();
        SmallTaxTree tree = database.getTaxTree();
        SamplePlan plan = planGoal.get();
        List<SamplePlan.Genome> genomes = plan.getGenomes(sample, tree);
        List<SmallTaxTree.SmallTaxIdNode> heldOut = new ArrayList<>();
        for (SamplePlan.Genome genome : genomes) {
            if (genome.getLine().isHoldOut()) {
                heldOut.add(genome.getNode());
            }
        }
        if (store == null) {
            store = database.convertKMerStore();
        }
        if (!store.setLookupFilter(heldOut.isEmpty() || !booleanConfigValue(RSimuConfigKey.RS_HOLD_OUT_EXACT) ? null
                : carriersGoal.get().filter(heldOut))) {
            throw new IllegalStateException("The store of the database cannot filter its lookups.");
        }
        Map<SmallTaxTree.SmallTaxIdNode, List<File>> files = samplesGoal.getContigFiles(tree);
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        int step = intConfigValue(RSimuConfigKey.RS_SIGMA_STEP);
        try (PrintStream out = new PrintStream(StreamProvider.getOutputStreamForFile(file))) {
            out.println(String.join(";", CSV_COLUMNS) + ";");
            for (SamplePlan.Genome genome : genomes) {
                List<File> contigFiles = files.get(genome.getNode());
                if (contigFiles == null) {
                    throw new IllegalStateException("No extracted contig for the genome node "
                            + genome.getNode().getTaxId() + ".");
                }
                long[] counts = new long[3];
                for (File f : contigFiles) {
                    for (byte[] contig : readContigs(f)) {
                        count(contig, k, step, counts);
                    }
                }
                out.println(sample + ";" + genome.getNode().getName() + ";" + genome.getNode().getTaxId() + ";"
                        + genome.getLine().isHoldOut() + ";" + counts[0] + ";" + counts[1] + ";" + counts[2] + ";"
                        + (counts[1] == 0 ? "" : Double.toString(counts[2] / (double) counts[1])) + ";");
            }
        } finally {
            store.setLookupFilter(null);
        }
    }

    /**
     * Counts, for every {@code step}-th k-mer of a contig, its variants by one substitution and those of
     * them the store holds.
     *
     * @param contig the contig
     * @param k      the k-mer length
     * @param step   the step between the k-mers counted
     * @param counts the k-mers, the variants and the stored variants, added to
     */
    protected void count(byte[] contig, int k, int step, long[] counts) {
        SubstitutionVariants variants = new SubstitutionVariants(k);
        long[] stored = new long[1];
        int[] badPos = new int[1];
        long straight = -1;
        long reverse = -1;
        for (int i = 0; i + k <= contig.length; i++) {
            if (straight == -1) {
                straight = CGAT.kMerToLongStraight(contig, i, k, badPos);
                if (straight == -1) {
                    i = badPos[0];
                    continue;
                }
                reverse = CGAT.kMerToLongReverse(contig, i, k, null);
            } else {
                byte base = contig[i + k - 1];
                straight = CGAT.nextKMerStraight(straight, base, k);
                if (straight == -1) {
                    i += k - 1;
                    continue;
                }
                reverse = CGAT.nextKMerReverse(reverse, base, k);
            }
            if (i % step == 0) {
                counts[0]++;
                counts[1] += variants.count();
                variants.forEach(straight, reverse, v -> {
                    if (store.getLong(v, null) != null) {
                        stored[0]++;
                    }
                });
            }
        }
        counts[2] += stored[0];
    }

    /**
     * Reads the contigs of an extracted FASTA file.
     *
     * @param file the file
     * @return the contigs
     * @throws IOException if reading fails
     */
    protected List<byte[]> readContigs(File file) throws IOException {
        try (InputStream in = StreamProvider.getInputStreamForFile(file)) {
            return new GenomeFastaReader(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES)).readContigs(in);
        }
    }
}
