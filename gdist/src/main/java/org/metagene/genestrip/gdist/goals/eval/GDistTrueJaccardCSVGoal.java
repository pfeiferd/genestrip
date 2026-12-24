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
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.goals.GDistJaccardGoal;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.StoreKMerFilter;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;
import org.metagene.genestrip.util.KMerSampling;

/**
 * Computes the true Jaccard index of every pair of genomes of the database, to set beside the estimate of
 * {@code gdjaccard}, and writes both as a CSV file.
 * <p>
 * The genomes are read from the fasta files {@code extractrefseqfasta} writes to the project's fasta
 * folder, one per contig, as listed by {@code extractrefseqcsv}: a contig belongs to the genome node of the database named by the genome part of
 * its accession. A genome's k-mers
 * are taken as the database takes them: canonical, with the dust filter ({@code maxDust}) and the sampling
 * ({@code kMerSampling}) of the database, without the adapter k-mers and those of the further filter of the
 * additional fastas. Only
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
     * @param additionalGoal   the goal of the additional fastas, for the filter of further k-mers the
     *                         database leaves out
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
        Map<SmallTaxIdNode, List<File>> genomeFiles = genomeFiles(tree, contigs(extractCSVGoal.getFiles().get(0)));
        List<SmallTaxIdNode> genomes = new ArrayList<>(genomeFiles.keySet());
        GDistJaccard estimate = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
        double min = doubleConfigValue(GDistConfigKey.GD_JACCARD_CSV_MIN);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("True Jaccard indices of " + genomes.size() + " genomes.");
        }
        AdapterKMers adapters = adapterKMersGoal.get();
        adapters = adapters == null || adapters.isEmpty() ? null : adapters;
        StoreKMerFilter filter = additionalGoal instanceof AdditionalFastasGoal
                ? ((AdditionalFastasGoal<?>) additionalGoal).createStoreKMerFilter() : null;
        long[] sizes = new long[genomes.size()];
        try (PrintStream out = new PrintStream(new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.println("taxid 1;name 1;taxid 2;name 2;kmers 1;kmers 2;shared kmers;true jaccard index;"
                    + "estimated jaccard index;meeting node");
            for (int a = 0; a < genomes.size(); a++) {
                long[] kmersA = kmers(genomeFiles.get(genomes.get(a)), adapters, filter);
                sizes[a] = kmersA.length;
                for (int b = a + 1; b < genomes.size(); b++) {
                    long[] kmersB = kmers(genomeFiles.get(genomes.get(b)), adapters, filter);
                    sizes[b] = kmersB.length;
                    long shared = 0;
                    for (long kmer : kmersB) {
                        if (Arrays.binarySearch(kmersA, kmer) >= 0) {
                            shared++;
                        }
                    }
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
     * Reads the contigs extracted and their tax ids from the CSV file of {@code extractrefseqcsv}.
     *
     * @param file the file
     * @return the tax id per accession
     * @throws IOException if the file cannot be read
     */
    protected Map<String, String> contigs(File file) throws IOException {
        Map<String, String> res = new LinkedHashMap<>();
        try (java.io.BufferedReader r = new java.io.BufferedReader(new java.io.InputStreamReader(
                org.metagene.genestrip.io.StreamProvider.getInputStreamForFile(file), StandardCharsets.UTF_8))) {
            r.readLine();
            for (String line = r.readLine(); line != null; line = r.readLine()) {
                String[] parts = line.split(";");
                if (parts.length >= 2) {
                    res.put(parts[0].trim(), parts[1].trim());
                }
            }
        }
        return res;
    }

    /**
     * Assigns the fasta files of the contigs, one per contig in the project's fasta folder as
     * {@code extractrefseqfasta} writes them, to the genome nodes of the database: by the genome part of
     * the accession, which names the genome node, and, should several genome nodes have that name, by the
     * tax id of the contig, which is the genome's or one above it.
     *
     * @param tree       the database's tree
     * @param accessions the accessions of the contigs extracted, with their tax ids
     * @return the fasta files per genome node, in the order of the tree
     */
    protected Map<SmallTaxIdNode, List<File>> genomeFiles(SmallTaxTree tree, Map<String, String> accessions) {
        Map<String, List<SmallTaxIdNode>> byName = new HashMap<>();
        Map<SmallTaxIdNode, List<File>> res = new LinkedHashMap<>();
        for (SmallTaxIdNode n : tree) {
            if (n.getRankOrdinal() == Rank.GENOME.ordinal() && n.getName() != null) {
                byName.computeIfAbsent(n.getName(), x -> new ArrayList<>()).add(n);
                res.put(n, new ArrayList<>());
            }
        }
        boolean gzip = booleanConfigValue(GSConfigKey.EXTRACT_REFSEQ_GZIP);
        int unassigned = 0;
        for (Map.Entry<String, String> e : accessions.entrySet()) {
            byte[] acc = (">" + e.getKey()).getBytes(StandardCharsets.UTF_8);
            String key = new String(acc, 1, GenomeKeyTrie.genomeKeyLength(acc, 1, acc.length), StandardCharsets.UTF_8);
            List<SmallTaxIdNode> candidates = byName.get(key);
            SmallTaxIdNode genome = candidates == null ? null : pick(candidates, tree.getNodeByTaxId(e.getValue()));
            if (genome == null) {
                unassigned++;
            } else {
                res.get(genome).add(new File(getProject().getFastaDir(), e.getKey() + (gzip ? ".fa.gz" : ".fa")));
            }
        }
        res.values().removeIf(List::isEmpty);
        if (unassigned > 0 && getLogger().isWarnEnabled()) {
            getLogger().warn(unassigned + " contigs extracted belong to no genome node of the database.");
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info(accessions.size() + " contigs extracted, of " + res.size() + " genomes.");
        }
        return res;
    }

    // The genome node among those of a name that lies at or below the contig's node, the only one if there
    // is one only.
    private SmallTaxIdNode pick(List<SmallTaxIdNode> candidates, SmallTaxIdNode contigNode) {
        if (candidates.size() == 1) {
            return candidates.get(0);
        }
        for (SmallTaxIdNode c : candidates) {
            for (SmallTaxIdNode n = c; n != null; n = n.getParent()) {
                if (n == contigNode) {
                    return c;
                }
            }
        }
        return null;
    }

    /**
     * Returns the distinct k-mers of a genome, sorted.
     *
     * @param files    the fasta files of its contigs
     * @param adapters the adapter k-mers to leave out, or {@code null}
     * @param filter   the filter of further k-mers to leave out, or {@code null}
     * @return the k-mers
     * @throws IOException if a file cannot be read
     */
    protected long[] kmers(List<File> files, AdapterKMers adapters, StoreKMerFilter filter) throws IOException {
        KMerReader reader = new KMerReader(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES),
                intConfigValue(GSConfigKey.KMER_SIZE), intConfigValue(GSConfigKey.MAX_DUST),
                intConfigValue(GSConfigKey.KMER_SAMPLING), booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES),
                adapters, filter);
        for (File f : files) {
            reader.readFasta(f);
        }
        return reader.distinctSorted();
    }

    /**
     * Collects the canonical k-mers of fasta files as the database takes them, leaving out what its reader
     * leaves out: dusty k-mers, adapter k-mers and those of the further filter.
     */
    protected static class KMerReader extends AbstractFastaReader {
        private final CGATLongBuffer buffer;
        private final long samplingThreshold;
        private final boolean lowerCase;
        private final AdapterKMers adapters;
        private final StoreKMerFilter filter;
        private long[] kmers = new long[1 << 16];
        private int n;

        public KMerReader(int bufferSize, int k, int maxDust, int kMerSampling, boolean lowerCase,
                          AdapterKMers adapters, StoreKMerFilter filter) {
            super(bufferSize);
            this.adapters = adapters;
            this.filter = filter;
            buffer = new CGATLongBuffer(k, maxDust);
            samplingThreshold = KMerSampling.thresholdForOneIn(kMerSampling);
            this.lowerCase = lowerCase;
        }

        @Override
        protected void infoLine() {
            buffer.reset();
        }

        @Override
        protected void dataLine() {
            int end = size;
            while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                end--;
            }
            for (int i = 0; i < end; i++) {
                buffer.put(lowerCase ? CGAT.cgatToUpperCase(target[i]) : target[i]);
                if (buffer.isFilled()) {
                    long kmer = buffer.getStandardKMer();
                    if (KMerSampling.isSampled(kmer, samplingThreshold) && !buffer.isDust()
                            && (adapters == null || !adapters.contains(kmer))
                            && (filter == null || !filter.exclude(kmer))) {
                        if (n == kmers.length) {
                            kmers = Arrays.copyOf(kmers, 2 * n);
                        }
                        kmers[n++] = kmer;
                    }
                }
            }
        }

        public long[] distinctSorted() {
            Arrays.sort(kmers, 0, n);
            int m = 0;
            for (int i = 0; i < n; i++) {
                if (m == 0 || kmers[i] != kmers[m - 1]) {
                    kmers[m++] = kmers[i];
                }
            }
            return Arrays.copyOf(kmers, m);
        }
    }

    protected void printGenome(PrintStream out, SmallTaxIdNode genome) {
        out.print(genome.getTaxId());
        out.print(';');
        out.print(genome.getName() == null ? "" : genome.getName().replace(';', ','));
        out.print(';');
    }
}
