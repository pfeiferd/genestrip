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
package org.metagene.genestrip.gdist.jaccard;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;
import org.metagene.genestrip.util.KMerSampling;

/**
 * Reads the true k-mer sets of the genomes of a database, for exact Jaccard indices: finds the files of
 * each genome node and reads their distinct k-mers as the database takes them. The genomes of the RefSeq
 * come from the fasta files of {@code extractrefseqfasta}, one per contig, as {@code extractrefseqcsv} lists
 * them; the isolates {@code additional.txt} hooks in come from their own files.
 */
public class GenomeKMers {
    private final GSProject project;
    private final AdapterKMers adapters;
    private int unassigned;

    /**
     * Creates the reader.
     *
     * @param project  the project, for its settings and its fasta folder
     * @param adapters the adapter k-mers the database leaves out, or {@code null}
     */
    public GenomeKMers(GSProject project, AdapterKMers adapters) {
        this.project = project;
        this.adapters = adapters == null || adapters.isEmpty() ? null : adapters;
    }

    /**
     * Reads the contigs extracted and their tax ids from the CSV file of {@code extractrefseqcsv}.
     *
     * @param file the file
     * @return the tax id per accession
     * @throws IOException if the file cannot be read
     */
    public Map<String, String> contigs(File file) throws IOException {
        Map<String, String> res = new LinkedHashMap<>();
        try (BufferedReader r = new BufferedReader(new InputStreamReader(StreamProvider.getInputStreamForFile(file),
                StandardCharsets.UTF_8))) {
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
     * tax id of the contig, which is the genome's or one above it. The contigs of no genome node are counted,
     * see {@link #getUnassigned()}.
     *
     * @param tree       the database's tree
     * @param accessions the accessions of the contigs extracted, with their tax ids
     * @return the fasta files per genome node, in the order of the tree
     */
    public Map<SmallTaxIdNode, List<File>> genomeFiles(SmallTaxTree tree, Map<String, String> accessions) {
        Map<String, List<SmallTaxIdNode>> byName = new HashMap<>();
        Map<SmallTaxIdNode, List<File>> res = new LinkedHashMap<>();
        for (SmallTaxIdNode n : tree) {
            if (n.getRankOrdinal() == Rank.GENOME.ordinal() && n.getName() != null) {
                byName.computeIfAbsent(n.getName(), x -> new ArrayList<>()).add(n);
                res.put(n, new ArrayList<>());
            }
        }
        boolean gzip = project.booleanConfigValue(GSConfigKey.EXTRACT_REFSEQ_GZIP);
        unassigned = 0;
        for (Map.Entry<String, String> e : accessions.entrySet()) {
            byte[] acc = (">" + e.getKey()).getBytes(StandardCharsets.UTF_8);
            String key = new String(acc, 1, GenomeKeyTrie.genomeKeyLength(acc, 1, acc.length), StandardCharsets.UTF_8);
            List<SmallTaxIdNode> candidates = byName.get(key);
            SmallTaxIdNode genome = candidates == null ? null : pick(candidates, tree.getNodeByTaxId(e.getValue()));
            if (genome == null) {
                unassigned++;
            } else {
                res.get(genome).add(new File(project.getFastaDir(), e.getKey() + (gzip ? ".fa.gz" : ".fa")));
            }
        }
        res.values().removeIf(List::isEmpty);
        return res;
    }

    /** @return the contigs the last {@link #genomeFiles} assigned to no genome node */
    public int getUnassigned() {
        return unassigned;
    }

    /**
     * Adds the isolates {@code additional.txt} hooks in, with their files: the genome nodes below a node of
     * rank {@code ISOLATES}.
     *
     * @param tree        the database's tree
     * @param genomeFiles the files per genome node so far
     * @param additional  the files of {@code additional.txt} with their nodes
     */
    public void addIsolates(SmallTaxTree tree, Map<SmallTaxIdNode, List<File>> genomeFiles,
                            Map<File, TaxIdNode> additional) {
        for (Map.Entry<File, TaxIdNode> e : additional.entrySet()) {
            SmallTaxIdNode leaf = e.getValue() == null ? null : tree.getNodeByTaxId(e.getValue().getTaxId());
            if (leaf != null && isIsolate(leaf)) {
                genomeFiles.computeIfAbsent(leaf, x -> new ArrayList<>()).add(e.getKey());
            }
        }
    }

    /**
     * Returns whether a node is the genome node of an isolate: a child of a node of rank {@code ISOLATES}.
     *
     * @param node the node
     * @return whether it is
     */
    public boolean isIsolate(SmallTaxIdNode node) {
        return node.getRankOrdinal() == Rank.GENOME.ordinal() && node.getParent() != null
                && node.getParent().isIsolatesNode();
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
     * Returns the distinct k-mers of a genome, sorted, as the database takes them: canonical, with its dust
     * filter and sampling, without the adapter k-mers; of a FASTQ file, the reads of an isolate, only those
     * met at least twice in the file, exactly where the database uses a Bloom filter.
     *
     * @param files the files of the genome
     * @return the k-mers
     * @throws IOException if a file cannot be read
     */
    public long[] kmers(List<File> files) throws IOException {
        long[] res = new long[0];
        for (File f : files) {
            KMerReader reader = new KMerReader(project.intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES),
                    project.intConfigValue(GSConfigKey.KMER_SIZE), project.intConfigValue(GSConfigKey.MAX_DUST),
                    project.intConfigValue(GSConfigKey.KMER_SAMPLING),
                    project.booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES), adapters);
            reader.readFasta(f);
            res = union(res, reader.distinctSorted());
        }
        return res;
    }

    /**
     * Returns the number of k-mers two sorted arrays of distinct k-mers share.
     *
     * @param a the one array
     * @param b the other
     * @return the number
     */
    public long shared(long[] a, long[] b) {
        long res = 0;
        int i = 0;
        int j = 0;
        while (i < a.length && j < b.length) {
            if (a[i] < b[j]) {
                i++;
            } else if (a[i] > b[j]) {
                j++;
            } else {
                res++;
                i++;
                j++;
            }
        }
        return res;
    }

    // The union of two sorted arrays of distinct k-mers.
    private long[] union(long[] a, long[] b) {
        long[] res = new long[a.length + b.length];
        int i = 0;
        int j = 0;
        int m = 0;
        while (i < a.length || j < b.length) {
            if (j == b.length || (i < a.length && a[i] < b[j])) {
                res[m++] = a[i++];
            } else if (i == a.length || b[j] < a[i]) {
                res[m++] = b[j++];
            } else {
                res[m++] = a[i++];
                j++;
            }
        }
        return Arrays.copyOf(res, m);
    }

    /**
     * Collects the canonical k-mers of a fasta or FASTQ file as the database takes them, starting afresh
     * at every contig and read.
     */
    public static class KMerReader extends AbstractFastaReader {
        private final CGATLongBuffer buffer;
        private final long samplingThreshold;
        private final boolean lowerCase;
        private final AdapterKMers adapters;
        private long[] kmers = new long[1 << 16];
        private int n;

        public KMerReader(int bufferSize, int k, int maxDust, int kMerSampling, boolean lowerCase,
                          AdapterKMers adapters) {
            super(bufferSize);
            buffer = new CGATLongBuffer(k, maxDust);
            samplingThreshold = KMerSampling.thresholdForOneIn(kMerSampling);
            this.lowerCase = lowerCase;
            this.adapters = adapters;
        }

        @Override
        protected void infoLine() {
            buffer.reset();
        }

        @Override
        protected void startRead() {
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
                            && (adapters == null || !adapters.contains(kmer))) {
                        if (n == kmers.length) {
                            kmers = Arrays.copyOf(kmers, 2 * n);
                        }
                        kmers[n++] = kmer;
                    }
                }
            }
        }

        /**
         * Returns the distinct k-mers read, sorted; from a FASTQ file only those met at least twice.
         *
         * @return the k-mers
         */
        public long[] distinctSorted() {
            Arrays.sort(kmers, 0, n);
            int min = isFastq() ? 2 : 1;
            int m = 0;
            for (int i = 0; i < n; ) {
                int j = i;
                while (j < n && kmers[j] == kmers[i]) {
                    j++;
                }
                if (j - i >= min) {
                    kmers[m++] = kmers[i];
                }
                i = j;
            }
            return Arrays.copyOf(kmers, m);
        }
    }
}
