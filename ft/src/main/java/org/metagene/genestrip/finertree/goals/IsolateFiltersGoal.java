/*
 * 
 * “Commons Clause” License Condition v1.0
 * 
 * The Software is provided to you by the Licensor under the License, 
 * as defined below, subject to the following condition.
 * 
 * Without limiting other conditions in the License, the grant of rights under the License 
 * will not include, and the License does not grant to you, the right to Sell the Software.
 * 
 * For purposes of the foregoing, “Sell” means practicing any or all of the rights granted 
 * to you under the License to provide to third parties, for a fee or other consideration 
 * (including without limitation fees for hosting or consulting/ support services related to 
 * the Software), a product or service whose value derives, entirely or substantially, from the 
 * functionality of the Software. Any license notice or attribution required by the License 
 * must also include this Commons Clause License Condition notice.
 * 
 * Software: genestrip
 * 
 * License: Apache 2.0
 * 
 * Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de)
 * 
 */
package org.metagene.genestrip.finertree.goals;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.ObjectOutputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.function.LongConsumer;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.probfilter.BloomFilter;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.refseq.StoreKMerFilter;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.util.CGAT;
import org.metagene.genestrip.util.CGATLongBuffer;
import org.metagene.genestrip.util.KMerSampling;
import org.metagene.genestrip.util.MurmurHash3DropIn;

import net.agkn.hll.HLL;

/**
 * Finds, for every hook of isolates (the tax ids of the lines {@code <id>?<taxid>} of {@code additional.txt}),
 * the k-mers that all children of the hook carry: each isolate as a child of its own, and each other child of
 * the hook in the taxonomy with the genomes below it. A child is read by the files of its genomes: the
 * isolates' own files from {@code additional.txt}, and the contigs of the other genomes as
 * {@link IsolatesExtractGoal} writes them. The database is not needed.
 * <p>
 * Each thread takes child after child from a common queue and keeps the k-mers all its children so far
 * carry in a Bloom filter: a k-mer of the current child that the old filter holds goes into a new one, which
 * then takes the old one's place. The first filter of a thread holds all k-mers of its first child, an
 * isolate while there is one, sized by the distinct k-mers {@code fillsize} estimated for its files (or else
 * by a HyperLogLog count of them); each following one is sized for what went into the one before. The
 * k-mers all children carry are those every thread's last filter holds; the filters of a hook are written, as an entry
 * named by the hook's tax id, to a zip file, which {@link IsolatesSplitGoal} applies to the database. A
 * k-mer one child lacks can pass for one all carry through false positives, never the other way round. The
 * k-mers are read as the database reads them, those of an isolate's reads through the filter against
 * sequencing errors the database uses.
 *
 * @param <P> the project type
 */
public class IsolateFiltersGoal<P extends GSProject> extends FileGoal<P> {
    private static final long HASH_BASE = 0x2545F4914F6CDD1DL;

    private final ExecutionContext bundle;
    private final ObjectGoal<TaxTree, P> taxTreeGoal;
    private final FileGoal<P> extractCSVGoal;
    private final ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal;
    private final ObjectGoal<AdapterKMers, P> adapterKMersGoal;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context, for the number of threads
     * @param taxTreeGoal      the goal of the taxonomy
     * @param extractCSVGoal   the goal listing the contigs of the genomes below the hooks
     * @param additionalGoal   the goal of the files of {@code additional.txt}, an {@link AdditionalFastasGoal}
     * @param adapterKMersGoal the goal of the adapter k-mers the database leaves out
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public IsolateFiltersGoal(P project, GoalKey key, ExecutionContext bundle, ObjectGoal<TaxTree, P> taxTreeGoal,
                              FileGoal<P> extractCSVGoal, ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal,
                              ObjectGoal<AdapterKMers, P> adapterKMersGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, taxTreeGoal, extractCSVGoal, additionalGoal, adapterKMersGoal));
        this.bundle = bundle;
        this.taxTreeGoal = taxTreeGoal;
        this.extractCSVGoal = extractCSVGoal;
        this.additionalGoal = additionalGoal;
        this.adapterKMersGoal = adapterKMersGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(getProject().getOutputFile(getKey().getName(), GSProject.GSFileType.DB,
                false));
    }

    @Override
    protected void makeFile(File file) throws IOException {
        TaxTree taxTree = taxTreeGoal.get();
        Map<File, TaxIdNode> additional = additionalGoal.get();
        Map<String, String> contigs = readContigs(extractCSVGoal.getFiles().get(0));
        // The hooks: the parents of the nodes of isolates.
        List<TaxIdNode> hooks = new ArrayList<>();
        for (TaxIdNode n : additional.values()) {
            TaxIdNode k = n == null ? null : n.getParent();
            if (k != null && k.getRankOrdinal() == Rank.ISOLATES.ordinal() && !hooks.contains(k.getParent())) {
                hooks.add(k.getParent());
            }
        }
        Map<File, Long> sizes = ((AdditionalFastasGoal<?>) additionalGoal).getIsolateSizes();
        double fpp = doubleConfigValue(FTConfigKey.ISOLATES_SPLIT_FPP);
        AdapterKMers adapters = adapterKMersGoal.get();
        AdapterKMers usedAdapters = adapters == null || adapters.isEmpty() ? null : adapters;
        long memory = longConfigValueOrHeap();
        MemoryBudget budget = new MemoryBudget(memory);
        int threads = Math.max(1, bundle.getThreads());
        ExecutorService executor = Executors.newFixedThreadPool(threads);
        try (ZipOutputStream zip = new ZipOutputStream(new FileOutputStream(file))) {
            // The chains of all hooks go to one pool in the order of the hooks: a thread that is free starts on
            // the next hook while the one before is still being read, as far as the budget for the filters goes.
            List<Future<?>> futures = new ArrayList<>();
            for (TaxIdNode h : hooks) {
                HookWork work = new HookWork(h, files(taxTree, h, contigs, additional));
                int chains = Math.max(1, Math.min(threads, work.children));
                work.running.set(chains);
                for (int t = 0; t < chains; t++) {
                    futures.add(executor.submit(() -> {
                        BloomFilter filter = chain(work, budget, sizes, fpp, usedAdapters);
                        if (filter != null) {
                            work.results.add(filter);
                        }
                        if (work.running.decrementAndGet() == 0) {
                            write(zip, work);
                            budget.release(work.reserved.get());
                        }
                        return null;
                    }));
                }
            }
            for (Future<?> f : futures) {
                f.get();
            }
        } catch (InterruptedException | java.util.concurrent.ExecutionException e) {
            throw new IOException(e);
        } finally {
            executor.shutdownNow();
        }
    }

    // The budget for the filters in bytes: ft.isolateFiltersMemory in MB, or a quarter of the heap.
    private long longConfigValueOrHeap() {
        int mb = intConfigValue(FTConfigKey.ISOLATE_FILTERS_MEMORY);
        return mb > 0 ? mb * 1024L * 1024L : Runtime.getRuntime().maxMemory() / 4;
    }

    // Writes the filters of a hook as its entry of the zip file.
    private void write(ZipOutputStream zip, HookWork work) throws IOException {
        synchronized (zip) {
            zip.putNextEntry(new ZipEntry(work.hook.getTaxId()));
            ObjectOutputStream out = new ObjectOutputStream(zip);
            out.writeObject(new ArrayList<>(work.results));
            out.flush();
            zip.closeEntry();
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Hook " + work.hook.getTaxId() + ": " + work.children + " children read into "
                    + work.results.size() + " filters.");
        }
    }

    /** The children of a hook still to be read, and the filters of its chains. */
    protected class HookWork {
        final TaxIdNode hook;
        final int children;
        // The isolates first: their distinct k-mers, estimated by fillsize, size the first filter of a chain.
        final ConcurrentLinkedQueue<List<File>> isolates = new ConcurrentLinkedQueue<>();
        final ConcurrentLinkedQueue<List<File>> others = new ConcurrentLinkedQueue<>();
        final List<BloomFilter> results = java.util.Collections.synchronizedList(new ArrayList<>());
        final java.util.concurrent.atomic.AtomicInteger running = new java.util.concurrent.atomic.AtomicInteger();
        final java.util.concurrent.atomic.AtomicLong reserved = new java.util.concurrent.atomic.AtomicLong();

        HookWork(TaxIdNode hook, Map<TaxIdNode, List<File>> files) {
            this.hook = hook;
            children = files.size();
            for (Map.Entry<TaxIdNode, List<File>> e : files.entrySet()) {
                (isIsolate(e.getKey()) ? isolates : others).add(e.getValue());
            }
        }

        List<File> next() {
            List<File> res = isolates.poll();
            return res != null ? res : others.poll();
        }
    }

    /**
     * The memory the filters may take together. A chain reserves room for its first filter and the next one,
     * which is no larger, and waits while that would exceed the budget, unless nothing else is reserved: one
     * chain always runs.
     */
    protected static class MemoryBudget {
        private final long total;
        private long used;

        MemoryBudget(long total) {
            this.total = total;
        }

        synchronized void reserve(long bytes) throws InterruptedException {
            while (used > 0 && used + bytes > total) {
                wait();
            }
            used += bytes;
        }

        synchronized void release(long bytes) {
            used -= bytes;
            notifyAll();
        }
    }

    // The bytes of a Bloom filter for the given entries and false positive probability.
    private long filterBytes(long entries, double fpp) {
        return (long) Math.ceil(-Math.max(1, entries) * Math.log(fpp) / (Math.log(2) * Math.log(2)) / 8);
    }

    /**
     * Returns the files of each child of a hook: each isolate as a child of its own, and each other child of
     * the hook in the taxonomy with the files of the genomes below it.
     *
     * @param taxTree    the taxonomy
     * @param h          the hook
     * @param contigs    the contigs extracted, with their tax ids
     * @param additional the files of {@code additional.txt} with their nodes
     * @return the files per child
     */
    protected Map<TaxIdNode, List<File>> files(TaxTree taxTree, TaxIdNode h, Map<String, String> contigs,
                                               Map<File, TaxIdNode> additional) {
        Map<TaxIdNode, List<File>> res = new LinkedHashMap<>();
        boolean gzip = booleanConfigValue(GSConfigKey.EXTRACT_REFSEQ_GZIP);
        for (Map.Entry<String, String> e : contigs.entrySet()) {
            TaxIdNode c = childOf(h, taxTree.getNodeByTaxId(e.getValue()));
            if (c != null) {
                res.computeIfAbsent(c, x -> new ArrayList<>())
                        .add(new File(getProject().getFastaDir(), e.getKey() + (gzip ? ".fa.gz" : ".fa")));
            }
        }
        for (Map.Entry<File, TaxIdNode> e : additional.entrySet()) {
            TaxIdNode c = childOf(h, e.getValue());
            if (c != null) {
                res.computeIfAbsent(c, x -> new ArrayList<>()).add(e.getKey());
            }
        }
        return res;
    }

    // The child of the hook a node lies at or below, an isolate being a child of its own; null if the node is
    // not below the hook.
    private TaxIdNode childOf(TaxIdNode h, TaxIdNode node) {
        for (TaxIdNode n = node; n != null; n = n.getParent()) {
            TaxIdNode p = n.getParent();
            if (p == h && n.getRankOrdinal() != Rank.ISOLATES.ordinal()) {
                return n;
            }
            if (p != null && p.getRankOrdinal() == Rank.ISOLATES.ordinal() && p.getParent() == h) {
                return n;
            }
        }
        return null;
    }

    // Whether a child of a hook is an isolate: a node below a node of isolates.
    private boolean isIsolate(TaxIdNode child) {
        return child.getParent() != null && child.getParent().getRankOrdinal() == Rank.ISOLATES.ordinal();
    }

    // The distinct k-mers fillsize estimated for the files of a child, or -1 if one of them has none.
    private long estimated(List<File> child, Map<File, Long> sizes) {
        long res = 0;
        for (File f : child) {
            Long n = sizes.get(f.getAbsoluteFile());
            if (n == null || n <= 0) {
                return -1;
            }
            res += n;
        }
        return res;
    }

    // One chain: child after child of a hook, the last filter at the end, null if it took none.
    private BloomFilter chain(HookWork work, MemoryBudget budget, Map<File, Long> sizes, double fpp,
                              AdapterKMers adapters) throws IOException, InterruptedException {
        StoreKMerFilter errors = ((AdditionalFastasGoal<?>) additionalGoal).createStoreKMerFilter();
        BloomFilter old = null;
        // What went into the old filter, which the next one is sized for.
        long inOld = 0;
        for (List<File> child = work.next(); child != null; child = work.next()) {
            BloomFilter current;
            long[] added = new long[1];
            if (old == null) {
                // An isolate's distinct k-mers are known from fillsize, sequencing errors included, which makes
                // the filter larger than needed but saves reading the child twice; other children are counted.
                long expected = estimated(child, sizes);
                if (expected < 0) {
                    HLL sketch = new HLL(15, 6);
                    read(child, kmer -> sketch.addRaw(MurmurHash3DropIn.hash64(kmer, HASH_BASE)), adapters, errors);
                    expected = sketch.cardinality();
                }
                // Room for this filter and the next, which is no larger, kept until the hook is written.
                long bytes = 2 * filterBytes(expected, fpp);
                budget.reserve(bytes);
                work.reserved.addAndGet(bytes);
                BloomFilter first = new BloomFilter(fpp, Math.max(1, expected));
                read(child, kmer -> {
                    if (first.putLong(kmer)) {
                        added[0]++;
                    }
                }, adapters, errors);
                current = first;
            } else {
                BloomFilter previous = old;
                BloomFilter next = new BloomFilter(fpp, Math.max(1, inOld));
                read(child, kmer -> {
                    if (previous.containsLong(kmer) && next.putLong(kmer)) {
                        added[0]++;
                    }
                }, adapters, errors);
                current = next;
            }
            old = current;
            // The next filter needs room only for what went into this one.
            inOld = added[0];
        }
        return old;
    }

    private void read(List<File> files, LongConsumer sink, AdapterKMers adapters, StoreKMerFilter errors)
            throws IOException {
        for (File f : files) {
            new KMerReader(f, sink, adapters, errors).readFasta(f);
        }
    }

    // The accession and tax id of each contig extracted, from the CSV file of extractrefseqcsv.
    private Map<String, String> readContigs(File file) throws IOException {
        Map<String, String> res = new LinkedHashMap<>();
        if (!file.exists()) {
            return res;
        }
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

    /** Reads the k-mers of a fasta or FASTQ file as the database reads them and hands them on. */
    protected class KMerReader extends AbstractFastaReader {
        private final File file;
        private final LongConsumer sink;
        private final AdapterKMers adapters;
        private final StoreKMerFilter errors;
        private final CGATLongBuffer buffer;
        private final long samplingThreshold;
        private final boolean lowerCase;

        public KMerReader(File file, LongConsumer sink, AdapterKMers adapters, StoreKMerFilter errors) {
            super(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES));
            this.file = file;
            this.sink = sink;
            this.adapters = adapters;
            this.errors = errors;
            buffer = new CGATLongBuffer(intConfigValue(GSConfigKey.KMER_SIZE), intConfigValue(GSConfigKey.MAX_DUST));
            samplingThreshold = KMerSampling.thresholdForOneIn(intConfigValue(GSConfigKey.KMER_SAMPLING));
            lowerCase = booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES);
        }

        @Override
        protected void start() {
            if (errors != null) {
                errors.startFile(file, isFastq());
            }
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
                            && (adapters == null || !adapters.contains(kmer))
                            && (errors == null || !errors.exclude(kmer))) {
                        sink.accept(kmer);
                    }
                }
            }
        }
    }
}
