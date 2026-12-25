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

import net.agkn.hll.HLL;
import org.metagene.genestrip.util.MurmurHash3DropIn;
import org.metagene.genestrip.goals.refseq.AssemblyMetadataGoal;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.gdist.store.GDistLayout;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.refseq.DBGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.AccessionTrie;
import org.metagene.genestrip.refseq.AssemblyInfo;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.ByteArrayUtil;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;

/**
 * The pass of gdist over the genomes: computes, as {@code gd.positions} and {@code gd.topicRows} say,
 * the positions with the k-mers per part of every data and genome node, and the rows of the topic
 * model. With both off it reads nothing.
 * <p>
 * Positions: for every k-mer of a laid out contig that the store holds at or below the node its genome
 * is measured at ({@code gd.rank}), the part of the genome it lies in. A k-mer the store holds higher
 * up, shared with other taxa, gets no position: it does not stand for the node. With the rows off, only the contigs laid out
 * form k-mers, as all others are skipped.
 * <p>
 * Rows: for every genome the update of the database considered, how many of its k-mers the store holds
 * at each node. The update reads every genome in {@code refseq.updateScope}, not only those of the
 * database's taxa and not only those admitted by {@code refseq.maxGenomesPerTaxid}, and so does this
 * pass when it computes rows; it then always reads the RefSeq release. A genome sits at its data or
 * genome node where the fill stored it, otherwise at the lowest node of the database's tree its taxon
 * falls under. Its key is its assembly where the assembly summary knows it, the genome key of its
 * accessions otherwise, or its taxon where a taxon has one genome only.
 * <p>
 * Positions a database file holds already are taken from it rather than computed again: for the
 * database of Genestrip from its own file, so that turning the rows on later does not repeat the
 * positions; for the FT database from the file of the database of Genestrip, since the FT update keeps
 * every k-mer at its store index. Where that file holds none, the FT database takes them from
 * {@code fallbackGoal}, the pass on the database of Genestrip; its own pass, if the rows ask for one,
 * computes no positions, as its layout would have to be made for the FT tree. The k-mers per part are
 * always counted on the database at hand, and so are the rows: the FT update moves k-mers to other
 * nodes.
 *
 * @param <P> the project type
 */
public class GDistComputeGoal<P extends FTProject> extends AbstractGDistGoal<GDistData, P> {
    private final ObjectGoal<GDistLayout, P> layoutGoal;
    private final AssemblyMetadataGoal<P> assemblyMetaGoal;
    private final File positionsFile;
    private final ObjectGoal<GDistData, P> fallbackGoal;
    private final boolean positionsOn;
    private final boolean rowsOn;

    // Held for the pass.
    private GDistLayout layout;
    private GDistPositions positions;
    private boolean positionsInPass;
    private AccessionTrie<AssemblyInfo> assemblies;
    private GSConfigKey.UpdateScope updateScope;
    private Set<TaxTree.TaxIdNode> selectedTaxNodes;
    private Set<TaxTree.TaxIdNode> excludedTaxNodes;
    private Map<String, RowSum> rowSums;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context for the reading threads
     * @param categoriesGoal   the goal of the RefSeq categories to read
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param fnaFilesGoal     the goal of the RefSeq release files
     * @param additionalGoal   the goal of the additional fasta files with their tax nodes
     * @param accessionMapGoal the goal of the map from accessions to tax nodes
     * @param storeGoal        the goal loading the database
     * @param layoutGoal       the goal laying out the genomes for the positions; asked only if the
     *                         positions are computed in this pass
     * @param assemblyMetaGoal the goal providing the assemblies, asked only for the rows and only if a
     *                         category holds genomes that are not one per taxon: there it tells the
     *                         replicons of a complete assembly to be one genome
     * @param positionsFile    the database file whose positions are taken if it holds them: the
     *                         database's own, or for the FT database that of the database of Genestrip
     * @param fallbackGoal     for the FT database, the pass on the database of Genestrip, asked for the
     *                         positions if its file holds none; {@code null} for the database of
     *                         Genestrip, which then computes them in its own pass
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public GDistComputeGoal(P project, GoalKey key, ExecutionContext bundle,
                            ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                            ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                            ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                            ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                            ObjectGoal<GDistLayout, P> layoutGoal,
                            AssemblyMetadataGoal<P> assemblyMetaGoal,
                            File positionsFile, ObjectGoal<GDistData, P> fallbackGoal, Goal<P>... deps) {
        // The update reads the release whether or not the database was filled from it, and so do the rows.
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, project.booleanConfigValue(GSConfigKey.REF_SEQ_DB)
                        || project.booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS), deps);
        this.layoutGoal = layoutGoal;
        this.assemblyMetaGoal = assemblyMetaGoal;
        this.positionsFile = positionsFile;
        this.fallbackGoal = fallbackGoal;
        positionsOn = project.booleanConfigValue(GDistConfigKey.GD_POSITIONS);
        rowsOn = project.booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS);
    }

    // Whether a row can be keyed by its assembly: only in a category whose genomes are not one per
    // taxon, as there the replicons of a complete assembly have keys of their own. Elsewhere the taxon
    // is the genome, and the assembly reports are not fetched.
    private boolean isAssembliesNeeded() {
        for (RefSeqCategory category : categoriesGoal.get()) {
            if (!category.isOneGenomePerTaxon()) {
                return true;
            }
        }
        return false;
    }

    // The rows read the contigs as the update does.
    @Override
    protected boolean isAssemblyAccessionsOnly() {
        return rowsOn ? booleanConfigValue(GSConfigKey.UPDATE_WITH_ASSEMBLY_ACCESSIONS_ONLY)
                : super.isAssemblyAccessionsOnly();
    }

    @Override
    @SuppressWarnings("unchecked")
    protected void doMakeThis() {
        try {
            GDistPositions given = null;
            Map<String, String> givenSources = null;
            positionsInPass = false;
            if (positionsOn) {
                given = GDistDBFile.hasPositions(positionsFile) ? GDistDBFile.read(positionsFile) : null;
                if (given != null) {
                    if (getLogger().isInfoEnabled()) {
                        getLogger().info("Taking the positions of " + positionsFile);
                    }
                    // Null for a file from before the sources were stored.
                    givenSources = (Map<String, String>) GDistDBFile.readEntry(positionsFile, GDistDBFile.SOURCES_ENTRY);
                } else if (fallbackGoal == null) {
                    positionsInPass = true;
                } else {
                    GDistData fallback = fallbackGoal.get();
                    given = fallback.getPositions();
                    givenSources = fallback.getSources();
                }
            }
            if (!positionsInPass && !rowsOn) {
                // No pass over the genomes: at most the k-mers per part, from the positions taken over.
                Map<String, long[]> parts = null;
                if (given != null) {
                    KMerStore<SmallTaxTree.SmallTaxIdNode> store = storeGoal.get().convertKMerStore();
                    parts = countParts(given, store);
                }
                set(new GDistData(given, givenSources, parts, null));
                return;
            }
            if (positionsInPass) {
                layout = layoutGoal.get();
            }
            prepare();
            if (positionsInPass) {
                positions = new GDistPositions(intConfigValue(GDistConfigKey.GD_BINS), kMerSortedArray.getEntries());
            }
            if (rowsOn) {
                assemblies = isAssembliesNeeded() ? assemblyMetaGoal.get() : null;
                updateScope = (GSConfigKey.UpdateScope) configValue(GSConfigKey.UPDATE_SCOPE);
                TaxNodeSelection selection = taxNodesGoal.get();
                selectedTaxNodes = selection.getSelected();
                excludedTaxNodes = selection.getExcluded();
                rowSums = new ConcurrentHashMap<>();
            }
            readFastas();
            afterPass();
            GDistPositions result = positionsInPass ? positions : given;
            Map<String, String> sources = positionsInPass ? sources(layout) : givenSources;
            Map<String, long[]> parts = result == null ? null : countParts(result, kMerSortedArray);
            Map<String, long[]> distinct = new HashMap<>();
            Map<String, long[][]> rows = rowsOn ? buildRows(distinct) : null;
            if (positionsInPass && getLogger().isInfoEnabled()) {
                long[] counts = positions.count();
                getLogger().info("k-mers with a part of their genome: " + counts[0] + ", ambiguous: " + counts[1]
                        + ", of " + positions.getEntries() + " stored k-mers, in " + positions.getBins() + " parts");
            }
            set(new GDistData(result, sources, parts, rows, distinct.isEmpty() ? null : distinct));
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            layout = null;
            positions = null;
            assemblies = null;
            selectedTaxNodes = null;
            excludedTaxNodes = null;
            rowSums = null;
            releaseAfterPass();
        }
    }

    // Per tax id of a node measured at, the tax id of the node its laid out genome sits at.
    private Map<String, String> sources(GDistLayout layout) {
        Map<String, String> res = new HashMap<>();
        for (Map.Entry<Integer, Integer> e : layout.getSources().entrySet()) {
            res.put(nodeByPos[e.getKey()].getTaxId(), nodeByPos[e.getValue()].getTaxId());
        }
        return res;
    }

    private Map<String, long[]> countParts(GDistPositions positions, KMerStore<SmallTaxTree.SmallTaxIdNode> store) {
        long start = System.currentTimeMillis();
        Map<String, long[]> parts = positions.countKMersPerPart(store, rank);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Counted the k-mers per part of the genome for " + parts.size() + " nodes in "
                    + (System.currentTimeMillis() - start) / 1000 + " s.");
        }
        return parts;
    }

    // Turns the sums into rows along the path of each genome's node; counts off the path are left out. The
    // distinct k-mers of the rows read from FASTQ files go to the given map, aligned with the rows of their
    // node, nought for a row of a FASTA genome.
    private Map<String, long[][]> buildRows(Map<String, long[]> distinct) {
        Map<String, List<long[]>> lists = new HashMap<>();
        Map<String, List<RowSum>> sumLists = new HashMap<>();
        long genomes = 0;
        long held = 0;
        long offPath = 0;
        for (RowSum sum : rowSums.values()) {
            offPath += sum.offPath;
            long total = 0;
            for (long c : sum.counts) {
                total += c;
            }
            // A genome none of whose k-mers the database holds has no row: it adds nothing to a topic.
            if (total == 0) {
                continue;
            }
            held += total;
            lists.computeIfAbsent(sum.node.getTaxId(), t -> new ArrayList<>()).add(sum.counts);
            sumLists.computeIfAbsent(sum.node.getTaxId(), t -> new ArrayList<>()).add(sum);
            genomes++;
        }
        for (Map.Entry<String, List<RowSum>> e : sumLists.entrySet()) {
            List<RowSum> sums = e.getValue();
            long[] d = new long[sums.size()];
            boolean any = false;
            for (int i = 0; i < d.length; i++) {
                if (sums.get(i).distinct != null) {
                    d[i] = sums.get(i).distinct.cardinality();
                    any = true;
                }
            }
            if (any) {
                distinct.put(e.getKey(), d);
            }
        }
        // A HashMap of arrays, so that it serializes as it is.
        HashMap<String, long[][]> rows = new HashMap<>();
        for (Map.Entry<String, List<long[]>> e : lists.entrySet()) {
            rows.put(e.getKey(), e.getValue().toArray(new long[0][]));
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Topic rows: " + genomes + " genomes at " + rows.size() + " nodes, " + held
                    + " k-mers held on their paths" + (offPath > 0 ? ", " + offPath + " off them, left out" : ""));
        }
        return rows;
    }

    /**
     * A genome's row while the pass adds to it, from several readers at once: its k-mers per node of the
     * path from its node to the root, the node first, and those held off that path. The genome's key
     * only groups its contigs and is not kept.
     */
    // The row counts every occurrence of a k-mer, as the topic model wants it: reads draw the k-mers of a
    // genome as often as they occur in it. A genome read from FASTQ files, the reads of an isolate, counts
    // each k-mer about as often as it is covered; for its number of distinct k-mers, which the Jaccard field
    // needs, the row also sketches its distinct k-mers on the path. For a FASTA genome the row's sum is that
    // number but for its repeats.
    private static final class RowSum {
        final SmallTaxTree.SmallTaxIdNode node;
        final long[] counts;
        long offPath;
        // The distinct k-mers held on the path, for a genome read from FASTQ files only.
        HLL distinct;

        RowSum(SmallTaxTree.SmallTaxIdNode node) {
            this.node = node;
            counts = new long[node.getDepth() + 1];
        }

        synchronized void add(long[] contigCounts, long contigOffPath) {
            for (int i = 0; i < counts.length; i++) {
                counts[i] += contigCounts[i];
            }
            offPath += contigOffPath;
        }

        synchronized void sketchDistinct() {
            if (distinct == null) {
                distinct = new HLL(HLL_LOG2M, HLL_REGISTER_WIDTH);
            }
        }

        synchronized void addHashes(long[] hashes, int n) {
            for (int i = 0; i < n; i++) {
                distinct.addRaw(hashes[i]);
            }
        }
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new ComputeReader(contigsPerTaxid);
    }

    // The batch carries the contig's leaf and the k-mer's part together as its int payload, or -1 where
    // the k-mer is looked up for the rows only.
    private static final int BIN_BITS = 8;
    private static final int BIN_MASK = (1 << BIN_BITS) - 1;
    private static final int BATCH_SIZE = 128;
    // The sketch of the distinct k-mers of a genome read from FASTQ files: as fillsize sketches.
    private static final int HLL_LOG2M = 15;
    private static final int HLL_REGISTER_WIDTH = 6;
    private static final long HASH_BASE = 0x2545F4914F6CDD1DL;
    private static final int HASH_BUFFER = 4096;

    private class ComputeReader extends GDistReader
            implements RadixKMerStore.BatchPositionConsumer<SmallTaxTree.SmallTaxIdNode> {
        private final long[] storeIndex = new long[1];
        /**
         * Buffers for the batched store lookup, or {@code null} for a store without one. The lookup is
         * memory-latency bound, and a batch lets many of its cache misses overlap. A batch holds k-mers
         * of one contig only, as the rows add them to the contig's genome.
         */
        private final RadixKMerStore.BatchBuffers batch;
        private final int k = intConfigValue(GSConfigKey.KMER_SIZE);
        private GDistLayout.Place place;
        // The row of the current contig's genome, or null; the contig's k-mers per node of the row's path
        // so far, and those held off it.
        private RowSum row;
        // Long enough for the longest path of the tree, so that it is allocated once per reader.
        private final long[] contigCounts;
        private long contigOffPath;
        // The hashes of the contig's k-mers on the path, for a row that sketches its distinct k-mers.
        private final long[] hashes = rowsOn ? new long[HASH_BUFFER] : null;
        private int hashCount;
        // Per node position, its index on the path of the current row, or -1; only the path is ever set,
        // and reset when the contig ends.
        private final int[] pathIndexByPos;
        // Whether the current contig was included by the database's selection, before the rows widen it.
        private boolean selected;
        // The genome of the last contig and its row (see rowFor()).
        private RowSum lastRow;
        private SmallTaxTree.SmallTaxIdNode lastAt;
        private Object lastIdentity;
        private byte[] lastKey = new byte[64];
        private int lastKeyLength;

        ComputeReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
            // The leaf's position must fit beside the part in the payload.
            batch = kMerSortedArray instanceof RadixKMerStore && nodeCount < (1 << (31 - BIN_BITS))
                    ? new RadixKMerStore.BatchBuffers(BATCH_SIZE) : null;
            pathIndexByPos = rowsOn ? new int[nodeCount] : null;
            if (pathIndexByPos != null) {
                Arrays.fill(pathIndexByPos, -1);
            }
            int maxDepth = 0;
            if (rowsOn) {
                for (int pos = 0; pos < nodeCount; pos++) {
                    maxDepth = Math.max(maxDepth, nodeByPos[pos].getDepth());
                }
            }
            contigCounts = new long[maxDepth + 1];
        }

        @Override
        protected void updateLeafNode() {
            selected = includeContig;
            super.updateLeafNode();
        }


        @Override
        protected void contigStarted() {
            place = null;
            row = null;
            if (positionsInPass && contigAnchor != null) {
                GDistLayout.Place p = layout.get(target, 1, accessionEnd);
                if (p != null && p.getNodePos() == contigAnchor.getPosition()) {
                    place = p;
                }
            }
            if (rowsOn) {
                row = rowFor();
                if (row != null && isFastq()) {
                    row.sketchDistinct();
                }
                if (row != null) {
                    int i = 0;
                    for (SmallTaxTree.SmallTaxIdNode n = row.node; n != null; n = n.getParent()) {
                        pathIndexByPos[n.getPosition()] = i++;
                    }
                }
            }
            if (place == null && row == null) {
                // Neither in a genome that defines positions nor wanted for the rows: no k-mers to form.
                skipContig();
            }
        }

        // The row of the current contig's genome, or null if the update did not read the contig. A
        // contig the selection passed over is read here if the update read it.
        private RowSum rowFor() {
            SmallTaxTree.SmallTaxIdNode at;
            if (selected) {
                at = leafNode != null ? leafNode : lowestInTree(node);
            } else {
                if (node == null || !DBGoal.isContigInScope(updateScope, selectedTaxNodes, excludedTaxNodes, node,
                        isRefSeqReleaseContig())) {
                    return null;
                }
                at = lowestInTree(node);
                if (at != null) {
                    includeContig = true;
                }
            }
            if (at == null) {
                return null;
            }
            // The genome of the contig, told without making a string: its node with, by the case, nothing
            // more (a genome node), the taxon (one genome per taxon), its assembly, or the bytes of its
            // genome key in the header.
            Object identity;
            int keyEnd = 0;
            if (at.getRankOrdinal() == Rank.GENOME.ordinal()) {
                identity = at;
            } else if (isOneGenomePerTaxon()) {
                identity = node;
            } else {
                int end = ByteArrayUtil.indexOf(target, 0, size, ' ');
                if (end < 0) {
                    end = size;
                    while (end > 1 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                        end--;
                    }
                }
                keyEnd = 1 + GenomeKeyTrie.genomeKeyLength(target, 1, end);
                AssemblyInfo info = assemblies == null ? null : assemblies.get(target, 1, keyEnd);
                identity = info;
            }
            // The contigs of a genome mostly follow each other, so the last one's row is tried first.
            if (lastRow != null && at == lastAt && identity == lastIdentity
                    && (identity != null || sameKey(keyEnd))) {
                return lastRow;
            }
            String key;
            if (identity == at) {
                key = "";
            } else if (identity == node) {
                key = node.getTaxId();
            } else if (identity != null) {
                key = "assembly:" + new String(((AssemblyInfo) identity).getKey());
            } else {
                key = new String(target, 1, keyEnd - 1);
            }
            RowSum row = rowSums.computeIfAbsent(at.getTaxId() + '\t' + key, s -> new RowSum(at));
            lastRow = row;
            lastAt = at;
            lastIdentity = identity;
            if (identity == null) {
                if (lastKey.length < keyEnd - 1) {
                    lastKey = new byte[2 * (keyEnd - 1)];
                }
                System.arraycopy(target, 1, lastKey, 0, keyEnd - 1);
                lastKeyLength = keyEnd - 1;
            }
            return row;
        }

        // Whether the genome key in the header, target[1, keyEnd), is the last contig's.
        private boolean sameKey(int keyEnd) {
            int length = keyEnd - 1;
            if (length != lastKeyLength) {
                return false;
            }
            for (int i = 0; i < length; i++) {
                if (target[1 + i] != lastKey[i]) {
                    return false;
                }
            }
            return true;
        }

        // The lowest node of the database's tree at or above the given taxon.
        private SmallTaxTree.SmallTaxIdNode lowestInTree(TaxTree.TaxIdNode taxon) {
            for (TaxTree.TaxIdNode n = taxon; n != null; n = n.getParent()) {
                SmallTaxTree.SmallTaxIdNode small = tree.getNodeByTaxId(n.getTaxId());
                if (small != null) {
                    return small;
                }
            }
            return null;
        }

        // The position is the contig's offset plus the base the k-mer starts at: the reader has counted
        // the bases up to the k-mer's last one. Always false: whether a k-mer is counted feeds no limit
        // here.
        @Override
        protected boolean handleStore(long kmer) {
            if (place == null && row == null) {
                return false;
            }
            int payload = place == null ? -1
                    : (place.getNodePos() << BIN_BITS)
                      | GDistPositions.bin(place.getOffset() + bpsInContig - k, place.getLength(), positions.getBins());
            if (batch != null) {
                if (batch.add(kmer, payload)) {
                    flushBatch();
                }
            } else {
                SmallTaxTree.SmallTaxIdNode stored = kMerSortedArray.getLong(kmer, storeIndex);
                if (stored != null) {
                    accept(kmer, payload, stored, storeIndex[0]);
                }
            }
            return false;
        }

        private void flushBatch() {
            if (batch != null && !batch.isEmpty()) {
                ((RadixKMerStore<SmallTaxTree.SmallTaxIdNode>) kMerSortedArray).getBatch(batch,
                        (RadixKMerStore.BatchPositionConsumer<SmallTaxTree.SmallTaxIdNode>) this);
            }
        }

        // A k-mer the store holds: recorded if it is stored at or below the node its contig's genome is
        // measured at, and counted at its node for the rows.
        @Override
        public void accept(long kmer, int payload, SmallTaxTree.SmallTaxIdNode stored, long position) {
            if (payload >= 0 && anchorByPos[stored.getPosition()] == (payload >>> BIN_BITS)) {
                positions.add(position, payload & BIN_MASK);
            }
            if (row != null) {
                int i = pathIndexByPos[stored.getPosition()];
                if (i >= 0) {
                    contigCounts[i]++;
                    if (row.distinct != null) {
                        hashes[hashCount++] = MurmurHash3DropIn.hash64(kmer, HASH_BASE);
                        if (hashCount == hashes.length) {
                            row.addHashes(hashes, hashCount);
                            hashCount = 0;
                        }
                    }
                } else {
                    contigOffPath++;
                }
            }
        }

        // The contig's k-mers still in the batch are looked up before the next contig changes the row.
        @Override
        protected void endContig() {
            flushBatch();
            if (row != null) {
                row.add(contigCounts, contigOffPath);
                if (hashCount > 0) {
                    row.addHashes(hashes, hashCount);
                    hashCount = 0;
                }
                int length = row.counts.length;
                Arrays.fill(contigCounts, 0, length, 0);
                contigOffPath = 0;
                for (SmallTaxTree.SmallTaxIdNode n = row.node; n != null; n = n.getParent()) {
                    pathIndexByPos[n.getPosition()] = -1;
                }
            }
            super.endContig();
        }

        @Override
        protected void afterPass() {
            flushBatch();
        }
    }
}
