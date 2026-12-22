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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.MatchResultGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.FastqKMerMatcher;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

import org.apache.commons.logging.Log;
import org.apache.commons.logging.LogFactory;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Counts, while reads are matched, each read in the part of the genome of one of its k-mers, at the
 * node the genome distribution is measured at ({@code gd.rank}, see {@link GDistPositions#anchor}).
 * <p>
 * The matcher records every k-mer of a read the store holds (see
 * {@link FastqKMerMatcher#setRecordKMers(boolean)}). A read counts at every such node that one of its
 * k-mers lies at or below, in every part of the genome that one of these k-mers lies in, once per
 * part. A short read lies in one part, a long read may cover several. The class
 * of the read is not asked, and a read without a class counts as well: a read that is uncertain is
 * classified at a higher node, while the distribution is wanted at the genome. So a read may count at
 * several nodes. A read of an organism that carries a stretch of a relative counts at the relative
 * too, in the part of that stretch, which is what shows that the relative's hits lie in few places.
 * Taking every k-mer with a part, rather than the read's deepest k-mer, keeps a read of a strain
 * other than the one laid out: its deepest k-mers are its own and have no part, while those it shares
 * with the laid out genome have. A read with such k-mers but none with a part counts as without a
 * position, or as ambiguous if one lies in more than one part.
 * <p>
 * The counts are kept per fastq key and handed to the result's {@link GDistCountsPerTaxid} when the
 * key is done. Called by the matcher from several threads at once.
 * <p>
 * The part of a k-mer is not looked up for every k-mer of a read. The k-mers of a read come in runs
 * at one tax id, and such a run lies in one part of the genome but where it crosses from one part into
 * the next. So per run the k-mers are looked up only until one has a part. A part a run crosses into
 * is then seen with the next run, which a read that goes on has soon.
 */
public class GDistCounter implements MatchResultGoal.AfterMatchCallback {
    private static final Log LOGGER = LogFactory.getLog(GDistCounter.class);

    private final GDistPositions positions;
    private final Map<String, String> sources;
    // Per node position of the matched database's tree, the node there and the node its k-mers are
    // measured at, or null.
    private final SmallTaxTree.SmallTaxIdNode[] nodeByPos;
    private final SmallTaxTree.SmallTaxIdNode[] anchorByPos;
    // The counts of every matcher thread, by node position, so that a read takes no lock and looks
    // nothing up in a map; summed when the key is done.
    private final ThreadLocal<Counts[]> localCounts = ThreadLocal.withInitial(this::newLocalCounts);
    // The nodes measured at that the read at hand has k-mers of, per matcher thread.
    private final ThreadLocal<ReadNodes> localReadNodes = ThreadLocal.withInitial(ReadNodes::new);
    private final List<Counts[]> allLocalCounts = new ArrayList<>();

    /** The nodes measured at that one read has k-mers of, with the parts of the genome these lie in. */
    private static final class ReadNodes {
        // The parts are a bit set of WORDS longs per node, which holds every part there can be.
        static final int WORDS = (GDistPositions.MAX_BINS + 64) / 64;
        SmallTaxTree.SmallTaxIdNode[] nodes = new SmallTaxTree.SmallTaxIdNode[8];
        long[] parts = new long[8 * WORDS];
        boolean[] ambiguous = new boolean[8];
        int size;

        // The place of the node, which is added if the read has not been at it yet.
        int indexOf(SmallTaxTree.SmallTaxIdNode node) {
            for (int i = 0; i < size; i++) {
                if (nodes[i] == node) {
                    return i;
                }
            }
            if (size == nodes.length) {
                nodes = java.util.Arrays.copyOf(nodes, 2 * size);
                parts = java.util.Arrays.copyOf(parts, 2 * size * WORDS);
                ambiguous = java.util.Arrays.copyOf(ambiguous, 2 * size);
            }
            nodes[size] = node;
            java.util.Arrays.fill(parts, size * WORDS, (size + 1) * WORDS, 0L);
            ambiguous[size] = false;
            return size++;
        }
    }

    /** The counts of one node for the key at hand. */
    private static final class Counts {
        final long[] histogram;
        long withoutPosition;
        long ambiguous;

        Counts(int bins) {
            histogram = new long[bins];
        }

        void add(Counts other) {
            for (int i = 0; i < histogram.length; i++) {
                histogram[i] += other.histogram[i];
            }
            withoutPosition += other.withoutPosition;
            ambiguous += other.ambiguous;
        }
    }

    /**
     * Creates the counter.
     *
     * @param positions the positions of the database matched against
     * @param tree      the tree of that database
     * @param rank      the rank the genome distribution is measured at
     * @param sources   per tax id of a node measured at, the tax id of the node its genome is from, or
     *                  {@code null}
     */
    public GDistCounter(GDistPositions positions, SmallTaxTree tree, Rank rank, Map<String, String> sources) {
        this.positions = positions;
        this.sources = sources;
        nodeByPos = new SmallTaxTree.SmallTaxIdNode[tree.getNodeCount()];
        anchorByPos = new SmallTaxTree.SmallTaxIdNode[tree.getNodeCount()];
        for (SmallTaxTree.SmallTaxIdNode node : tree) {
            nodeByPos[node.getPosition()] = node;
            anchorByPos[node.getPosition()] = GDistPositions.anchor(node, rank);
        }
    }

    private Counts[] newLocalCounts() {
        Counts[] counts = new Counts[nodeByPos.length];
        synchronized (allLocalCounts) {
            allLocalCounts.add(counts);
        }
        return counts;
    }

    // One pass over the read's k-mers: per node measured at, the parts of the genome the read's k-mers
    // lie in. The part is looked up per run of k-mers at one tax id, until a k-mer of the run has one.
    @Override
    public void afterMatch(FastqKMerMatcher.MatcherReadEntry entry, boolean found) {
        if (!found || entry.kmerNodes == null) {
            return;
        }
        Counts[] local = localCounts.get();
        ReadNodes readNodes = localReadNodes.get();
        readNodes.size = 0;
        SmallTaxTree.SmallTaxIdNode runNode = null;
        // Whether the run at hand still wants a part, and the place of its node measured at.
        boolean wanted = false;
        int index = -1;
        for (int i = 0; i < entry.kmerCount; i++) {
            SmallTaxTree.SmallTaxIdNode node = entry.kmerNodes[i];
            if (node != runNode) {
                runNode = node;
                SmallTaxTree.SmallTaxIdNode at = anchorByPos[node.getPosition()];
                wanted = at != null;
                if (wanted) {
                    index = readNodes.indexOf(at);
                }
            }
            if (wanted) {
                int value = part(entry.kmerPos[i]);
                if (value == GDistPositions.AMBIGUOUS) {
                    readNodes.ambiguous[index] = true;
                } else if (value != GDistPositions.NONE) {
                    int part = value - 1;
                    readNodes.parts[index * ReadNodes.WORDS + (part >>> 6)] |= 1L << (part & 63);
                    wanted = false;
                }
            }
        }
        for (int i = 0; i < readNodes.size; i++) {
            Counts c = countsOf(local, readNodes.nodes[i]);
            boolean any = false;
            for (int w = 0; w < ReadNodes.WORDS; w++) {
                long bits = readNodes.parts[i * ReadNodes.WORDS + w];
                while (bits != 0) {
                    c.histogram[(w << 6) + Long.numberOfTrailingZeros(bits)]++;
                    bits &= bits - 1;
                    any = true;
                }
            }
            if (any) {
                // Counted above, in every part the read lies in.
            } else if (readNodes.ambiguous[i]) {
                c.ambiguous++;
            } else {
                c.withoutPosition++;
            }
        }
    }

    /**
     * Returns the part of the genome the k-mer at a store index lies in, as the positions hold it.
     * Called from several matcher threads at once.
     *
     * @param storeIndex the store index of the k-mer
     * @return {@link GDistPositions#NONE}, {@code 1..bins} for a part, or {@link GDistPositions#AMBIGUOUS}
     */
    protected int part(long storeIndex) {
        return positions.get(storeIndex);
    }

    private Counts countsOf(Counts[] local, SmallTaxTree.SmallTaxIdNode node) {
        int pos = node.getPosition();
        Counts c = local[pos];
        if (c == null) {
            c = local[pos] = new Counts(positions.getBins());
        }
        return c;
    }

    // The counts of all threads summed, per node, and the threads' counts cleared for the next key. Only
    // called while no read is matched.
    private Map<SmallTaxTree.SmallTaxIdNode, Counts> takeCounts() {
        Map<SmallTaxTree.SmallTaxIdNode, Counts> res = new HashMap<>();
        synchronized (allLocalCounts) {
            for (Counts[] local : allLocalCounts) {
                for (int pos = 0; pos < local.length; pos++) {
                    if (local[pos] != null) {
                        res.computeIfAbsent(nodeByPos[pos], n -> new Counts(positions.getBins())).add(local[pos]);
                        local[pos] = null;
                    }
                }
            }
        }
        return res;
    }

    // Hands the counts of the key to the result and starts afresh for the next key.
    @Override
    public void afterKey(String key, MatchingResult res) {
        Map<String, CountsPerTaxid> stats = res.getTaxid2Stats();
        if (sources != null) {
            for (Map.Entry<String, String> e : sources.entrySet()) {
                CountsPerTaxid target = stats.get(e.getKey());
                if (target instanceof GDistCountsPerTaxid) {
                    ((GDistCountsPerTaxid) target).setSource(e.getValue());
                }
            }
        }
        Map<SmallTaxTree.SmallTaxIdNode, Counts> counts = takeCounts();
        int missing = 0;
        for (Map.Entry<SmallTaxTree.SmallTaxIdNode, Counts> e : counts.entrySet()) {
            CountsPerTaxid target = stats.get(e.getKey().getTaxId());
            if (target instanceof GDistCountsPerTaxid) {
                Counts c = e.getValue();
                ((GDistCountsPerTaxid) target).addCounts(c.histogram, c.withoutPosition, c.ambiguous);
            } else {
                missing++;
            }
        }
        if (missing > 0 && LOGGER.isWarnEnabled()) {
            LOGGER.warn("No counts in the result of " + key + " for " + missing + " nodes with reads in their genome "
                    + "distribution; their histograms are not reported.");
        }
    }
}
