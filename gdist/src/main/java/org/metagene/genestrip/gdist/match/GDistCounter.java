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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.MatchResultGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.FastqKMerMatcher;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.SharedFractionEstimator;
import org.metagene.genestrip.store.KMerStore;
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
 * {@link FastqKMerMatcher#setRecordKMers(boolean)}). A read counts at such a node if one of its k-mers
 * lies at the node or below it and the node lies on the lineage of the read's class, at or above or
 * below it; it counts in the part of the first such k-mer that has one. Taking the first with a part,
 * rather than the read's deepest k-mer, keeps a read of a strain other than the one laid out: its
 * deepest k-mers are its own and have no part, while those it shares with the laid out genome have.
 * A read with such k-mers but none with a part counts as without a position, or as ambiguous if one
 * lies in more than one part.
 * <p>
 * The counts are kept per fastq key and handed to the result's {@link GDistCountsPerTaxid} when the
 * key is done. Called by the matcher from several threads at once.
 * <p>
 * When the key is done, the counter also estimates per such node the share of the genome measured on
 * that the sample contains, and the evolutionary distance from it, with {@link SharedFractionEstimator}
 * over the k-mers of that genome that have a part: the stored ones {@code n}, those the run hit
 * {@code u}, once and twice ({@code f1}, {@code f2}, where the matcher counts hits), and the hits on
 * them {@code c} with the runs they came in, counted from the reads' recorded k-mers. It is the same
 * genome the histogram is measured on, and not every k-mer at or below the node: the strain in the
 * sample cannot carry what only the other strains of a species have.
 */
public class GDistCounter implements MatchResultGoal.AfterMatchCallback {
    private static final Log LOGGER = LogFactory.getLog(GDistCounter.class);

    private final GDistPositions positions;
    private final KMerStore<SmallTaxTree.SmallTaxIdNode> store;
    private final Map<String, String> sources;
    private final SharedFractionEstimator estimator;
    // Per node position of the matched database's tree, the node there and the node its k-mers are
    // measured at, or null.
    private final SmallTaxTree.SmallTaxIdNode[] nodeByPos;
    private final SmallTaxTree.SmallTaxIdNode[] anchorByPos;
    // The counts of every matcher thread, by node position, so that a read takes no lock and looks
    // nothing up in a map; summed when the key is done.
    private final ThreadLocal<Counts[]> localCounts = ThreadLocal.withInitial(this::newLocalCounts);
    private final List<Counts[]> allLocalCounts = new ArrayList<>();
    private FastqKMerMatcher matcher;

    /** The counts of one node for the key at hand. */
    private static final class Counts {
        final long[] histogram;
        long withoutPosition;
        long ambiguous;
        // Hits on k-mers with a part, and the sum of the squares of the lengths of the runs they came in.
        long hits;
        long runSquares;

        Counts(int bins) {
            histogram = new long[bins];
        }

        void add(Counts other) {
            for (int i = 0; i < histogram.length; i++) {
                histogram[i] += other.histogram[i];
            }
            withoutPosition += other.withoutPosition;
            ambiguous += other.ambiguous;
            hits += other.hits;
            runSquares += other.runSquares;
        }
    }

    /**
     * Creates the counter.
     *
     * @param positions the positions of the database matched against
     * @param store     the store of that database, as matched against
     * @param tree      the tree of that database
     * @param rank      the rank the genome distribution is measured at
     * @param sources   per tax id of a node measured at, the tax id of the node its genome is from, or
     *                  {@code null}
     * @param estimator the estimator of the shared fraction, or {@code null} for none
     */
    public GDistCounter(GDistPositions positions, KMerStore<SmallTaxTree.SmallTaxIdNode> store, SmallTaxTree tree,
                        Rank rank, Map<String, String> sources, SharedFractionEstimator estimator) {
        this.positions = positions;
        this.store = store;
        this.sources = sources;
        this.estimator = estimator;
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

    /**
     * Sets the matcher whose hits are read when a key is done, for the shared fraction.
     *
     * @param matcher the matcher
     */
    public void setMatcher(FastqKMerMatcher matcher) {
        this.matcher = matcher;
    }

    // One pass over the read's k-mers: the runs of hits on k-mers with a part, per node measured at, and
    // the first k-mer of the read with a part at or below a node on the lineage of the read's class.
    @Override
    public void afterMatch(FastqKMerMatcher.MatcherReadEntry entry, boolean found) {
        SmallTaxTree.SmallTaxIdNode classNode = entry.classNode;
        if (!found || classNode == null || entry.kmerNodes == null) {
            return;
        }
        Counts[] local = localCounts.get();
        SmallTaxTree.SmallTaxIdNode runAt = null;
        long run = 0;
        SmallTaxTree.SmallTaxIdNode first = null;
        int firstValue = 0;
        boolean ambiguous = false;
        // Whether the last node measured at that was looked at lies on the class's lineage: the k-mers of
        // a read mostly share it, so the walk up the tree is made once per node rather than per k-mer.
        SmallTaxTree.SmallTaxIdNode checked = null;
        boolean onLineage = false;
        for (int i = 0; i < entry.kmerCount; i++) {
            int value = positions.get(entry.kmerPos[i]);
            boolean hasPart = value != GDistPositions.NONE && value != GDistPositions.AMBIGUOUS;
            SmallTaxTree.SmallTaxIdNode at = anchorByPos[entry.kmerNodes[i].getPosition()];
            SmallTaxTree.SmallTaxIdNode runNode = hasPart ? at : null;
            if (runNode != runAt) {
                addRun(local, runAt, run);
                runAt = runNode;
                run = 0;
            }
            if (runNode != null) {
                run++;
            }
            if (firstValue == 0 && at != null && (first == null || at == first)) {
                if (at != checked) {
                    checked = at;
                    onLineage = isAtOrBelow(at, classNode) || isAtOrBelow(classNode, at);
                }
                if (onLineage) {
                    first = at;
                    if (hasPart) {
                        firstValue = value;
                    } else if (value == GDistPositions.AMBIGUOUS) {
                        ambiguous = true;
                    }
                }
            }
        }
        addRun(local, runAt, run);
        if (first != null) {
            Counts c = countsOf(local, first);
            if (firstValue != 0) {
                c.histogram[firstValue - 1]++;
            } else if (ambiguous) {
                c.ambiguous++;
            } else {
                c.withoutPosition++;
            }
        }
    }

    private void addRun(Counts[] local, SmallTaxTree.SmallTaxIdNode at, long run) {
        if (at != null && run > 0) {
            Counts c = countsOf(local, at);
            c.hits += run;
            c.runSquares += run * run;
        }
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

    // One pass over the store: per node measured at, its k-mers with a part (n), those hit (u), once (f1)
    // and twice (f2); then the estimate for every node with hits.
    private void estimateSharedFractions(Map<String, CountsPerTaxid> stats,
                                         Map<SmallTaxTree.SmallTaxIdNode, Counts> counts) {
        // Only the nodes with reads are estimated; per value index, the position of its node measured at
        // if that node is one of them, else -1, so that the pass looks nothing up in a map.
        int[] anchorPosByIndex = new int[store.getNValues()];
        for (int i = 0; i < anchorPosByIndex.length; i++) {
            SmallTaxTree.SmallTaxIdNode node = store.getValueForIndex(i);
            SmallTaxTree.SmallTaxIdNode at = node == null ? null : anchorByPos[node.getPosition()];
            anchorPosByIndex[i] = at != null && counts.containsKey(at) ? at.getPosition() : -1;
        }
        long[][] nufByPos = new long[anchorByPos.length][];
        for (SmallTaxTree.SmallTaxIdNode at : counts.keySet()) {
            nufByPos[at.getPosition()] = new long[4];
        }
        matcher.visitHits((index, pos, counter) -> {
            int at = anchorPosByIndex[index];
            if (at >= 0) {
                int value = positions.get(pos);
                if (value != GDistPositions.NONE && value != GDistPositions.AMBIGUOUS) {
                    long[] v = nufByPos[at];
                    v[0]++;
                    if (counter > 0) {
                        v[1]++;
                        if (counter == 1) {
                            v[2]++;
                        } else if (counter == 2) {
                            v[3]++;
                        }
                    }
                }
            }
        });
        boolean counting = matcher.isCountingHits();
        for (Map.Entry<SmallTaxTree.SmallTaxIdNode, Counts> e : counts.entrySet()) {
            CountsPerTaxid target = stats.get(e.getKey().getTaxId());
            Counts c = e.getValue();
            long[] v = nufByPos[e.getKey().getPosition()];
            long n = v[0];
            long u = v[1];
            if (!(target instanceof GDistCountsPerTaxid) || n == 0 || u == 0 || c.hits == 0) {
                continue;
            }
            double b = SharedFractionEstimator.runLength(c.runSquares, c.hits);
            double[] estimate;
            if (counting) {
                estimate = estimator.chaoInterval(u, v[2], v[3], n, b);
            } else if (u >= c.hits) {
                estimate = new double[] { Double.NaN, Math.min(1, (double) u / n), 1 };
            } else {
                estimate = estimator.endpointInterval(c.hits, u, n, b);
            }
            // The upper bound of the share is the lower bound of the distance, and the other way round.
            double[] distance = { estimator.distance(estimate[0]), estimator.distance(estimate[2]),
                    estimator.distance(estimate[1]) };
            ((GDistCountsPerTaxid) target).setSpeciesEstimate(estimate, distance);
        }
    }

    private static boolean isAtOrBelow(SmallTaxTree.SmallTaxIdNode node, SmallTaxTree.SmallTaxIdNode ancestor) {
        int depth = ancestor.getDepth();
        for (SmallTaxTree.SmallTaxIdNode n = node; n != null && n.getDepth() >= depth; n = n.getParent()) {
            if (n == ancestor) {
                return true;
            }
        }
        return false;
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
        if (estimator != null && matcher != null && !counts.isEmpty()) {
            estimateSharedFractions(stats, counts);
        }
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
