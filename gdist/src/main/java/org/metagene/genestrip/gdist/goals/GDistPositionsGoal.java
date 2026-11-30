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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.store.GDistLayout;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.io.IOException;
import java.util.Map;
import java.util.Set;

/**
 * The second pass of gdist: reads the genomes again and records, for every k-mer of a laid out contig
 * that the store holds at the contig's own data or genome node, the part of the genome it lies in. A
 * k-mer the store holds higher up, shared with other taxa, gets no position: it does not stand for the
 * node.
 *
 * @param <P> the project type
 */
public class GDistPositionsGoal<P extends FTProject> extends AbstractGDistGoal<GDistPositions, P> {
    private final ObjectGoal<GDistLayout, P> layoutGoal;
    private GDistLayout layout;
    private GDistPositions positions;

    @SafeVarargs
    public GDistPositionsGoal(P project, GoalKey key, ExecutionContext bundle,
                              ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                              ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                              ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                              ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                              ObjectGoal<GDistLayout, P> layoutGoal, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, Goal.append(deps, layoutGoal));
        this.layoutGoal = layoutGoal;
    }

    @Override
    protected void doMakeThis() {
        try {
            layout = layoutGoal.get();
            prepare();
            positions = new GDistPositions(intConfigValue(GDistConfigKey.GD_BINS), kMerSortedArray.getEntries());
            readFastas();
            afterPass();
            set(positions);
            if (getLogger().isInfoEnabled()) {
                long[] counts = positions.count();
                getLogger().info("k-mers with a part of their genome: " + counts[0] + ", ambiguous: " + counts[1]
                        + ", of " + positions.getEntries() + " stored k-mers, in " + positions.getBins() + " parts");
            }
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            layout = null;
            positions = null;
            releaseAfterPass();
        }
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new PositionReader(contigsPerTaxid);
    }

    // The batch carries the contig's leaf and the k-mer's part together as its int payload.
    private static final int BIN_BITS = 8;
    private static final int BIN_MASK = (1 << BIN_BITS) - 1;
    private static final int BATCH_SIZE = 128;

    private class PositionReader extends GDistReader
            implements RadixKMerStore.BatchPositionConsumer<SmallTaxTree.SmallTaxIdNode> {
        private final long[] storeIndex = new long[1];
        /**
         * Buffers for the batched store lookup, or {@code null} for a store without one. The lookup is
         * memory-latency bound, and a batch lets many of its cache misses overlap.
         */
        private final RadixKMerStore.BatchBuffers batch;
        private final int k = intConfigValue(GSConfigKey.KMER_SIZE);
        private GDistLayout.Place place;

        PositionReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
            // The leaf's position must fit beside the part in the payload.
            batch = kMerSortedArray instanceof RadixKMerStore && nodeCount < (1 << (31 - BIN_BITS))
                    ? new RadixKMerStore.BatchBuffers(BATCH_SIZE) : null;
        }

        @Override
        protected void contigStarted() {
            place = null;
            if (contigLeaf != null) {
                GDistLayout.Place p = layout.get(accession);
                if (p != null && p.leafPos == contigLeaf.getPosition()) {
                    place = p;
                }
            }
            if (place == null) {
                // Not in a genome that defines positions - for a data node, all but its reference or
                // longest genome: no k-mers to form.
                skipContig();
            }
        }

        // The position is the contig's offset plus the base the k-mer starts at: the reader has counted
        // the bases up to the k-mer's last one. Always false: whether a k-mer is counted feeds no limit
        // here.
        @Override
        protected boolean handleStore(long kmer) {
            if (place != null) {
                int bin = GDistPositions.bin(place.offset + bpsInContig - k, place.length, positions.getBins());
                if (batch != null) {
                    if (batch.add(kmer, (place.leafPos << BIN_BITS) | bin)) {
                        flushBatch();
                    }
                } else {
                    SmallTaxTree.SmallTaxIdNode stored = kMerSortedArray.getLong(kmer, storeIndex);
                    if (stored != null && stored.getPosition() == place.leafPos) {
                        positions.add(storeIndex[0], bin);
                    }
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

        // A k-mer of the batch the store holds: recorded if it is stored at the leaf of its contig.
        @Override
        public void accept(long kmer, int payload, SmallTaxTree.SmallTaxIdNode stored, long position) {
            if (stored.getPosition() == (payload >>> BIN_BITS)) {
                positions.add(position, payload & BIN_MASK);
            }
        }

        // The k-mers still in the last, partial batch.
        @Override
        protected void afterPass() {
            flushBatch();
        }
    }
}
