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

    private class PositionReader extends GDistReader {
        private final long[] storeIndex = new long[1];
        private GDistLayout.Place place;
        private long index;

        PositionReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void contigStarted() {
            place = null;
            index = 0;
            if (contigLeaf != null) {
                GDistLayout.Place p = layout.get(accession);
                if (p != null && p.leafPos == contigLeaf.getPosition()) {
                    place = p;
                }
            }
        }

        // Numbers the same k-mers as the first pass, so the position is the contig's offset plus the
        // k-mer's index in the contig.
        @Override
        protected boolean handleStore(long kmer) {
            if (place != null) {
                long position = place.offset + index++;
                SmallTaxTree.SmallTaxIdNode stored = kMerSortedArray.getLong(kmer, storeIndex);
                if (stored != null && stored.getPosition() == place.leafPos) {
                    positions.add(storeIndex[0], GDistPositions.bin(position, place.length, positions.getBins()));
                }
            }
            return false;
        }
    }
}
