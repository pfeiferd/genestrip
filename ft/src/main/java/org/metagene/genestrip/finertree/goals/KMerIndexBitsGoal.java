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

import java.io.File;
import java.io.IOException;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.finertree.index.KMerIndexBits;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * Makes the k-mer index of FT as {@link KMerIndexBits}: the genomes are read as for the Bloom filter of
 * {@link KMerIndexBloomGoal}, and for each k-mer at a node being refined the bit of the child the genome
 * is below, or of the genomes elsewhere, is set. Exact; made in memory and not stored.
 *
 * @param <P> the project type
 */
public class KMerIndexBitsGoal<P extends FTProject> extends AbstractKMerIndexGoal<KMerIndexBits, P> {
    // Per value index: the width of the bit field, the number of children plus one at a refined node.
    private int[] width;
    // Per store index of a child of a refined node: its index among the children.
    private int[] slot;
    private KMerIndexBits bits;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context
     * @param categoriesGoal   the goal of the categories
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param taxTreeGoal      the goal of the taxonomy
     * @param fnaFilesGoal     the goal of the RefSeq files
     * @param additionalGoal   the goal of the additional fasta files
     * @param accessionMapGoal the goal of the accession map
     * @param storeGoal        the goal of the database FT refines
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public KMerIndexBitsGoal(P project, GoalKey key, ExecutionContext bundle,
                             ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                             ObjectGoal<TaxNodeSelection, P> taxNodesGoal, ObjectGoal<TaxTree, P> taxTreeGoal,
                             RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                             ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                             ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                             Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, storeGoal, deps);
    }

    @Override
    protected void doMakeThis() {
        try {
            prepare();
            int n = kmerStore.getNValues();
            width = new int[n];
            int maxStoreIndex = 0;
            for (int i = 0; i < n; i++) {
                SmallTaxIdNode node = kmerStore.getValueForIndex(i);
                if (node != null && FTConfigKey.RefinementPosition.getMatchingNodeFor(node, refinementIntervals) != null
                        && node.getSubNodes() != null && node.getSubNodes().length > 0) {
                    width[i] = node.getSubNodes().length + 1;
                    for (SmallTaxIdNode c : node.getSubNodes()) {
                        maxStoreIndex = Math.max(maxStoreIndex, c.storeIndex);
                    }
                }
            }
            slot = new int[maxStoreIndex + 1];
            for (int i = 0; i < n; i++) {
                if (width[i] > 0) {
                    SmallTaxIdNode[] children = kmerStore.getValueForIndex(i).getSubNodes();
                    for (int k = 0; k < children.length; k++) {
                        if (children[k].storeIndex >= 0) {
                            slot[children[k].storeIndex] = k;
                        }
                    }
                }
            }
            bits = new KMerIndexBits(kmerStore, width);
            if (getLogger().isInfoEnabled()) {
                getLogger().info("K-mer index bits: " + bits.getRefined() + " k-mers at refined nodes of "
                        + bits.getPositions() + " positions, " + bits.getFieldBits() + " bits in their fields ("
                        + String.format("%.1f", (double) bits.getFieldBits() / Math.max(1, bits.getRefined()))
                        + " per k-mer), " + (bits.getBytes() / 1024 / 1024) + " MB in all.");
            }
            readFastas();
            long entries = 0;
            for (MyFastaReader reader : readers) {
                entries += reader.getEntries();
            }
            bits.endFill();
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Bits set: " + entries);
            }
            set(bits);
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            width = null;
            slot = null;
            bits = null;
            releaseAfterPass();
        }
    }

    @Override
    protected boolean usesPositions() {
        return true;
    }

    @Override
    protected boolean recordAt(long kmer, long pos, SmallTaxIdNode storedNode, int childIndex) {
        int w = width[storedNode.storeIndex];
        if (w == 0) {
            return false;
        }
        return bits.set(pos, childIndex == OTHER_VALUE ? w - 1 : slot[childIndex]);
    }

    @Override
    protected boolean record(long hash) {
        throw new UnsupportedOperationException("The bits are recorded by position.");
    }
}
