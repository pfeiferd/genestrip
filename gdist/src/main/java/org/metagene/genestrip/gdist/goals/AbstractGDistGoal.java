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
import org.metagene.genestrip.finertree.goals.AbstractGenomeStoreGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.ByteArrayUtil;

import java.io.File;
import java.util.Map;
import java.util.Set;

/**
 * What the two passes of gdist over the genomes have in common: for every contig, the data or genome
 * node its k-mers belong to, its accession and the genome it is part of. A contig whose node is
 * neither a data nor a genome node is passed over.
 * <p>
 * The genome of a contig on a genome node is that node. On a data node it is told by the accession,
 * by the rule {@code genomeNodes} and {@code maxGenomesPerTaxid} use: the contigs of a WGS assembly
 * share the letter prefix of their project, a finished replicon stands for itself; where the taxon
 * has one genome only (eukaryotes in the RefSeq release files) it is the taxon.
 *
 * @param <T> the type of result of the pass
 * @param <P> the project type
 */
public abstract class AbstractGDistGoal<T, P extends FTProject> extends AbstractGenomeStoreGoal<T, P> {
    @SafeVarargs
    protected AbstractGDistGoal(P project, GoalKey key, ExecutionContext bundle,
                                ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, deps);
    }

    /**
     * A reader that resolves, at the start of every contig, the contig's data or genome node, its
     * accession and its genome, and leaves what to do with its k-mers to {@link #handleStore}.
     */
    protected abstract class GDistReader extends GenomeStoreReader {
        /** The data or genome node of the current contig, or {@code null} if it has neither. */
        protected SmallTaxTree.SmallTaxIdNode contigLeaf;
        /** The accession of the current contig. */
        protected String accession;
        /**
         * Where {@link #accession} ends in the header line, which is in {@code target} while
         * {@link #contigStarted()} runs; it starts at 1, after the '&gt;'.
         */
        protected int accessionEnd;
        /** The key of the current contig's genome, unique within its data node. */
        protected String genomeKey;

        protected GDistReader(StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void updateLeafNode() {
            super.updateLeafNode();
            contigLeaf = null;
            if (includeContig && leafNode != null) {
                int rank = leafNode.getRankOrdinal();
                if (rank == Rank.DATA.ordinal() || rank == Rank.GENOME.ordinal()) {
                    int end = ByteArrayUtil.indexOf(target, 0, size, ' ');
                    if (end < 0) {
                        end = size;
                        while (end > 1 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                            end--;
                        }
                    }
                    if (end > 1) {
                        contigLeaf = leafNode;
                        accession = new String(target, 1, end - 1);
                        accessionEnd = end;
                        if (rank == Rank.GENOME.ordinal()) {
                            // The node is the genome.
                            genomeKey = "";
                        } else if (isOneGenomePerTaxon()) {
                            genomeKey = node.getTaxId();
                        } else {
                            genomeKey = new String(target, 1, GenomeKeyTrie.genomeKeyLength(target, 1, end));
                        }
                    }
                }
            }
            contigStarted();
        }

        /**
         * Called at the start of every contig, after {@link #contigLeaf}, {@link #accession} and
         * {@link #genomeKey} have been set.
         */
        protected abstract void contigStarted();

        /**
         * Skips the rest of the current contig: its bases are read but no k-mers formed. Which genomes
         * are admitted is decided before, at the contig's header, so this changes nothing there.
         */
        protected final void skipContig() {
            includeContig = false;
        }

        @Override
        protected abstract boolean handleStore(long kmer);
    }
}
