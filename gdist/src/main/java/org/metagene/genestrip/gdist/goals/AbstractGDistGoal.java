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

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.finertree.goals.AbstractGenomeStoreGoal;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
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
 * What the passes of gdist over the genomes have in common: for every contig, the data or genome node
 * its k-mers belong to, the node its genome is measured at, and where its accession ends in the
 * header. A contig whose node is neither a data nor a genome node has no such node.
 * <p>
 * Which genome a contig is part of the passes tell themselves, from the header and without making a
 * string of it: on a genome node it is that node; on a data node it is told by the accession, by the
 * rule {@code genomeNodes} and {@code maxGenomesPerTaxid} use: the contigs of a WGS assembly share the
 * letter prefix of their project, a finished replicon stands for itself; where the taxon has one
 * genome only (eukaryotes in the RefSeq release files) it is the taxon.
 *
 * @param <T> the type of result of the pass
 * @param <P> the project type
 */
public abstract class AbstractGDistGoal<T, P extends FTProject> extends AbstractGenomeStoreGoal<T, P> {
    /** The rank the genome distribution is measured at, {@code gd.rank}. */
    protected final Rank rank;
    /**
     * Per node position, the position of the node its k-mers are measured at (see
     * {@link GDistPositions#anchor}), or {@code -1}; held between {@link #prepare()} and
     * {@link #releaseAfterPass()}.
     */
    protected int[] anchorByPos;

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
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    protected AbstractGDistGoal(P project, GoalKey key, ExecutionContext bundle,
                                ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, deps);
        rank = (Rank) project.configValue(GDistConfigKey.GD_RANK);
    }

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
     * @param includeRefSeqFna whether the RefSeq release files are read, whatever the configuration says
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    protected AbstractGDistGoal(P project, GoalKey key, ExecutionContext bundle,
                                ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                boolean includeRefSeqFna, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, includeRefSeqFna, deps);
        rank = (Rank) project.configValue(GDistConfigKey.GD_RANK);
    }

    @Override
    protected void prepare() {
        super.prepare();
        anchorByPos = new int[nodeCount];
        for (int pos = 0; pos < nodeCount; pos++) {
            SmallTaxTree.SmallTaxIdNode at = GDistPositions.anchor(nodeByPos[pos], rank);
            anchorByPos[pos] = at == null ? -1 : at.getPosition();
        }
    }

    @Override
    protected void releaseAfterPass() {
        anchorByPos = null;
        super.releaseAfterPass();
    }

    /**
     * A reader that resolves, at the start of every contig, the contig's data or genome node, the node its
     * genome is measured at and where its accession ends, and leaves what to do with its k-mers to
     * {@link #handleStore}.
     */
    protected abstract class GDistReader extends GenomeStoreReader {
        /** The data or genome node of the current contig, or {@code null} if it has neither. */
        protected SmallTaxTree.SmallTaxIdNode contigLeaf;
        /**
         * Where the accession of the current contig ends in the header line, which is in {@code target}
         * while {@link #contigStarted()} runs; it starts at 1, after the '&gt;'.
         */
        protected int accessionEnd;
        /**
         * The node the current contig's genome is measured at (see {@link GDistPositions#anchor}), or
         * {@code null} if {@link #contigLeaf} is.
         */
        protected SmallTaxTree.SmallTaxIdNode contigAnchor;

        /**
         * Creates the reader.
         *
         * @param contigsPerTaxid the trie counting the contigs per tax id
         */
        protected GDistReader(StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void updateLeafNode() {
            super.updateLeafNode();
            contigLeaf = null;
            contigAnchor = null;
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
                        int anchorPos = anchorByPos[leafNode.getPosition()];
                        contigAnchor = anchorPos < 0 ? null : nodeByPos[anchorPos];
                        accessionEnd = end;
                    }
                }
            }
            contigStarted();
        }

        /**
         * Called at the start of every contig, after {@link #contigLeaf}, {@link #contigAnchor} and
         * {@link #accessionEnd} have been set. The accession is {@code target[1, accessionEnd)}: a reader
         * looks it up there rather than making a string of it, as contigs are counted in millions.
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
