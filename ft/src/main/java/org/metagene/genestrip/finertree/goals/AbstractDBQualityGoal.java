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

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;

import java.io.File;
import java.util.*;

/**
 * What the two database-quality goals have in common: reading the genomic fasta files back against
 * the database (see {@link AbstractGenomeStoreGoal}) and looking every *k*-mer up in it. Every *k*-mer the
 * database also holds forms a (*k*-mer, leaf) pair.
 * <p>
 * What becomes of a pair is left to {@link MyFastaReader#count}, and that is where the two goals part:
 * {@link DBQualitySizeGoal} sketches the pairs to find out how many distinct ones there are, and
 * {@link DBQualityCountsGoal} deduplicates them through a filter of that size and tallies them.
 *
 * @param <T> the type of result the concrete goal produces
 * @param <P> the concrete FT project type
 */
public abstract class AbstractDBQualityGoal<T, P extends FTProject> extends AbstractGenomeStoreGoal<T, P> {
    /**
     * Number of k-mers a reader buffers before looking them up in one batch. Sized to keep enough
     * independent cache-missing lookups in flight for the memory-level parallelism to pay, without the
     * per-batch bookkeeping outweighing it - the same value {@code AbstractKMerIndexGoal} uses.
     */
    protected static final int BATCH_SIZE = 128;

    /**
     * Creates the goal, depending on the accession map and the loaded database in addition to the
     * standard fasta-reader dependencies.
     *
     * @param project          the FT project
     * @param key              the goal key
     * @param bundle           the execution context used to run the fasta readers
     * @param categoriesGoal   the goal providing the RefSeq categories to read
     * @param taxNodesGoal     the goal providing the tax nodes to be included
     * @param fnaFilesGoal     the goal providing the downloaded genomic fasta files
     * @param additionalGoal   the goal providing additional fasta files mapped to tax nodes
     * @param accessionMapGoal the goal providing the accession-to-tax-node map
     * @param storeGoal        the goal providing the loaded database
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    protected AbstractDBQualityGoal(P project, GoalKey key, ExecutionContext bundle, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                    ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
                                    RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                    ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                    ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                    Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, deps);
    }

    /**
     * Creates the reader of this pass, which is the one thing the two goals do not share.
     *
     * @param contigsPerTaxid the trie counting contigs per tax id
     * @return the reader, configured from the project
     */
    @Override
    protected abstract MyFastaReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid);

    /**
     * Returns the readers of the pass under way.
     *
     * @return the readers, all of them created by {@link #newReader}
     */
    @SuppressWarnings("unchecked")
    protected List<MyFastaReader> getReaders() {
        return (List<MyFastaReader>) (List<?>) readers;
    }

    /**
     * Fasta reader that, for each *k*-mer read from a genome, resolves the leaf tax node of the record
     * it was read in and checks whether the database holds the *k*-mer at all. Every *k*-mer it does
     * hold is handed to {@link #count}, which each goal answers for itself.
     */
    /**
     * Prepares the pass and, with {@code ft.dbQualityByGenomeNode}, makes sure the tree has the genome
     * nodes the pass then resolves every contig to: without them nothing would be resolved and every
     * count would come out nought, which is a failure worth stopping for rather than reporting as a
     * measurement.
     */
    @Override
    protected void prepare() {
        super.prepare();
        if (booleanConfigValue(FTConfigKey.DB_QUALITY_BY_GENOME_NODE)) {
            if (!booleanConfigValue(GSConfigKey.GENOME_NODES)) {
                throw new IllegalStateException("'" + FTConfigKey.DB_QUALITY_BY_GENOME_NODE.getName()
                        + "' resolves every contig to its genome node and therefore needs genome nodes,"
                        + " but 'genomeNodes' is off.");
            }
            int genomes = 0;
            for (SmallTaxTree.SmallTaxIdNode node : tree) {
                if (node.getRankOrdinal() == Rank.GENOME.ordinal()) {
                    genomes++;
                }
            }
            if (genomes == 0) {
                throw new IllegalStateException("'" + FTConfigKey.DB_QUALITY_BY_GENOME_NODE.getName()
                        + "' resolves every contig to its genome node, but the tree of the database holds no"
                        + " node of rank " + Rank.GENOME + " at all, so nothing would be resolved and every"
                        + " count would come out nought.");
            }
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Resolving every contig to one of the " + genomes + " genome nodes of the"
                        + " tree, by its key from the root, as '"
                        + FTConfigKey.DB_QUALITY_BY_GENOME_NODE.getName() + "' asks for.");
            }
        }
    }

    protected abstract class MyFastaReader extends GenomeStoreReader
            implements RadixKMerStore.BatchValueConsumer<SmallTaxTree.SmallTaxIdNode> {
        /** Number of (k-mer, leaf node) pairs this reader formed. */
        protected long entries;

        /**
         * Returns whether a contig is resolved to its genome node from the root of the tree, which
         * {@code ft.dbQualityByGenomeNode} says: the way to measure a tree that does not hold the taxa of
         * the reference collection.
         *
         * @return whether it is
         */
        @Override
        protected boolean isGenomeNodeFromRoot() {
            return booleanConfigValue(FTConfigKey.DB_QUALITY_BY_GENOME_NODE);
        }

        /**
         * Buffers for the batched store lookup, or {@code null} when it cannot be used. The store
         * lookup is memory-latency bound, and a batch lets many of its cache misses overlap - see
         * {@link RadixKMerStore#getBatch}.
         */
        private final RadixKMerStore.BatchBuffers batch;

        /**
         * Creates the reader, reading everything but the contigs from the goal's configuration.
         *
         * @param contigsPerTaxid the trie counting contigs per tax id
         */
        protected MyFastaReader(StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
            // Batched only while no per-taxon limit binds. A batched k-mer is counted after
            // handleStore() has already returned, so the return value can no longer say whether it
            // was, and that value feeds kmersInContig - which endContig() adds to the per-taxon
            // counters that maxGenomesPerTaxid is enforced from. At the default it does not bind and
            // nothing reads those counters back; with it set, the one-at-a-time path keeps the
            // accounting exact.
            boolean unlimited = intConfigValue(GSConfigKey.MAX_GENOMES_PER_TAXID) == Integer.MAX_VALUE;
            batch = (kMerSortedArray instanceof RadixKMerStore && unlimited)
                    ? new RadixKMerStore.BatchBuffers(BATCH_SIZE) : null;
        }

        /**
         * Looks the buffered k-mers up in one batch and hands those the database holds to
         * {@link #count}. Called when the buffer fills and, for the trailing ones, after all fastas
         * have been read.
         */
        protected void flushBatch() {
            if (batch != null && !batch.isEmpty()) {
                ((RadixKMerStore<SmallTaxTree.SmallTaxIdNode>) kMerSortedArray).getBatch(batch, this);
            }
        }

        /**
         * Flushes the last, partial batch.
         */
        @Override
        protected void afterPass() {
            flushBatch();
        }

        /**
         * Looks the current *k*-mer up in the database and, if it holds it, forms the pair with the
         * leaf of the contig being read and hands it to {@link #count}. A *k*-mer read in a contig
         * that resolved to no leaf, or one the database does not hold, forms no pair.
         *
         * @param kmer the *k*-mer just read
         * @return what {@link #count} answered, or {@code false} where no pair was formed -- including
         * the batched case, where the pair is only formed once the batch comes back
         */
        @Override
        protected boolean handleStore(long kmer) {
            if (cachedLeafPos < 0) {
                return false;
            }
            if (batch != null) {
                // The leaf is only known while reading, so its position travels with the k-mer as the
                // batch's payload and the counting happens in accept() once the whole batch has been
                // looked up. Whether this k-mer will be counted is not known yet, hence false.
                if (batch.add(kmer, cachedLeafPos)) {
                    flushBatch();
                }
                return false;
            }
            SmallTaxTree.SmallTaxIdNode storedNode = kMerSortedArray.getLong(kmer, null);
            // There may be no corresponding node in the database:
            if (storedNode == null) {
                return false;
            }
            return count(kmer, cachedLeafPos, storedNode);
        }

        /**
         * Takes one k-mer of a flushed batch, which by construction the database holds - so the
         * {@code null} check of the unbatched path is implicit here - and hands it to {@link #count}.
         *
         * @param kmer       the k-mer that was looked up
         * @param leafPos    the position of the leaf it was read in, as buffered with it
         * @param storedNode the node the database stores it at
         */
        @Override
        public void accept(long kmer, int leafPos, SmallTaxTree.SmallTaxIdNode storedNode) {
            count(kmer, leafPos, storedNode);
        }

        /**
         * Takes one (k-mer, leaf) pair, the k-mer being one the database holds.
         *
         * @param kmer       the k-mer
         * @param leafPos    the position of the leaf it was read in
         * @param storedNode the node the database stores it at
         * @return whether the pair was new, i.e. whether it was counted
         */
        protected abstract boolean count(long kmer, int leafPos, SmallTaxTree.SmallTaxIdNode storedNode);
    }


    /**
     * Sums the per-tax-id stored k-mer counts along the path from a node up to the root.
     *
     * @param node  the node to start from
     * @param stats the per-tax-id stored k-mer counts keyed by tax id
     * @return the sum of the per-tax-id stored *k*-mer counts from {@code stats} along the path from
     * {@code node} up to the root
     */
    protected long getPathSum(SmallTaxTree.SmallTaxIdNode node, Object2LongMap stats) {
        long res = 0L;
        for (; node != null; node = node.getParent()) {
            res += stats.getOrDefault(node.getTaxId(), 0L);
        }
        return res;
    }
}
