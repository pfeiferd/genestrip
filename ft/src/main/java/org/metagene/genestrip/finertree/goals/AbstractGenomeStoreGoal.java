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

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.finertree.refseq.AbstractUpdateFastaReader;
import org.metagene.genestrip.goals.refseq.FastaReaderGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AbstractStoreFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;

import java.io.File;
import java.util.*;

/**
 * Reads the genomic fasta files of a database back against the database: resolves each record to the
 * leaf tax node the fill filed it at, a data or genome node, and leaves what to do with its *k*-mers to
 * the reader of the concrete goal. The database-quality goals and the goals of gdist build on it.
 *
 * @param <T> the type of result the concrete goal produces
 * @param <P> the concrete FT project type
 */
public abstract class AbstractGenomeStoreGoal<T, P extends FTProject> extends FastaReaderGoal<T, P> implements Goal.LogHeapInfo {
    /** Supplies the accession-to-tax-node map, or is left unasked where no RefSeq release is read. */
    protected final ObjectGoal<AccessionMap, P> accessionMapGoal;
    /** Supplies the database whose k-mers the genomes are compared against. */
    protected final ObjectGoal<Database, P> storeGoal;

    /** The database's taxonomy, held between {@link #prepare()} and {@link #releaseAfterPass()}. */
    protected SmallTaxTree tree;
    /** The database's k-mer store, held for the same stretch. */
    protected KMerStore<SmallTaxTree.SmallTaxIdNode> kMerSortedArray;
    /** The readers of the pass under way, one per thread, collected as they are created. */
    protected List<GenomeStoreReader> readers;
    /**
     * The tree's nodes by dense position.
     * <p>
     * The reading path addresses a node by its position and never by its tax id: the tally map of
     * {@link DBQualityCountsGoal} is keyed by a String, and looking a tally up in it twice per
     * (k-mer, data taxon) pair hashed a string a few billion times per run. {@link SmallTaxTree}
     * numbers its nodes densely for exactly this (see {@link SmallTaxTree#getNodeCount()}), so an
     * array does the same job with an indexed read.
     */
    protected SmallTaxTree.SmallTaxIdNode[] nodeByPos;
    /** Whether the node at that position is a leaf in the sense of {@link SmallTaxTree.SmallTaxIdNode#isLeaf}. */
    protected boolean[] leafByPos;
    /** The number of node positions, i.e. the length of {@link #nodeByPos} and {@link #leafByPos}. */
    protected int nodeCount;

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
    protected AbstractGenomeStoreGoal(P project, GoalKey key, ExecutionContext bundle, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                    ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
                                    RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                    ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                    ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                    Goal<P>... deps) {
        this(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, project.booleanConfigValue(GSConfigKey.REF_SEQ_DB), deps);
    }

    /**
     * Creates the goal as {@link #AbstractGenomeStoreGoal(FTProject, GoalKey, ExecutionContext, ObjectGoal,
     * ObjectGoal, RefSeqFnaFilesDownloadGoal, ObjectGoal, ObjectGoal, ObjectGoal, Goal[])} does, but saying
     * whether the RefSeq release is read rather than following {@code refseq.filldb}: a pass that has to
     * read what the update read reads it always.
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
     * @param includeRefSeqFna whether the RefSeq release is read
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    protected AbstractGenomeStoreGoal(P project, GoalKey key, ExecutionContext bundle, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                    ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
                                    RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                                    ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                                    ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                                    boolean includeRefSeqFna, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, includeRefSeqFna,
                Goal.append(deps, accessionMapGoal, storeGoal));
        this.storeGoal = storeGoal;
        this.accessionMapGoal = accessionMapGoal;
    }

    /**
     * Loads the database and works out, for every node of its tree, its dense position and whether it
     * is a leaf. Every goal needs exactly this before it can read a single base.
     */
    protected void prepare() {
        GSProject project = getProject();
        // What a leaf is has to agree between the fill and this measure, and what secures that
        // agreement is an artificial node the fill gives to *every* taxon it files a genome at.
        // Then no taxonomy node holds a genome's k-mers, a node without children is exactly a node
        // the fill filed a genome at, and isLeaf() is one test that needs to know nothing about
        // ranks.
        //
        // `dataNodes' and `genomeNodes' both do that, and either will serve. ReworkingStoreFastaReader
        // .reworkNode() fires the DATA branch for any node not already of DATA rank, and the GENOME
        // branch for any node not already of GENOME rank, so with either on a taxon receiving a
        // contig always ends up with a child. `fileNodes' and `idNodes' do not qualify on their own:
        // a file node is created only where a file is in hand, and both are optional refinements
        // *below* whichever of the two above is in force.
        //
        // Requiring one of them is not what used to shut this goal out of a database refined below
        // the species -- that was the second half of the old guard, which REJECTED `fileNodes' while
        // only a DATA node could be recognised as a leaf. Both halves went at once; only the first
        // is coming back, now widened. `fileNodes' and `idNodes' stay free, and the `cdiff' project
        // of ft-db-exp2, which needs file nodes because the taxonomy supplies no children below the
        // species, has data nodes on as every project here does.
        if (!project.booleanConfigValue(GSConfigKey.DATA_NODES)
                && !project.booleanConfigValue(GSConfigKey.GENOME_NODES)) {
            throw new IllegalStateException(
                    "This goal requires data nodes (dataNodes=true) or genome nodes (genomeNodes=true)");
        }

        tree = storeGoal.get().getTaxTree();
        nodeCount = tree.getNodeCount();
        nodeByPos = new SmallTaxTree.SmallTaxIdNode[nodeCount];
        leafByPos = new boolean[nodeCount];
        for (SmallTaxTree.SmallTaxIdNode node : tree) {
            int pos = node.getPosition();
            nodeByPos[pos] = node;
            leafByPos[pos] = node.isLeaf();
        }
        kMerSortedArray = storeGoal.get().convertKMerStore();
        readers = new ArrayList<>();
    }

    /**
     * Releases what {@link #prepare()} loaded. Every goal calls this from its own finally block, so
     * that an aborted pass leaves no database behind. What a pass allocated for itself -- a filter, a
     * sketch -- it releases itself, in the same block.
     */
    protected void releaseAfterPass() {
        tree = null;
        kMerSortedArray = null;
        readers = null;
        nodeByPos = null;
        leafByPos = null;
    }

    /**
     * Creates the reader of the pass and registers it, so that it can be finished off once the pass is
     * done (see {@link GenomeStoreReader#afterPass()}).
     *
     * @param contigsPerTaxid the trie counting contigs per tax id
     * @return the fasta reader to use for reading the genomic fasta files
     */
    @Override
    protected AbstractStoreFastaReader createFastaReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        GenomeStoreReader reader = newReader(contigsPerTaxid);
        readers.add(reader);
        return reader;
    }

    /**
     * Creates the reader of this pass.
     *
     * @param contigsPerTaxid the trie counting contigs per tax id
     * @return the reader, configured from the project
     */
    protected abstract GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid);

    /**
     * Fasta reader that resolves, for each record, the leaf tax node of the database it was filed at.
     * What to do with the record's *k*-mers is left to {@link #handleStore} of the concrete reader.
     */
    protected abstract class GenomeStoreReader extends AbstractUpdateFastaReader {
        /** The current contig's leaf and its position, resolved once per contig rather than per k-mer. */
        private SmallTaxTree.SmallTaxIdNode cachedLeaf;
        /** The dense position of the current contig's leaf, or {@code -1} if it has none the store knows. */
        protected int cachedLeafPos = -1;

        /**
         * Creates the reader, reading everything but the contigs from the goal's configuration.
         *
         * @param contigsPerTaxid the trie counting contigs per tax id
         */
        protected GenomeStoreReader(StringLong2DigitTrie contigsPerTaxid) {
            super(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES), taxNodesGoal.get().getSelected(),
                    isIncludeRefSeqFna() ? accessionMapGoal.get() : null,
                    intConfigValue(GSConfigKey.KMER_SIZE),
                    intConfigValue(GSConfigKey.MAX_DUST),
                    intConfigValue(GSConfigKey.KMER_SAMPLING),
                    isAssemblyAccessionsOnly(),
                    contigsPerTaxid,
                    booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES),
                    booleanConfigValue(GSConfigKey.ID_NODES),
                    booleanConfigValue(GSConfigKey.GENOME_NODES),
                    booleanConfigValue(GSConfigKey.FILE_NODES),
                    booleanConfigValue(GSConfigKey.DATA_NODES));
        }

        /**
         * Called for every reader, single-threaded, once all fastas of the pass have been read. Does
         * nothing by default.
         */
        protected void afterPass() {
        }

        /**
         * Resolves the contig's leaf as usual and caches its position, so that the reading path costs
         * a field read per k-mer instead of a lookup. The leaf changes per contig; the k-mers of a
         * contig are legion.
         */
        @Override
        protected void updateLeafNode() {
            super.updateLeafNode();
            if (leafNode != cachedLeaf) {
                cachedLeaf = leafNode;
                cachedLeafPos = -1;
                if (leafNode != null) {
                    if (leafNode.storeIndex < 0) {
                        // A leaf the store knows no value for. Database.initStoreIndex() gives every
                        // node of the tree one, so this says the tree and the store have come apart -
                        // worth a word, and once per contig rather than once per k-mer.
                        if (getLogger().isWarnEnabled()) {
                            getLogger().warn("No kmer-index for taxid " + leafNode.getTaxId() + " found.");
                        }
                    } else {
                        cachedLeafPos = leafNode.getPosition();
                    }
                }
            }
        }

        /**
         * Returns the taxonomy tree of the loaded database.
         *
         * @return the taxonomy tree
         */
        @Override
        protected SmallTaxTree getTree() {
            return tree;
        }
    }

    /**
     * Returns whether the readers drop contigs that are not genomic accessions ({@code NG_},
     * {@code NT_}, {@code NW_}). By default as the fill did; a pass that has to read what the update
     * read takes the update's setting instead.
     *
     * @return whether only genomic accessions are read
     */
    protected boolean isAssemblyAccessionsOnly() {
        return booleanConfigValue(GSConfigKey.ASSEMBLY_ACCESSIONS_ONLY);
    }

    /**
     * Calls {@link GenomeStoreReader#afterPass()} for every reader of the pass, single-threaded.
     */
    protected void afterPass() {
        for (GenomeStoreReader reader : readers) {
            reader.afterPass();
        }
    }
}
