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
package org.metagene.genestrip.finertree;

import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.goals.IsolatesSplitGoal;
import org.metagene.genestrip.finertree.goals.IsolateFiltersGoal;
import org.metagene.genestrip.finertree.goals.KMerIndexBitsGoal;
import org.metagene.genestrip.finertree.goals.LoadKMerIndexBitsGoal;
import org.metagene.genestrip.finertree.goals.StoreKMerIndexBitsGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.goals.LoadDBGoal;
import org.metagene.genestrip.goals.refseq.ExtractRefSeqCSVGoal;
import org.metagene.genestrip.finertree.goals.IsolatesExtractGoal;
import org.metagene.genestrip.finertree.goals.*;
import org.metagene.genestrip.goals.*;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.goals.refseq.SVGTaxTreeGoal;
import org.metagene.genestrip.goals.refseq.StoreDBGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;

import java.io.File;
import java.io.IOException;
import java.util.*;

/**
 * {@link GSMaker} for the finer-tree (FT) extension. Builds the standard Genestrip goal graph and adds
 * the FT-specific setup and database-quality goals.
 *
 * @param <P> the concrete FT project type
 */
public class FinerTreeMaker<P extends FTProject> extends GSMaker<P> {
    private boolean useFTDBForAPI;

    /**
     * Creates a finer-tree maker for the given project.
     *
     * @param project the project the goals are built for
     */
    public FinerTreeMaker(P project) {
        super(project);
        setUseFTDBForAPI(false);
    }

    /**
     * Sets whether the FT database should be used for API access.
     *
     * @param useFTDBForAPI whether the FT database is used for API access
     */
    public void setUseFTDBForAPI(boolean useFTDBForAPI) {
        this.useFTDBForAPI = useFTDBForAPI;
    }

    /**
     * Returns whether the FT database is used for API access.
     *
     * @return whether the FT database is used for API access
     */
    public boolean isUseFTDBForAPI() {
        return useFTDBForAPI;
    }

    /**
     * Registers the standard Genestrip goals and additionally the FT setup goal and the
     * database-quality counting and CSV goals.
     */
    @Override
    protected void createGoals() {
        super.createGoals();

        P project = getProject();

        List<File> projectDirs = Arrays.asList(project.getTeXDir());
        Goal<P> projectSetupGoal = new FileListGoal<P>(project, FTGoalKey.FTSETUP, projectDirs,
                getGoal(GSGoalKey.SETUP)) {
            @Override
            protected void makeFile(File file) throws IOException {
                file.mkdir();
            }

            @Override
            public boolean isAllowTransitiveClean() {
                return false;
            }
        };
        registerGoal(projectSetupGoal);

        ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal = (ObjectGoal<Set<RefSeqCategory>, P>) getGoal(GSGoalKey.CATEGORIES);
        ObjectGoal<TaxNodeSelection, P> taxNodesGoal = (ObjectGoal<TaxNodeSelection, P>) getGoal(GSGoalKey.TAXNODES);
        ObjectGoal<TaxTree, P> taxTreeGoal = (ObjectGoal<TaxTree, P>) getGoal(GSGoalKey.TAXTREE);
        RefSeqFnaFilesDownloadGoal fnaFilesGoal = (RefSeqFnaFilesDownloadGoal) getGoal(GSGoalKey.REFSEQFNA);
        ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal = (ObjectGoal<Map<File, TaxTree.TaxIdNode>, P>) getGoal(GSGoalKey.ADD_FASTAS);
        ObjectGoal<AccessionMap, P> accessionMapGoal = (ObjectGoal<AccessionMap, P>) getGoal(GSGoalKey.ACCMAP);
        ObjectGoal<Database, P> storeGoal = (ObjectGoal<Database, P>) getGoal(GSGoalKey.LOAD_DB);
        // The goals of ft.isolatesSplit are always there; with it off they pass the database on unchanged.
        storeGoal = createIsolatesSplitGoals(storeGoal, categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal,
                additionalGoal, accessionMapGoal);
        // The sizing goal is registered like any other but depended upon lazily: being an ObjectGoal it
        // is never made on its own account, only when the bloom goal asks it for its value, which it
        // does exactly when `kmerIndexSizing' calls for the estimate. Configured to the conservative
        // bound, this goal never runs and nothing is read twice.
        KMerIndexSizeGoal<P> indexSizeGoal = new KMerIndexSizeGoal(project, FTGoalKey.KMER_INDEX_SIZE, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, storeGoal);
        registerGoal(indexSizeGoal);

        KMerIndexBloomGoal<P> bloomGoal = new KMerIndexBloomGoal(project, FTGoalKey.KMER_INDEX_BLOOM, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, storeGoal,
                indexSizeGoal);
        registerGoal(bloomGoal);

        StoreKMerIndexGoal<P> storeKMerIndexGoal = new StoreKMerIndexGoal(project, FTGoalKey.STORE_KMER_INDEX, bloomGoal);
        registerGoal(storeKMerIndexGoal);

        LoadKMerIndexGoal<P> loadKMerIndexGoal = new LoadKMerIndexGoal(project, FTGoalKey.LOAD_KMER_INDEX, bloomGoal, storeKMerIndexGoal);
        registerGoal(loadKMerIndexGoal);

        // The alternative of ft.kmerIndexBits: the index in bit vectors, stored and loaded like the filter.
        KMerIndexBitsGoal<P> bitsGoal = new KMerIndexBitsGoal<>(project, FTGoalKey.KMER_INDEX_BITS,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, storeGoal);
        registerGoal(bitsGoal);
        StoreKMerIndexBitsGoal<P> storeBitsGoal = new StoreKMerIndexBitsGoal<>(project,
                FTGoalKey.STORE_KMER_INDEX_BITS, bitsGoal);
        registerGoal(storeBitsGoal);
        LoadKMerIndexBitsGoal<P> loadBitsGoal = new LoadKMerIndexBitsGoal<>(project, FTGoalKey.LOAD_KMER_INDEX_BITS,
                bitsGoal, storeBitsGoal);
        registerGoal(loadBitsGoal);
        ObjectGoal<?, P> indexGoal = project.booleanConfigValue(FTConfigKey.KMER_INDEX_BITS) ? loadBitsGoal
                : loadKMerIndexGoal;

        KMerIntersectCountGoal<P> intersectCountGoal = new KMerIntersectCountGoal(project, FTGoalKey.INTERSECT_COUNT, storeGoal, indexGoal);
        registerGoal(intersectCountGoal);

        KMerIntersectCSVGoal<P> csvGoal = new KMerIntersectCSVGoal(project, FTGoalKey.INTERSECT_CSV, storeGoal, intersectCountGoal);
        registerGoal(csvGoal);

        KMerBranchHistoGoal<P> branchHistoGoal = new KMerBranchHistoGoal(project, FTGoalKey.BRANCH_HISTO, storeGoal, indexGoal);
        registerGoal(branchHistoGoal);

        KMerBranchHistoCSVGoal<P> branchHistoCSVGoal = new KMerBranchHistoCSVGoal(project, FTGoalKey.BRANCH_HISTO_CSV, storeGoal, branchHistoGoal);
        registerGoal(branchHistoCSVGoal);

        KMerBranchHistoRankCSVGoal<P> branchHistoRankCSVGoal = new KMerBranchHistoRankCSVGoal(project, FTGoalKey.BRANCH_HISTO_RANK_CSV, storeGoal, branchHistoGoal);
        registerGoal(branchHistoRankCSVGoal);

        ObjectGoal<Map<SmallTaxTree.SmallTaxIdNode, DendrogramNode>, P> dendrogramGoal = new DendrogramGoal(project, FTGoalKey.DENDROGRAM, intersectCountGoal);
        registerGoal(dendrogramGoal);

        DengrogramLaTeXGoal<P> laTeXGoal = new DengrogramLaTeXGoal(project, FTGoalKey.DENDRO_LATEX, storeGoal, dendrogramGoal, projectSetupGoal);
        registerGoal(laTeXGoal);

        UpdateStoreGoal<P> updateStoreGoal = new UpdateStoreGoal(project, FTGoalKey.UPDATE_STORE_GOAL, storeGoal, dendrogramGoal, indexGoal);
        registerGoal(updateStoreGoal);

        StoreDBGoal<P> storeUpdatedDBGoal = new StoreDBGoal(project, FTGoalKey.FTDB,
                project.getOutputFile(FTGoalKey.FTDB.getName(), P.GSFileType.DB, false), updateStoreGoal);
        registerGoal(storeUpdatedDBGoal);

        LoadDBGoal<P> loadFTDBGoal = new LoadDBGoal(project, FTGoalKey.LOAD_FTDB, updateStoreGoal, storeUpdatedDBGoal);
        registerGoal(loadFTDBGoal);

        FTDBInfoGoal infoGoal = new FTDBInfoGoal(project, FTGoalKey.FTDBINFO, loadFTDBGoal);
        registerGoal(infoGoal);

        FileGoal<P> allInOneLaTeXGoal = new AllInOneLaTeXGoal(project, FTGoalKey.ALLINONE_LATEX, laTeXGoal, projectSetupGoal);
        registerGoal(allInOneLaTeXGoal);

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = (ObjectGoal<Map<String, StreamingResourceStream>, P>) getGoal(GSGoalKey.FASTQ_MAP_TRANSFORM);

        // ftmatchres matches only the keys whose CSV file of ftmatch is missing, and downloads only their files.
        ObjectGoal<Map<String, StreamingResourceStream>, P> ftmatchMapGoal = createMissingMatchesFastqMapGoal(FTGoalKey.FTMATCHMAP, FTGoalKey.FTMATCH);
        ObjectGoal<Map<String, MatchingResult>, P> ftmatchResGoal = new MatchResultGoal(getProject(), FTGoalKey.FTMATCHRES, false, ftmatchMapGoal, loadFTDBGoal,
                getExecutionContext(getProject()), projectSetupGoal, createMissingMatchesDownloadsGoal(ftmatchMapGoal));
        registerGoal(ftmatchResGoal);

        Goal<P> ftmatchGoal = new MatchGoal(project, FTGoalKey.FTMATCH, fastqMapTransfGoal, ftmatchResGoal, projectSetupGoal);
        registerGoal(ftmatchGoal);

        ObjectGoal<Set<SmallTaxTree.SmallTaxIdNode>, P> db2fastqTaxNodesGoal = (ObjectGoal<Set<SmallTaxTree.SmallTaxIdNode>, P>) getGoal(GSGoalKey.DB2FASTQ_TAXIDS);
        Goal<P> db2fastqGoal = new DB2FastqGoal(project, FTGoalKey.FTDB2FASTQ, db2fastqTaxNodesGoal, loadFTDBGoal, projectSetupGoal);
        registerGoal(db2fastqGoal);

        SVGTaxTreeGoal<P> svgTaxTreeGoal = new SVGTaxTreeGoal<P>(project, FTGoalKey.FT_SVG_TAX_TREE, loadFTDBGoal, projectSetupGoal);
        registerGoal(svgTaxTreeGoal);

        ObjectGoal<Long, P> ftQualitySizeGoal = new DBQualitySizeGoal<>(project, FTGoalKey.FT_QUALITY_SIZE, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, loadFTDBGoal, taxTreeGoal);
        registerGoal(ftQualitySizeGoal);

        ObjectGoal<Map<String, DBQualityCountsGoal.Counts>, P> ftKmersPerTaxGoal = new DBQualityCountsGoal<>(project, FTGoalKey.FT_QUALITY_COUNTS, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, loadFTDBGoal, ftQualitySizeGoal, taxTreeGoal /* taxTreeGoal is only REQUIRED so that the tree is not dropped too early! */);
        registerGoal(ftKmersPerTaxGoal);

        Goal<P> ftQualityGoal = new DBQualityCSVGoal<>(project, FTGoalKey.FT_QUALITY, loadFTDBGoal, ftKmersPerTaxGoal);
        registerGoal(ftQualityGoal);

        ObjectGoal<Long, P> dbQualitySizeGoal = new DBQualitySizeGoal<>(project, FTGoalKey.DB_QUALITY_SIZE, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, storeGoal, taxTreeGoal);
        registerGoal(dbQualitySizeGoal);

        ObjectGoal<Map<String, DBQualityCountsGoal.Counts>, P> kmersPerTaxGoal = new DBQualityCountsGoal<>(project, FTGoalKey.DB_QUALITY_COUNTS, getExecutionContext(project),
                categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, storeGoal, dbQualitySizeGoal, taxTreeGoal /* taxTreeGoal is only REQUIRED so that the tree is not dropped too early! */);
        registerGoal(kmersPerTaxGoal);

        Goal<P> dbQualityGoal = new DBQualityCSVGoal<>(project, FTGoalKey.DB_QUALITY, storeGoal, kmersPerTaxGoal);
        registerGoal(dbQualityGoal);

        Goal<P> ftAll = new Goal<P>(project, FTGoalKey.FTGENALL, getGoal(GSGoalKey.GENALL), infoGoal) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void doMakeThis() {
            }
        };
        registerGoal(ftAll);
        // Supersedes GSGoalKey.GENALL, which GSMaker registers as its default goal.
        setDefaultGoal(ftAll);

        Goal<P> clearGoal = getGoal(GSGoalKey.CLEAR);
        Goal<P> ftclearGoal = new FileListGoal<P>(project, FTGoalKey.FTCLEAR, Arrays
                .asList(project.getTeXDir()), clearGoal) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void makeFile(File file) throws IOException {
            }

            @Override
            protected void doMakeThis() {
                doCleanThis();
            }
        };
        registerGoal(ftclearGoal);
    }

    // The goals that split the k-mers below the hooks of isolates before FT refines (ft.isolatesSplit): the
    // genomes below the hooks are extracted, Bloom filters of the k-mers all children of a hook carry are
    // written without the database, and the database is then split by them. Returns the goal of the
    // database the goals of FT work on.
    @SuppressWarnings({ "unchecked", "rawtypes" })
    protected ObjectGoal<Database, P> createIsolatesSplitGoals(ObjectGoal<Database, P> loadDBGoal,
            ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal, ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
            ObjectGoal<TaxTree, P> taxTreeGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
            ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal, ObjectGoal<AccessionMap, P> accessionMapGoal) {
        P project = getProject();
        IsolatesExtractGoal<P> extractGoal = new IsolatesExtractGoal<>(project, FTGoalKey.ISOLATES_EXTRACT,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal);
        registerGoal(extractGoal);
        ExtractRefSeqCSVGoal<P> extractCSVGoal = new ExtractRefSeqCSVGoal<>(project, FTGoalKey.ISOLATES_EXTRACT_CSV,
                extractGoal);
        registerGoal(extractCSVGoal);
        IsolateFiltersGoal<P> filtersGoal = new IsolateFiltersGoal<>(project, FTGoalKey.ISOLATE_FILTERS,
                getExecutionContext(project), taxTreeGoal, extractCSVGoal, additionalGoal,
                (ObjectGoal<AdapterKMers, P>) getGoal(GSGoalKey.ADAPTER_KMERS));
        registerGoal(filtersGoal);
        IsolatesSplitGoal<P> splitGoal = new IsolatesSplitGoal<>(project, FTGoalKey.ISOLATES_SPLIT, loadDBGoal,
                filtersGoal);
        registerGoal(splitGoal);
        return splitGoal;
    }

    /**
     * Returns the goal used to load the database for API access, choosing the FT database
     * ({@link FTGoalKey#LOAD_FTDB}) when {@link #isUseFTDBForAPI()} is set and otherwise the standard
     * Genestrip load goal.
     *
     * @return the load-database goal used for API access
     */
    @Override
    protected LoadDBGoal<P> getLoadDBGoal() {
        if (isUseFTDBForAPI()) {
            return (LoadDBGoal) getGoal(FTGoalKey.LOAD_FTDB);
        }
        else {
            return super.getLoadDBGoal();
        }
    }
}
