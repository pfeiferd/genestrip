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
package org.metagene.genestrip;

import java.io.File;
import java.io.IOException;
import java.util.*;

import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.goals.*;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.goals.genbank.AssemblyFileDownloadGoal;
import org.metagene.genestrip.goals.genbank.FastaFilesFromGenbankGoal;
import org.metagene.genestrip.goals.genbank.FastaFilesGenbankDownloadGoal;
import org.metagene.genestrip.goals.genbank.TaxNodesFromGenbankGoal;
import org.metagene.genestrip.goals.refseq.*;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.Maker;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;

/**
 * Builds the Genestrip goal graph for a project and wires up their dependencies. Also offers
 * convenience methods to run matching and filtering directly (for programmatic/API use) and manages a
 * shared {@link ExecutionContext} for parallel work.
 *
 * @param <P> the concrete project type
 */
public class GSMaker<P extends GSProject> extends Maker<P> {
    private ExecutionContext executionContext;

    /**
     * Creates a maker for the given project.
     *
     * @param project the project to create goals for
     */
    public GSMaker(P project) {
        super(project);
    }

    /**
     * Disposes the maker and, if created, the shared execution context (shutting down its threads).
     */
    public void dumpAll() {
        // Dumping interrupts the calling thread along with the workers. That interrupt is not an abort
        // and must not stay behind: the caller's next interruptible I/O, such as a FileChannel, would
        // fail on it. An interrupt from outside is kept.
        boolean interrupted = Thread.currentThread().isInterrupted();
        dump();
        if (executionContext != null) {
            executionContext.dump();
        }
        if (!interrupted) {
            Thread.interrupted();
        }
    }

    /**
     * Creates the execution context, sizing its thread pool from the project's {@code threads}
     * configuration.
     *
     * @param mainThread the thread that drives goal execution
     * @param project    the project supplying the thread and log-cycle configuration
     * @return the newly created execution context
     */
    protected ExecutionContext createExecutionContext(Thread mainThread, P project) {
        return new DefaultExecutionContext(mainThread, project.intConfigValue(GSConfigKey.THREADS),
                project.longConfigValue(GSConfigKey.LOG_PROGRESS_UPDATE_CYCLE));
    }

    /**
     * Returns the shared execution context, lazily creating it on first use.
     *
     * @param project the project used to create the context on first use
     * @return the shared execution context
     */
    protected ExecutionContext getExecutionContext(P project) {
        if (executionContext == null) {
            executionContext = createExecutionContext(getMainThread(), project);
        }
        return executionContext;
    }

    /**
     * Returns the thread that drives goal execution.
     *
     * @return the current thread
     */
    protected Thread getMainThread() {
        return Thread.currentThread();
    }

    /**
     * Creates and registers all goals of the Genestrip pipeline (taxonomy download, RefSeq/Genbank
     * data acquisition, database and bloom filter construction, matching, filtering and reporting) and
     * their dependencies.
     */
    protected void createGoals() {
        P project = getProject();
        // Show goals...

        Goal<P> showAllGoals = new Goal<P>(project, GSGoalKey.SHOWALL) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void doMakeThis() {
                List<String> res = new ArrayList<>();
                for (GSGoalKey key : GSGoalKey.values()) {
                    if (!(getGoal(key) instanceof ObjectGoal<?, ?>)) {
                        res.add(key.getName());
                    }
                }
                System.out.println(res);
            }
        };
        registerGoal(showAllGoals);

        Goal<P> showGoals = new Goal<P>(project, GSGoalKey.SHOW) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void doMakeThis() {
                List<String> res = new ArrayList<>();
                for (GSGoalKey key : GSGoalKey.values()) {
                    if (key.isForUser()) {
                        res.add(key.getName());
                    }
                }
                System.out.println(res);
            }
        };
        registerGoal(showGoals);

        // Common setup

        Goal<P> commonSetupGoal = new FileListGoal<P>(project, GSGoalKey.COMMON_SETUP,
                Arrays.asList(project.getCommon().getCommonDir(), project.getCommon().getRefSeqDir(),
                        project.getCommon().getGenbankDir(), project.getCommon().getFastqDir(),
                        project.getCommon().getFastaDir())) {
            @Override
            protected void makeFile(File file) throws IOException {
                file.mkdir();
            }

            @Override
            protected List<File> getFilesToClean() {
                List<File> files = new ArrayList<>(getFiles());
                files.remove(project.getCommon().getFastqDir());
                files.remove(project.getCommon().getFastaDir());
                return files;
            }
        };
        registerGoal(commonSetupGoal);

        // Taxonomy

        Goal<P> taxDBGoal = new TaxIdFileDownloadGoal(project, GSGoalKey.TAXDOWNLOAD, commonSetupGoal);
        registerGoal(taxDBGoal);

        ObjectGoal<TaxTree, P> taxTreeGoal = new ObjectGoal<TaxTree, P>(project, GSGoalKey.TAXTREE,
                taxDBGoal) {
            @Override
            protected void doMakeThis() {
                set(new TaxTree(getProject().getCommon().getCommonDir(), booleanConfigValue(GSConfigKey.PROGRESS_BAR)));
            }
        };
        registerGoal(taxTreeGoal);

        ObjectGoal<TaxNodeSelection, P> taxNodesGoal = new TaxNodesGoal<P>(project, GSGoalKey.TAXNODES, taxTreeGoal);
        registerGoal(taxNodesGoal);

        // General stuff from RefSeq

        RefSeqRNumDownloadGoal<P> releaseNumberGoal = new RefSeqRNumDownloadGoal<P>(project, GSGoalKey.REFSEQRELEASE,
                commonSetupGoal);
        registerGoal(releaseNumberGoal);


        ObjectGoal<CheckRefSeqRNumGoal.Result, P> checkRefSeqRNumGoal = new CheckRefSeqRNumGoal(project, GSGoalKey.CHECK_REFSEQ_RNUM, releaseNumberGoal);
        registerGoal(checkRefSeqRNumGoal);

        FileGoal<P> refseqPropsGoal = new RefSeqRNumPropsGoal<>(project, GSGoalKey.REFSEQ_PROP, checkRefSeqRNumGoal, commonSetupGoal);
        registerGoal(refseqPropsGoal);

        RefSeqCatalogDownloadGoal refSeqCatalogGoal = new RefSeqCatalogDownloadGoal(project, GSGoalKey.REFSEQCAT, releaseNumberGoal,
                commonSetupGoal);
        registerGoal(refSeqCatalogGoal);

        CheckSumMapGoal checkSumMapGoal = new CheckSumMapGoal(project, GSGoalKey.CHECKSUMMAP, refSeqCatalogGoal);
        registerGoal(checkSumMapGoal);

        // Create or clear project directories
        List<File> projectDirs = Arrays.asList(project.getFastaDir(), project.getFastqDir(), project.getDBDir(),
                project.getKrakenOutDir(), project.getResultsDir(), project.getLogDir());

        Goal<P> projectSetupGoal = new FileListGoal<P>(project, GSGoalKey.SETUP, projectDirs,
                commonSetupGoal) {
            @Override
            protected List<File> getFilesToClean() {
                List<File> files = new ArrayList<>(getFiles());
                files.remove(project.getFastaDir());
                files.remove(project.getFastqDir());
                return files;
            }

            @Override
            protected void makeFile(File file) throws IOException {
                // mkdirs, since the project directory itself need not exist, e.g. with -db.
                file.mkdirs();
            }
        };
        registerGoal(projectSetupGoal);

        Goal<P> clearGoal = new FileListGoal<P>(project, GSGoalKey.CLEAR, Arrays
                .asList(project.getKrakenOutDir(), project.getResultsDir(), project.getLogDir())) {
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
        registerGoal(clearGoal);

        // Download genomic data for project

        ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal = new CategoriesGoal(project, GSGoalKey.CATEGORIES, projectSetupGoal);
        registerGoal(categoriesGoal);

        RefSeqFnaFilesDownloadGoal refSeqFnaFilesGoal = new RefSeqFnaFilesDownloadGoal(project, GSGoalKey.REFSEQFNA, categoriesGoal,
                refSeqCatalogGoal, checkSumMapGoal, checkRefSeqRNumGoal);
        registerGoal(refSeqFnaFilesGoal);

        // Made only when something asks for it, which is when refseq.genomesOnly is not off or a
        // preference orders the genome limit: it reads the assembly summary, fetched with the release
        // number, and the assembly reports, fetched on first use, and walks the catalog. A build that
        // does not need it fetches no report.
        AssemblyReportsDownloadGoal<P> assemblyReportsGoal = new AssemblyReportsDownloadGoal<P>(project,
                GSGoalKey.ASSEMBLY_REPORTS, categoriesGoal, taxTreeGoal, taxNodesGoal, isAssemblyReportsForAllTaxa(),
                releaseNumberGoal, commonSetupGoal);
        registerGoal(assemblyReportsGoal);

        AssemblyMetadataGoal<P> assemblyMetaGoal = new AssemblyMetadataGoal<P>(project, GSGoalKey.ASSEMBLYMETA, categoriesGoal,
                refSeqCatalogGoal, assemblyReportsGoal);
        registerGoal(assemblyMetaGoal);

        ObjectGoal<AccessionMap, P> accessionMapGoal = new AccessionMapGoal(project, GSGoalKey.ACCMAP, categoriesGoal, taxTreeGoal, taxNodesGoal,
                refSeqCatalogGoal, assemblyMetaGoal);
        registerGoal(accessionMapGoal);

        // Genbank related additional fastas:
        ObjectGoal<Set<TaxIdNode>, P> taxNodesFromGenBank = new TaxNodesFromGenbankGoal(project, GSGoalKey.TAXFROMGENBANK, categoriesGoal,
                taxNodesGoal, accessionMapGoal);
        registerGoal(taxNodesFromGenBank);

        FileGoal<P> assemblyFileDownloadGoal = new AssemblyFileDownloadGoal(project, GSGoalKey.ASSEMBLYDOWNLOAD, commonSetupGoal);
        registerGoal(assemblyFileDownloadGoal);

        FastaFilesFromGenbankGoal<P> fastaFilesFromGenbankGoal = new FastaFilesFromGenbankGoal(project, GSGoalKey.FASTAGSENBANK, taxTreeGoal,
                assemblyFileDownloadGoal, taxNodesFromGenBank);
        registerGoal(fastaFilesFromGenbankGoal);

        FastaFilesGenbankDownloadGoal<P> fastaFilesGenbankDownloadGoal = new FastaFilesGenbankDownloadGoal(project, GSGoalKey.FASTAGSENBANKDL,
                fastaFilesFromGenbankGoal);
        registerGoal(fastaFilesGenbankDownloadGoal);
        // end of Genbank stuff.

        AdditionalDownloadsGoal<P> additionalDownloadsGoal = new AdditionalDownloadsGoal(project, GSGoalKey.ADD_DOWNLOADS, projectSetupGoal);
        registerGoal(additionalDownloadsGoal);

        AdapterFastaGoal<P> adapterFastaGoal = new AdapterFastaGoal<P>(project, GSGoalKey.ADAPTER_FASTA, commonSetupGoal);
        registerGoal(adapterFastaGoal);

        AdditionalFastasGoal<P> additionalFastasGoal = createAdditionalFastasGoal(taxTreeGoal, fastaFilesFromGenbankGoal,
                fastaFilesGenbankDownloadGoal, adapterFastaGoal, projectSetupGoal, additionalDownloadsGoal);
        registerGoal(additionalFastasGoal);

        AdapterKMersGoal<P> adapterKMersGoal = new AdapterKMersGoal<P>(project, GSGoalKey.ADAPTER_KMERS, additionalFastasGoal);
        registerGoal(adapterKMersGoal);

        // The additional fastas are passed here for the same reason as to the fill goals below: the
        // extraction must cover the Genbank downloads too, or it would misrepresent every database
        // that draws on them - which for a project with `refseq.limitForGenbankAccess' is most of it.
        ExtractRefSeqFastasGoal<P> extractFastasGoal = new ExtractRefSeqFastasGoal(project, GSGoalKey.EXTRACT_REFSEQ_FASTA, getExecutionContext(project), categoriesGoal, taxNodesGoal, refSeqFnaFilesGoal,
                additionalFastasGoal, accessionMapGoal);
        registerGoal(extractFastasGoal);

        ExtractRefSeqCSVGoal<P> extractCSVGoal = new ExtractRefSeqCSVGoal(project, GSGoalKey.EXTRACT_REFSEQ_CSV, extractFastasGoal);
        registerGoal(extractCSVGoal);

        // Create database and bloom filter

        ObjectGoal<FillSizeGoal.KMerCounts, P> basicSizeGoal = new FillSizeGoal(project, GSGoalKey.FILLSIZE, getExecutionContext(project), categoriesGoal, taxNodesGoal, refSeqFnaFilesGoal,
                additionalFastasGoal, adapterKMersGoal, accessionMapGoal);
        registerGoal(basicSizeGoal);
        // The filter against sequencing errors in isolate reads is sized by fillsize, which needs addfastas.
        additionalFastasGoal.setFillSizeGoal(basicSizeGoal);

        ObjectGoal<FillBloomFilterGoal.DBSize, P> fillSizeGoal = new FillBloomFilterGoal(project, GSGoalKey.TEMPINDEX, getExecutionContext(project), categoriesGoal,
                taxNodesGoal, refSeqFnaFilesGoal, additionalFastasGoal, adapterKMersGoal, accessionMapGoal, taxTreeGoal, basicSizeGoal);
        registerGoal(fillSizeGoal);

        FillDBGoal<P> fillDBGoal = new FillDBGoal(project, GSGoalKey.FILL_DB, getExecutionContext(project), categoriesGoal, taxNodesGoal, taxTreeGoal, refSeqFnaFilesGoal,
                additionalFastasGoal, adapterKMersGoal, accessionMapGoal, fillSizeGoal, projectSetupGoal);
        registerGoal(fillDBGoal);

        StoreDBGoal<P> storeTempDBGoal = new StoreDBGoal<P>(project, GSGoalKey.TEMPDB,
                project.getOutputFile(GSGoalKey.TEMPDB.getName(), GSFileType.DB, false), fillDBGoal, projectSetupGoal) {
            @Override
            protected void dependentMade(Goal<P> goal) {
                super.dependentMade(goal);
                if (booleanConfigValue(GSConfigKey.REMOVE_TEMP_DB)) {
                    // Remove temp file if not required any more...
                    if (GSGoalKey.DB.equals(goal.getKey())) {
                        cleanThis();
                    }
                }
            }
        };
        registerGoal(storeTempDBGoal);

        FilledDBGoal<P> filledDBGoal = new FilledDBGoal(project, GSGoalKey.LOAD_TEMPDB, fillDBGoal, storeTempDBGoal);
        registerGoal(filledDBGoal);

        Goal<P> tempDbInfoGoal = new DBInfoGoal<P>(project, GSGoalKey.TEMP_DBINFO, filledDBGoal, projectSetupGoal) {
            @Override
            protected void dependentMade(Goal<P> goal) {
                super.dependentMade(goal);
                if (booleanConfigValue(GSConfigKey.REMOVE_TEMP_DB)) {
                    // Remove temp file if not required any more...
                    if (GSGoalKey.DB.equals(goal.getKey())) {
                        cleanThis();
                    }
                }
            }
        };
        registerGoal(tempDbInfoGoal);

        DBGoal<P> updateDBGoal = new DBGoal(project, GSGoalKey.UPDATE_DB, getExecutionContext(project), categoriesGoal, taxNodesGoal, taxTreeGoal,
                refSeqFnaFilesGoal, additionalFastasGoal, accessionMapGoal, filledDBGoal, tempDbInfoGoal, projectSetupGoal);
        registerGoal(updateDBGoal);

        // We weed the storeTempDBGoal and tempDbInfoGoal as an explicit dependency here so that associated intermediate files get
        // automatically deleted when final database got stored.
        StoreDBGoal<P> storeDBGoal = new StoreDBGoal(project, GSGoalKey.DB, project.getDBFile(), updateDBGoal,
                projectSetupGoal,
                // Keep these two dependencies:
                storeTempDBGoal, tempDbInfoGoal);
        registerGoal(storeDBGoal);

        LoadDBGoal<P> loadDBGoal = new LoadDBGoal(project, GSGoalKey.LOAD_DB, updateDBGoal, storeDBGoal);
        registerGoal(loadDBGoal);

        DBConfigInfoGoal<P> dbConfigInfoGoal = new DBConfigInfoGoal<P>(project, GSGoalKey.DBCONF, loadDBGoal, storeDBGoal);
        registerGoal(dbConfigInfoGoal);

        Goal<P> showConfigGoal = new Goal<P>(project, GSGoalKey.SHOWDBCONF, dbConfigInfoGoal) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void doMakeThis() {
                Properties configInfo = dbConfigInfoGoal.get();
                configInfo.list(System.out);
            }
        };
        registerGoal(showConfigGoal);

        BloomIndexGoal<P> bloomIndexGoal = new BloomIndexGoal(project, GSGoalKey.FILL_INDEX, loadDBGoal, projectSetupGoal);
        registerGoal(bloomIndexGoal);

        StoreIndexGoal<P> storeIndexGoal = new StoreIndexGoal(project, GSGoalKey.INDEX, bloomIndexGoal, projectSetupGoal);
        registerGoal(storeIndexGoal);

        LoadIndexGoal<P> bloomIndexedGoal = new LoadIndexGoal(project, GSGoalKey.LOAD_INDEX, bloomIndexGoal, storeIndexGoal, projectSetupGoal);
        registerGoal(bloomIndexedGoal);

        // Manage the database

        Goal<P> dbInfoGoal = new DBInfoGoal(project, GSGoalKey.DBINFO, loadDBGoal, projectSetupGoal);
        registerGoal(dbInfoGoal);

        Goal<P> all = new Goal<P>(project, GSGoalKey.GENALL, dbInfoGoal, storeIndexGoal) {
            @Override
            public boolean isMade() {
                return false;
            }

            @Override
            protected void doMakeThis() {
            }
        };
        registerGoal(all);
        setDefaultGoal(all);

        ObjectGoal<Set<SmallTaxIdNode>, P> db2fastqTaxNodesGoal = new DB2FastqTaxNodesGoal(project, GSGoalKey.DB2FASTQ_TAXIDS, loadDBGoal,
                projectSetupGoal);
        registerGoal(db2fastqTaxNodesGoal);

        Goal<P> db2fastqGoal = new DB2FastqGoal(project, GSGoalKey.DB2FASTQ, db2fastqTaxNodesGoal, loadDBGoal, projectSetupGoal);
        registerGoal(db2fastqGoal);

        SVGTaxTreeGoal<P> svgTaxTreeGoal = new SVGTaxTreeGoal<P>(project, GSGoalKey.SVG_TAX_TREE, loadDBGoal, projectSetupGoal);
        registerGoal(svgTaxTreeGoal);

        KMerRankStatsGoal<P> kmerRankStatsGoal = new KMerRankStatsGoal(project, GSGoalKey.KMER_RANK_STATS,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, refSeqFnaFilesGoal, additionalFastasGoal,
                accessionMapGoal, loadDBGoal, taxTreeGoal, projectSetupGoal);
        registerGoal(kmerRankStatsGoal);

        KMerRankStatsCSVGoal<P> kmerRankStatsCSVGoal = new KMerRankStatsCSVGoal(project, GSGoalKey.KMER_RANK_STATS_CSV,
                kmerRankStatsGoal, loadDBGoal, projectSetupGoal);
        registerGoal(kmerRankStatsCSVGoal);

        // Use database and bloom filter

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal = new FastqMapGoal(project, GSGoalKey.FASTQ_MAP, true,
                projectSetupGoal);
        registerGoal(fastqMapGoal);

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = new FastqMapTransformGoal(
                project, GSGoalKey.FASTQ_MAP_TRANSFORM, true, fastqMapGoal, projectSetupGoal);
        registerGoal(fastqMapTransfGoal);

        Goal<P> extractGoal = new ExtractGoal(project, GSGoalKey.EXTRACT, fastqMapTransfGoal, getExecutionContext(project));
        registerGoal(extractGoal);

        FastqDownloadsGoal<P> fastqDownloadsGoal = new FastqDownloadsGoal(project, GSGoalKey.FASTQ_DOWNLOAD, fastqMapGoal, fastqMapTransfGoal,
                projectSetupGoal);
        registerGoal(fastqDownloadsGoal);

        Goal<P> filterGoal = new FilterGoal(project, GSGoalKey.FILTER, fastqMapTransfGoal, bloomIndexedGoal,
                getExecutionContext(project), projectSetupGoal, fastqDownloadsGoal);
        registerGoal(filterGoal);

        // matchres matches only the keys whose CSV file of match is missing, and downloads only their files.
        ObjectGoal<Map<String, StreamingResourceStream>, P> matchMapGoal = createMissingMatchesFastqMapGoal(GSGoalKey.MATCHMAP, GSGoalKey.MATCH);
        ObjectGoal<Map<String, MatchingResult>, P> matchResGoal = new MatchResultGoal(getProject(), GSGoalKey.MATCHRES, false, matchMapGoal, loadDBGoal,
                getExecutionContext(getProject()), projectSetupGoal, createMissingMatchesDownloadsGoal(matchMapGoal));
        registerGoal(matchResGoal);

        Goal<P> matchGoal = new MatchGoal(project, GSGoalKey.MATCH, fastqMapTransfGoal, matchResGoal, projectSetupGoal);
        registerGoal(matchGoal);

        ObjectGoal<Map<String, StreamingResourceStream>, P> matchlrMapGoal = createMissingMatchesFastqMapGoal(GSGoalKey.MATCHLRMAP, GSGoalKey.MATCHLR);
        ObjectGoal<Map<String, MatchingResult>, P> matchReslrGoal = new MatchResultGoal(getProject(), GSGoalKey.MATCHRESLR, true, matchlrMapGoal, loadDBGoal,
                getExecutionContext(getProject()), projectSetupGoal, createMissingMatchesDownloadsGoal(matchlrMapGoal));
        registerGoal(matchReslrGoal);

        Goal<P> matchlrGoal = new MatchGoal(project, GSGoalKey.MATCHLR, fastqMapTransfGoal, matchReslrGoal, projectSetupGoal);
        registerGoal(matchlrGoal);

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastaMapGoal = new FastqMapGoal(project, GSGoalKey.FASTA_MAP, false,
                projectSetupGoal);
        registerGoal(fastaMapGoal);

        // Fasta to fastq

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastaMapTransfGoal = new FastqMapTransformGoal(
                project, GSGoalKey.FASTA_MAP_TRANSFORM, false, fastaMapGoal, projectSetupGoal);
        registerGoal(fastaMapTransfGoal);

        FastqDownloadsGoal<P> fastaDownloadsGoal = new FastqDownloadsGoal(project, GSGoalKey.FASTA_DOWNLOAD, fastaMapGoal, fastaMapTransfGoal,
                projectSetupGoal);
        registerGoal(fastaDownloadsGoal);

        Goal<P> fastq2fastaGoal = new Fasta2FastqGoal(project, GSGoalKey.FASTA2FASTQ, fastaMapTransfGoal, projectSetupGoal, fastaDownloadsGoal);
        registerGoal(fastq2fastaGoal);
    }

    /**
     * Returns whether the assembly reports of all taxa are wanted rather than those of the project's
     * taxa (goal {@code assemblyreports}). Genestrip itself reads assemblies only of the taxa it fills
     * the database with; a maker whose goals read genomes beyond them says so here. It is called while
     * the goals are created.
     *
     * @return {@code false} here
     */
    protected boolean isAssemblyReportsForAllTaxa() {
        return false;
    }

    /**
     * Hook for subclasses to register additional goals that depend on the loaded database; does
     * nothing by default.
     */
    protected void createGoalDependingOnLoadDB() {

    }

    /**
     * Creates the goal that maps the files of {@code additional.txt}, of Genbank and of the adapters to
     * their nodes. A subclass can return a subclass of {@link AdditionalFastasGoal} that reads lines of
     * its own, see {@link AdditionalFastasGoal#handleEntry}.
     *
     * @param taxTreeGoal                   the goal providing the taxonomy tree
     * @param fromGenbank                   the goal providing the Genbank assembly entries per node
     * @param fastaFilesGenbankDownloadGoal the goal downloading the Genbank fasta files
     * @param adapterFastaGoal              the goal naming and providing the adapter fasta files
     * @param deps                          further goals the goal depends on
     * @return the goal, not yet registered
     */
    @SuppressWarnings("unchecked")
    protected AdditionalFastasGoal<P> createAdditionalFastasGoal(ObjectGoal<TaxTree, P> taxTreeGoal,
            ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank,
            FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal, AdapterFastaGoal<P> adapterFastaGoal,
            Goal<P>... deps) {
        return new AdditionalFastasGoal<P>(getProject(), GSGoalKey.ADD_FASTAS, taxTreeGoal, fromGenbank,
                fastaFilesGenbankDownloadGoal, adapterFastaGoal, deps);
    }

    /**
     * Creates and registers the goal that reduces the fastq map to the keys whose CSV file of a match
     * goal is missing. A match result goal given this map matches only these keys.
     *
     * @param key          the key of the goal to create
     * @param matchGoalKey the key of the match goal whose CSV files are checked
     * @return the goal
     */
    protected MissingMatchesFastqMapGoal<P> createMissingMatchesFastqMapGoal(GoalKey key, GoalKey matchGoalKey) {
        MissingMatchesFastqMapGoal<P> goal = new MissingMatchesFastqMapGoal<>(getProject(), key, matchGoalKey,
                (ObjectGoal<Map<String, StreamingResourceStream>, P>) getGoal(GSGoalKey.FASTQ_MAP_TRANSFORM),
                getGoal(GSGoalKey.SETUP));
        registerGoal(goal);
        return goal;
    }

    /**
     * Creates the goal that downloads the fastq files of a reduced fastq map only. It is not registered:
     * the registered goal {@code fastqdownload} downloads the files of the full map.
     *
     * @param reducedMapGoal the goal of the reduced fastq map, as of {@link #createMissingMatchesFastqMapGoal}
     * @return the goal
     */
    protected FastqDownloadsGoal<P> createMissingMatchesDownloadsGoal(ObjectGoal<Map<String, StreamingResourceStream>, P> reducedMapGoal) {
        return new FastqDownloadsGoal<P>(getProject(), GSGoalKey.FASTQ_DOWNLOAD,
                (ObjectGoal<Map<String, StreamingResourceStream>, P>) getGoal(GSGoalKey.FASTQ_MAP), reducedMapGoal,
                getGoal(GSGoalKey.SETUP));
    }

    /**
     * Like {@link #match(boolean, String, String...)} but first cleans previous results so matching is
     * recomputed.
     *
     * @param lr          if {@code true}, matches without read classification (long-read mode)
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the matching result for the given key
     */
    public MatchingResult cleanMatch(boolean lr, String key, String... pathsOrURLs) {
        return match(lr, true, key, pathsOrURLs);
    }

    /**
     * Matches the given fastq/fasta inputs against the project's database and writes the result files.
     *
     * @param lr          if {@code true}, matches without read classification (long-read mode)
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the matching result for the given key
     */
    public MatchingResult match(boolean lr, String key, String... pathsOrURLs) {
        return match(lr, false, key, pathsOrURLs);
    }

    /**
     * Matches the given fastq/fasta inputs against the project's database and writes the result files.
     *
     * @param lr          if {@code true}, matches without read classification (long-read mode)
     * @param clean       if {@code true}, cleans previous results first so matching is recomputed
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the matching result for the given key
     */
    public MatchingResult match(boolean lr, boolean clean, String key, String... pathsOrURLs) {
        MatchResultGoal<P> matchResGoal = createGoalChainForMatchResult(lr, key, pathsOrURLs);
        MatchGoal<P> matchGoal = new MatchGoal(matchResGoal.getProject(), (lr ? GSGoalKey.MATCHLR : GSGoalKey.MATCH), matchResGoal.getFastqMapGoal(), matchResGoal);
        if (clean) {
            matchGoal.cleanThis();
        }
        // Store it here as it will be cleared via "allDependentsMade()" in matchGoal.make()...
        MatchingResult res = matchResGoal.get().get(key);
        matchGoal.make();
        return res;
    }

    /**
     * Computes and returns the matching result for the given inputs without writing the result files.
     *
     * @param lr          if {@code true}, matches without read classification (long-read mode)
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the matching result for the given key
     */
    public MatchingResult matchResult(boolean lr, String key, String... pathsOrURLs) {
        return createGoalChainForMatchResult(lr, key, pathsOrURLs).get().get(key);
    }

    /**
     * Builds the chain of goals (fastq map, transform, download and load-db) that produces the match
     * result for the given inputs.
     *
     * @param lr          if {@code true}, matches without read classification (long-read mode)
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the goal producing the matching result for the given inputs
     */
    protected MatchResultGoal<P> createGoalChainForMatchResult(boolean lr, String key, String... pathsOrURLs) {
        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal = new FastqMapGoal(getProject(), GSGoalKey.FASTQ_MAP, true,
                getGoal(GSGoalKey.SETUP)) {
            @Override
            protected void doMakeThis() {
                Map<String, StreamingResourceStream> map = createFastqMap(key, pathsOrURLs, null, null, null);
                set(map);
                if (getLogger().isInfoEnabled()) {
                    getLogger().info("Derived fastq map: " + map);
                }
            }
        };

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = new FastqMapTransformGoal(
                getProject(), GSGoalKey.FASTQ_MAP_TRANSFORM, true, fastqMapGoal, getGoal(GSGoalKey.SETUP));

        FastqDownloadsGoal<P> fastqDownloadsGoal = new FastqDownloadsGoal(getProject(), GSGoalKey.FASTQ_DOWNLOAD, fastqMapGoal, fastqMapTransfGoal,
                getGoal(GSGoalKey.SETUP));

        LoadDBGoal<P> loadDBGoal = getLoadDBGoal();

        return new MatchResultGoal<P>(getProject(), (lr ? GSGoalKey.MATCHRESLR : GSGoalKey.MATCHRES), lr, fastqMapTransfGoal, loadDBGoal,
                getExecutionContext(getProject()), getGoal(GSGoalKey.SETUP), fastqDownloadsGoal);
    }

    /**
     * Returns the goal that loads the project's database.
     *
     * @return the load-db goal
     */
    protected LoadDBGoal<P> getLoadDBGoal() {
        return (LoadDBGoal) getGoal(GSGoalKey.LOAD_DB);
    }

    /**
     * Builds the chain of goals (fastq map, transform, download and load-index) that produces the
     * filtered fastq output for the given inputs.
     *
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     * @return the goal producing the filtered fastq output for the given inputs
     */
    protected FilterGoal<P> createGoalChainForFilter(String key, String... pathsOrURLs) {
        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal = new FastqMapGoal(getProject(), GSGoalKey.FASTQ_MAP, true,
                getGoal(GSGoalKey.SETUP)) {
            @Override
            protected void doMakeThis() {
                Map<String, StreamingResourceStream> map = createFastqMap(key, pathsOrURLs, null, null, null);
                set(map);
                if (getLogger().isInfoEnabled()) {
                    getLogger().info("Derived fastq map: " + map);
                }
            }
        };

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = new FastqMapTransformGoal(
                getProject(), GSGoalKey.FASTQ_MAP_TRANSFORM, true, fastqMapGoal, getGoal(GSGoalKey.SETUP));

        FastqDownloadsGoal<P> fastqDownloadsGoal = new FastqDownloadsGoal(getProject(), GSGoalKey.FASTQ_DOWNLOAD, fastqMapGoal, fastqMapTransfGoal,
                getGoal(GSGoalKey.SETUP));

        LoadIndexGoal<P> bloomIndexedGoal = (LoadIndexGoal) getGoal(GSGoalKey.LOAD_INDEX);

        return new FilterGoal<P>(getProject(), GSGoalKey.FILTER, fastqMapTransfGoal, bloomIndexedGoal, getExecutionContext(getProject()),
                getGoal(GSGoalKey.SETUP), fastqDownloadsGoal);
    }

    /**
     * Filters the given fastq/fasta inputs against the project's bloom index, writing filtered fastq
     * files.
     *
     * @param clean       if {@code true}, cleans previous results first so filtering is recomputed
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     */
    public void filter(boolean clean, String key, String... pathsOrURLs) {
        FilterGoal<P> filterGoal = createGoalChainForFilter(key, pathsOrURLs);
        if (clean) {
            filterGoal.cleanThis();
        }
        filterGoal.make();
    }

    /**
     * Filters the given fastq/fasta inputs against the project's bloom index, writing filtered fastq
     * files.
     *
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     */
    public void filter(String key, String... pathsOrURLs) {
        filter(false, key, pathsOrURLs);
    }

    /**
     * Like {@link #filter(String, String...)} but first cleans previous results so filtering is
     * recomputed.
     *
     * @param key         the result file key
     * @param pathsOrURLs the fastq/fasta input paths or URLs
     */
    public void cleanFilter(String key, String... pathsOrURLs) {
        filter(true, key, pathsOrURLs);
    }
}