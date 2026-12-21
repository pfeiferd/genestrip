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
package org.metagene.genestrip.gdist;

import org.metagene.genestrip.goals.refseq.AssemblyMetadataGoal;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.finertree.FinerTreeMaker;
import org.metagene.genestrip.gdist.goals.GDistComputeGoal;
import org.metagene.genestrip.gdist.goals.GDistDBInfoGoal;
import org.metagene.genestrip.finertree.goals.KMerIntersectCountGoal;
import org.metagene.genestrip.gdist.goals.GDistJaccardCSVGoal;
import org.metagene.genestrip.gdist.goals.GDistJaccardGoal;
import org.metagene.genestrip.gdist.goals.GDistLayoutGoal;
import org.metagene.genestrip.gdist.goals.GDistMatchGoal;
import org.metagene.genestrip.gdist.goals.GDistMatchResultGoal;
import org.metagene.genestrip.gdist.goals.LoadGDistGoal;
import org.metagene.genestrip.gdist.goals.PrimerGoal;
import org.metagene.genestrip.gdist.goals.PrimerPairsGoal;
import org.metagene.genestrip.gdist.goals.StoreGDistGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.util.Map;
import java.util.Set;

/**
 * The {@link FinerTreeMaker} with the goals of gdist, once for the database of Genestrip and once, with
 * the prefix {@code ft}, for the FT database.
 *
 * @param <P> the project type
 */
public class GDistMaker<P extends GDistProject> extends FinerTreeMaker<P> {
    /**
     * Creates the maker for the given project.
     *
     * @param project the project
     */
    public GDistMaker(P project) {
        super(project);
    }

    // The topic rows read every genome the update reads, beyond the project's taxa unless the update
    // keeps to them, and key them by assembly.
    @Override
    protected boolean isAssemblyReportsForAllTaxa() {
        return getProject().booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS)
                && getProject().configValue(GSConfigKey.UPDATE_SCOPE) != GSConfigKey.UpdateScope.OWN_TAXA_ONLY;
    }

    @Override
    protected void createGoals() {
        super.createGoals();
        P project = getProject();
        ObjectGoal<Database, P> loadDBGoal = (ObjectGoal<Database, P>) getGoal(GSGoalKey.LOAD_DB);
        ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal = (ObjectGoal<Set<RefSeqCategory>, P>) getGoal(GSGoalKey.CATEGORIES);
        ObjectGoal<TaxNodeSelection, P> taxNodesGoal = (ObjectGoal<TaxNodeSelection, P>) getGoal(GSGoalKey.TAXNODES);
        ObjectGoal<TaxTree, P> taxTreeGoal = (ObjectGoal<TaxTree, P>) getGoal(GSGoalKey.TAXTREE);
        RefSeqFnaFilesDownloadGoal fnaFilesGoal = (RefSeqFnaFilesDownloadGoal) getGoal(GSGoalKey.REFSEQFNA);
        ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal = (ObjectGoal<Map<File, TaxTree.TaxIdNode>, P>) getGoal(GSGoalKey.ADD_FASTAS);
        ObjectGoal<AccessionMap, P> accessionMapGoal = (ObjectGoal<AccessionMap, P>) getGoal(GSGoalKey.ACCMAP);

        // The positions are determined on the database of Genestrip. The tax tree goal is only there so
        // that the tree is not dropped too early, as with the quality goals of FT.
        // The assembly metadata tells which genome of a data node is its reference genome.
        AssemblyMetadataGoal<P> assemblyMetaGoal = (AssemblyMetadataGoal<P>) getGoal(GSGoalKey.ASSEMBLYMETA);
        GDistLayoutGoal<P> layoutGoal = new GDistLayoutGoal<>(project, GDistGoalKey.GD_LAYOUT,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, loadDBGoal, assemblyMetaGoal, taxTreeGoal);
        registerGoal(layoutGoal);

        // One pass over the genomes, for the positions, the rows of the topic model or both, as configured.
        FileGoal<P> dbFileGoal = (FileGoal<P>) getGoal(GSGoalKey.DB);
        File dbFile = project.getDBPath() == null ? dbFileGoal.getFile() : new File(project.getDBPath());
        GDistComputeGoal<P> computeGoal = new GDistComputeGoal<>(project, GDistGoalKey.GD_COMPUTE,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, loadDBGoal, layoutGoal, assemblyMetaGoal, dbFile, null, taxTreeGoal);
        registerGoal(computeGoal);

        // The k-mer index of FT is built on the database of Genestrip, so it serves gdmatch for holding
        // genomes out; gdftmatch, on the FT database, does without.
        ObjectGoal<ProbFilter, P> kmerIndexGoal = (ObjectGoal<ProbFilter, P>) getGoal(FTGoalKey.LOAD_KMER_INDEX);
        StoreGDistGoal<P> gdDBGoal = createDBAndMatchGoals(GDistGoalKey.GD_DB, GDistGoalKey.LOAD_GD,
                GDistGoalKey.GD_MATCHMAP, GDistGoalKey.GD_MATCHRES, GDistGoalKey.GD_MATCH, GDistGoalKey.GD_DBINFO, loadDBGoal, dbFileGoal,
                computeGoal, kmerIndexGoal);

        // The Jaccard field of the genomes, on the database of Genestrip: from its rows and what the
        // k-mer index of FT counted on it.
        GDistJaccardGoal<P> jaccardGoal = new GDistJaccardGoal<>(project, GDistGoalKey.GD_JACCARD, gdDBGoal, loadDBGoal,
                (ObjectGoal<KMerIntersectCountGoal.IntersectionsPerNode, P>) getGoal(FTGoalKey.INTERSECT_COUNT));
        registerGoal(jaccardGoal);
        registerGoal(new GDistJaccardCSVGoal<>(project, GDistGoalKey.GD_JACCARD_CSV,
                project.getOutputFile(GDistGoalKey.GD_JACCARD_CSV.getName(), GSFileType.CSV, false), jaccardGoal,
                loadDBGoal, getGoal(FTGoalKey.FTSETUP)));

        // The FT update keeps every k-mer at its store index, so the positions of the database of
        // Genestrip serve the FT database as well: taken from its file if they are there, computed on it
        // otherwise. The k-mers per part and the rows are computed on the FT database, whose update moves
        // k-mers to other nodes.
        ObjectGoal<Database, P> loadFTDBGoal = (ObjectGoal<Database, P>) getGoal(FTGoalKey.LOAD_FTDB);
        GDistComputeGoal<P> ftComputeGoal = new GDistComputeGoal<>(project, GDistGoalKey.GDFT_COMPUTE,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, loadFTDBGoal, layoutGoal, assemblyMetaGoal, gdDBGoal.getFile(), computeGoal,
                taxTreeGoal);
        registerGoal(ftComputeGoal);
        createDBAndMatchGoals(GDistGoalKey.GDFT_DB, GDistGoalKey.LOAD_GDFT, GDistGoalKey.GDFT_MATCHMAP, GDistGoalKey.GDFT_MATCHRES,
                GDistGoalKey.GDFT_MATCH, GDistGoalKey.GDFT_DBINFO, loadFTDBGoal, (FileGoal<P>) getGoal(FTGoalKey.FTDB),
                ftComputeGoal, null);

        // PCR primer pairs from the genomes and the database of Genestrip, written as db2fastq writes k-mers.
        PrimerPairsGoal<P> primerPairsGoal = new PrimerPairsGoal<>(project, GDistGoalKey.PRIMER_PAIRS,
                getExecutionContext(project), categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, loadDBGoal);
        registerGoal(primerPairsGoal);
        ObjectGoal<Set<SmallTaxIdNode>, P> db2fastqTaxNodesGoal = (ObjectGoal<Set<SmallTaxIdNode>, P>) getGoal(GSGoalKey.DB2FASTQ_TAXIDS);
        registerGoal(new PrimerGoal<>(project, GDistGoalKey.PRIMER, db2fastqTaxNodesGoal, loadDBGoal, primerPairsGoal,
                getGoal(GSGoalKey.SETUP)));
    }

    // The goals that add what the pass computed to a database file, load the positions from it and match with them.
    private StoreGDistGoal<P> createDBAndMatchGoals(GDistGoalKey dbKey, GDistGoalKey loadKey, GDistGoalKey mapKey,
                                                    GDistGoalKey matchResKey, GDistGoalKey matchKey,
                                                    GDistGoalKey dbInfoKey,
                                                    ObjectGoal<Database, P> loadDBGoal, FileGoal<P> dbFileGoal,
                                                    ObjectGoal<GDistData, P> computeGoal,
                                                    ObjectGoal<ProbFilter, P> kmerIndexGoal) {
        P project = getProject();
        Goal<P> setupGoal = getGoal(FTGoalKey.FTSETUP);

        StoreGDistGoal<P> storeGoal = new StoreGDistGoal<>(project, dbKey, dbFileGoal, computeGoal);
        registerGoal(storeGoal);

        LoadGDistGoal<P> loadGoal = new LoadGDistGoal<>(project, loadKey, storeGoal);
        registerGoal(loadGoal);

        registerGoal(new GDistDBInfoGoal<>(project, dbInfoKey,
                project.getOutputFile(dbInfoKey.getName(), GSFileType.CSV, false), loadDBGoal, loadGoal, setupGoal));

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = (ObjectGoal<Map<String, StreamingResourceStream>, P>) getGoal(GSGoalKey.FASTQ_MAP_TRANSFORM);
        // The match result goal matches only the keys whose CSV file of the match goal is missing, and
        // downloads only their files.
        ObjectGoal<Map<String, StreamingResourceStream>, P> matchMapGoal = createMissingMatchesFastqMapGoal(mapKey, matchKey);
        GDistMatchResultGoal<P> matchResGoal = new GDistMatchResultGoal<>(project, matchResKey, matchMapGoal,
                loadDBGoal, getExecutionContext(project), loadGoal, kmerIndexGoal, setupGoal,
                createMissingMatchesDownloadsGoal(matchMapGoal));
        registerGoal(matchResGoal);

        GDistMatchGoal<P> matchGoal = new GDistMatchGoal<>(project, matchKey, fastqMapTransfGoal,
                (ObjectGoal<Map<String, MatchingResult>, P>) matchResGoal, storeGoal, loadDBGoal, setupGoal);
        registerGoal(matchGoal);
        return storeGoal;
    }
}
