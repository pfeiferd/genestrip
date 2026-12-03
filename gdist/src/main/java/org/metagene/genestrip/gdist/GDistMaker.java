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
package org.metagene.genestrip.gdist;

import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.finertree.FinerTreeMaker;
import org.metagene.genestrip.gdist.goals.GDistComputeGoal;
import org.metagene.genestrip.gdist.goals.GDistDBInfoGoal;
import org.metagene.genestrip.gdist.goals.GDistLayoutGoal;
import org.metagene.genestrip.gdist.goals.GDistMatchGoal;
import org.metagene.genestrip.gdist.goals.GDistMatchResultGoal;
import org.metagene.genestrip.gdist.goals.LoadGDistGoal;
import org.metagene.genestrip.gdist.goals.StoreGDistGoal;
import org.metagene.genestrip.goals.FastqDownloadsGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.AccessionTrie;
import org.metagene.genestrip.refseq.AssemblyInfo;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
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
        ObjectGoal<AccessionTrie<AssemblyInfo>, P> assemblyMetaGoal = (ObjectGoal<AccessionTrie<AssemblyInfo>, P>) getGoal(GSGoalKey.ASSEMBLYMETA);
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

        StoreGDistGoal<P> gdDBGoal = createDBAndMatchGoals(GDistGoalKey.GD_DB, GDistGoalKey.LOAD_GD,
                GDistGoalKey.GD_MATCHRES, GDistGoalKey.GD_MATCH, GDistGoalKey.GD_DBINFO, loadDBGoal, dbFileGoal,
                computeGoal);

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
        createDBAndMatchGoals(GDistGoalKey.GDFT_DB, GDistGoalKey.LOAD_GDFT, GDistGoalKey.GDFT_MATCHRES,
                GDistGoalKey.GDFT_MATCH, GDistGoalKey.GDFT_DBINFO, loadFTDBGoal, (FileGoal<P>) getGoal(FTGoalKey.FTDB),
                ftComputeGoal);
    }

    // The goals that add what the pass computed to a database file, load the positions from it and match with them.
    private StoreGDistGoal<P> createDBAndMatchGoals(GDistGoalKey dbKey, GDistGoalKey loadKey,
                                                    GDistGoalKey matchResKey, GDistGoalKey matchKey,
                                                    GDistGoalKey dbInfoKey,
                                                    ObjectGoal<Database, P> loadDBGoal, FileGoal<P> dbFileGoal,
                                                    ObjectGoal<GDistData, P> computeGoal) {
        P project = getProject();
        Goal<P> setupGoal = getGoal(FTGoalKey.FTSETUP);

        StoreGDistGoal<P> storeGoal = new StoreGDistGoal<>(project, dbKey, dbFileGoal, computeGoal);
        registerGoal(storeGoal);

        LoadGDistGoal<P> loadGoal = new LoadGDistGoal<>(project, loadKey, storeGoal);
        registerGoal(loadGoal);

        registerGoal(new GDistDBInfoGoal<>(project, dbInfoKey,
                project.getOutputFile(dbInfoKey.getName(), GSFileType.CSV, false), loadDBGoal, loadGoal, setupGoal));

        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapTransfGoal = (ObjectGoal<Map<String, StreamingResourceStream>, P>) getGoal(GSGoalKey.FASTQ_MAP_TRANSFORM);
        FastqDownloadsGoal<P> fastqDownloadsGoal = (FastqDownloadsGoal<P>) getGoal(GSGoalKey.FASTQ_DOWNLOAD);
        GDistMatchResultGoal<P> matchResGoal = new GDistMatchResultGoal<>(project, matchResKey, fastqMapTransfGoal,
                loadDBGoal, getExecutionContext(project), loadGoal, setupGoal, fastqDownloadsGoal);
        registerGoal(matchResGoal);

        GDistMatchGoal<P> matchGoal = new GDistMatchGoal<>(project, matchKey, fastqMapTransfGoal,
                (ObjectGoal<Map<String, MatchingResult>, P>) matchResGoal, setupGoal);
        registerGoal(matchGoal);
        return storeGoal;
    }
}
