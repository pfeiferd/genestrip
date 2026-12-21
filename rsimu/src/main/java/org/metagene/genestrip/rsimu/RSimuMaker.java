/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu;

import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.gdist.GDistMaker;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.gdist.GDistGoalKey;
import org.metagene.genestrip.gdist.goals.GDistMatchGoal;
import org.metagene.genestrip.gdist.goals.StoreGDistGoal;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.rsimu.goals.RSimuFastqMapGoal;
import org.metagene.genestrip.rsimu.goals.RSimuMatchResultGoal;
import org.metagene.genestrip.rsimu.goals.RSimuGenomesGoal;
import org.metagene.genestrip.rsimu.goals.RSimuSamplesGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.util.Map;
import java.util.Set;

/**
 * Creates the goals of rsimu beside those of gdist.
 *
 * @param <P> the project type
 */
public class RSimuMaker<P extends RSimuProject> extends GDistMaker<P> {
    /**
     * Creates the maker.
     *
     * @param project the project
     */
    public RSimuMaker(P project) {
        super(project);
    }

    @Override
    protected void createGoals() {
        super.createGoals();
        P project = getProject();
        Goal<P> setupGoal = getGoal(GSGoalKey.SETUP);
        ObjectGoal<Database, P> loadDBGoal = (ObjectGoal<Database, P>) getGoal(GSGoalKey.LOAD_DB);
        RSimuGenomesGoal<P> genomesGoal = new RSimuGenomesGoal<>(project, RSimuGoalKey.RS_GENOMES,
                getExecutionContext(project), (ObjectGoal<Set<RefSeqCategory>, P>) getGoal(GSGoalKey.CATEGORIES),
                (ObjectGoal<TaxNodeSelection, P>) getGoal(GSGoalKey.TAXNODES),
                (RefSeqFnaFilesDownloadGoal) getGoal(GSGoalKey.REFSEQFNA),
                (ObjectGoal<Map<File, TaxTree.TaxIdNode>, P>) getGoal(GSGoalKey.ADD_FASTAS),
                (ObjectGoal<AccessionMap, P>) getGoal(GSGoalKey.ACCMAP), loadDBGoal, setupGoal);
        registerGoal(genomesGoal);
        RSimuSamplesGoal<P> samplesGoal = new RSimuSamplesGoal<>(project, RSimuGoalKey.RS_SAMPLES, loadDBGoal,
                genomesGoal, setupGoal);
        registerGoal(samplesGoal);
        // The samples are matched as gdmatch matches, with the genomes their plan holds out.
        RSimuFastqMapGoal<P> fastqMapGoal = new RSimuFastqMapGoal<>(project, RSimuGoalKey.RS_FASTQMAP, samplesGoal);
        registerGoal(fastqMapGoal);
        RSimuMatchResultGoal<P> matchResGoal = new RSimuMatchResultGoal<>(project, RSimuGoalKey.RS_MATCHRES,
                fastqMapGoal, loadDBGoal, getExecutionContext(project),
                (ObjectGoal<GDistData, P>) getGoal(GDistGoalKey.LOAD_GD),
                (ObjectGoal<ProbFilter, P>) getGoal(FTGoalKey.LOAD_KMER_INDEX), samplesGoal, setupGoal);
        registerGoal(matchResGoal);
        registerGoal(new GDistMatchGoal<>(project, RSimuGoalKey.RS_MATCH, fastqMapGoal, matchResGoal,
                (StoreGDistGoal<P>) getGoal(GDistGoalKey.GD_DB), loadDBGoal, setupGoal));
    }
}
