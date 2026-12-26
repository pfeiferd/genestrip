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
import org.metagene.genestrip.finertree.index.KMerIndexBits;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.gdist.GDistGoalKey;
import org.metagene.genestrip.gdist.goals.GDistMatchGoal;
import org.metagene.genestrip.gdist.goals.StoreGDistGoal;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.gdist.store.GDistLayout;
import org.metagene.genestrip.rsimu.goals.RSimuCarriersGoal;
import org.metagene.genestrip.rsimu.goals.RSimuSigmaGoal;
import org.metagene.genestrip.rsimu.goals.RSimuExtractGoal;
import org.metagene.genestrip.rsimu.goals.RSimuMatchResultGoal;
import org.metagene.genestrip.rsimu.goals.RSimuPlanGoal;
import org.metagene.genestrip.rsimu.goals.RSimuSamplesGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.goals.FastqMapGoal;
import org.metagene.genestrip.goals.FastqMapTransformGoal;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.io.StreamingResourceStream;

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
        // The database before FT refines it, as gdist and the k-mer index of FT take it: with
        // ft.isolatesSplit the one ftisolatesplit makes, else that of loaddb.
        ObjectGoal<Database, P> loadDBGoal = (ObjectGoal<Database, P>) getGoal(FTGoalKey.ISOLATES_SPLIT);
        RSimuPlanGoal<P> planGoal = new RSimuPlanGoal<>(project, RSimuGoalKey.RS_PLAN, setupGoal);
        registerGoal(planGoal);
        // The genomes are drawn from the contigs that the extraction of Genestrip writes to the fasta
        // directory, with the selection of the database, for the genomes of the plan only. The tax tree is
        // a dependency so that it is not dropped before the pass, as for gdist's layout.
        RSimuExtractGoal<P> extractGoal = new RSimuExtractGoal<>(project, RSimuGoalKey.RS_EXTRACT,
                getExecutionContext(project), (ObjectGoal<Set<RefSeqCategory>, P>) getGoal(GSGoalKey.CATEGORIES),
                (ObjectGoal<TaxNodeSelection, P>) getGoal(GSGoalKey.TAXNODES),
                (RefSeqFnaFilesDownloadGoal) getGoal(GSGoalKey.REFSEQFNA),
                (ObjectGoal<Map<File, TaxTree.TaxIdNode>, P>) getGoal(GSGoalKey.ADD_FASTAS),
                (ObjectGoal<AccessionMap, P>) getGoal(GSGoalKey.ACCMAP), planGoal, loadDBGoal, setupGoal,
                getGoal(GSGoalKey.TAXTREE));
        registerGoal(extractGoal);
        RSimuSamplesGoal<P> samplesGoal = new RSimuSamplesGoal<>(project, RSimuGoalKey.RS_SAMPLES, planGoal,
                loadDBGoal, extractGoal, setupGoal);
        registerGoal(samplesGoal);
        // The samples are matched as gdmatch matches, with the genomes their plan holds out. Genestrip's
        // fastq map goals read them from the map file rssamples writes (see RSimuProject.getFastqMapFile()).
        // These are instances of their own, which depend on rssamples, so that the samples are drawn before
        // the map is read - also where the match goal reads the map to list its files.
        FastqMapGoal<P> samplesMapGoal = new FastqMapGoal<>(project, RSimuGoalKey.RS_FASTQ_MAP, true, samplesGoal,
                setupGoal);
        registerGoal(samplesMapGoal);
        ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal = new FastqMapTransformGoal<>(project,
                RSimuGoalKey.RS_FASTQ_MAP_TRANSFORM, true, samplesMapGoal, setupGoal);
        registerGoal(fastqMapGoal);
        RSimuCarriersGoal<P> carriersGoal = new RSimuCarriersGoal<>(project, RSimuGoalKey.RS_CARRIERS, planGoal,
                samplesGoal, getExecutionContext(project),
                (ObjectGoal<Set<RefSeqCategory>, P>) getGoal(GSGoalKey.CATEGORIES),
                (ObjectGoal<TaxNodeSelection, P>) getGoal(GSGoalKey.TAXNODES),
                (RefSeqFnaFilesDownloadGoal) getGoal(GSGoalKey.REFSEQFNA),
                (ObjectGoal<Map<File, TaxTree.TaxIdNode>, P>) getGoal(GSGoalKey.ADD_FASTAS),
                (ObjectGoal<AccessionMap, P>) getGoal(GSGoalKey.ACCMAP), loadDBGoal,
                (ObjectGoal<GDistLayout, P>) getGoal(GDistGoalKey.GD_LAYOUT),
                (ObjectGoal<GDistData, P>) getGoal(GDistGoalKey.LOAD_GD), setupGoal, getGoal(GSGoalKey.TAXTREE));
        registerGoal(carriersGoal);
        RSimuMatchResultGoal<P> matchResGoal = new RSimuMatchResultGoal<>(project, RSimuGoalKey.RS_MATCHRES,
                fastqMapGoal, loadDBGoal, getExecutionContext(project),
                (ObjectGoal<GDistData, P>) getGoal(GDistGoalKey.LOAD_GD),
                (ObjectGoal<ProbFilter, P>) getGoal(FTGoalKey.LOAD_KMER_INDEX),
                (ObjectGoal<KMerIndexBits, P>) getGoal(FTGoalKey.LOAD_KMER_INDEX_BITS),
                carriersGoal, planGoal, setupGoal);
        registerGoal(matchResGoal);
        registerGoal(new RSimuSigmaGoal<>(project, RSimuGoalKey.RS_SIGMA, planGoal, loadDBGoal, samplesGoal,
                carriersGoal, setupGoal));
        registerGoal(new GDistMatchGoal<>(project, RSimuGoalKey.RS_MATCH, fastqMapGoal, matchResGoal,
                (StoreGDistGoal<P>) getGoal(GDistGoalKey.GD_DB), loadDBGoal, setupGoal));
    }
}
