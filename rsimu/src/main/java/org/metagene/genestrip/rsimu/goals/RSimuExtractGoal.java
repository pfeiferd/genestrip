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
package org.metagene.genestrip.rsimu.goals;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.refseq.ExtractRefSeqFastasGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * Extracts, as {@code extractrefseqfasta} does, the contigs of the genomes of the sample plan only,
 * each to a file of its own in the project's {@code fasta} directory. A contig belongs to a genome of the
 * plan if the genome key of its accession names a genome node of the plan, or, where a taxon has one
 * genome only and the node is named by the taxon, its tax node does.
 *
 * @param <P> the project type
 */
public class RSimuExtractGoal<P extends GSProject> extends ExtractRefSeqFastasGoal<P> {
    private final ObjectGoal<SamplePlan, P> planGoal;
    private final ObjectGoal<Database, P> storeGoal;
    // The names of the genome nodes of the plan, set before the pass.
    private Set<String> wanted;

    /**
     * Creates the goal; the parameters are those of {@link ExtractRefSeqFastasGoal}, and two more.
     *
     * @param project          the project
     * @param key              the goal key
     * @param bundle           the execution context
     * @param categoriesGoal   the goal of the RefSeq categories
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param fnaFilesGoal     the goal of the RefSeq release files
     * @param additionalGoal   the goal of the additional fasta files with their tax nodes
     * @param accessionMapGoal the goal of the accession map
     * @param planGoal         the goal of the sample plan
     * @param storeGoal        the goal loading the database, whose genome nodes the plan names
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public RSimuExtractGoal(P project, GoalKey key, ExecutionContext bundle,
                            ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                            ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                            ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                            ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<SamplePlan, P> planGoal,
                            ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                Goal.append(deps, planGoal, storeGoal));
        this.planGoal = planGoal;
        this.storeGoal = storeGoal;
    }

    @Override
    protected void doMakeThis() {
        SamplePlan plan = planGoal.get();
        SmallTaxTree tree = storeGoal.get().getTaxTree();
        Set<String> names = new HashSet<>();
        for (String sample : plan.getSamples()) {
            for (SamplePlan.Genome genome : plan.getGenomes(sample, tree)) {
                names.add(genome.getNode().getName());
            }
        }
        wanted = names;
        super.doMakeThis();
    }

    @Override
    protected boolean isExtracted(String name, TaxTree.TaxIdNode node) {
        byte[] bytes = name.getBytes(StandardCharsets.US_ASCII);
        String key = new String(bytes, 0, GenomeKeyTrie.genomeKeyLength(bytes, 0, bytes.length),
                StandardCharsets.US_ASCII);
        return wanted.contains(key) || wanted.contains(node.getTaxId());
    }
}
