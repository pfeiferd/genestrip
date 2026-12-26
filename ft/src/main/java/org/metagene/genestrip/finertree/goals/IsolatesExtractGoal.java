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

import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.goals.refseq.ExtractRefSeqFastasGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * Extracts, as {@code extractrefseqfasta} does, only the contigs of the genomes below the hooks of isolates
 * (the tax ids of the lines {@code <id>?<taxid>} of {@code additional.txt}), not the isolates themselves:
 * the genomes {@link IsolatesSplitGoal} reads beside the isolates' own files.
 *
 * @param <P> the project type
 */
public class IsolatesExtractGoal<P extends GSProject> extends ExtractRefSeqFastasGoal<P> {
    private Set<String> hooks;

    /**
     * Creates the goal; the parameters are those of {@link ExtractRefSeqFastasGoal}.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context
     * @param categoriesGoal   the goal of the categories
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param fnaFilesGoal     the goal of the RefSeq files
     * @param additionalGoal   the goal of the additional fasta files
     * @param accessionMapGoal the goal of the accession map
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public IsolatesExtractGoal(P project, GoalKey key, ExecutionContext bundle,
                               ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                               ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                               ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                               ObjectGoal<AccessionMap, P> accessionMapGoal, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal, deps);
    }

    @Override
    protected void doMakeThis() {
        try {
            hooks = readHooks();
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        if (hooks.isEmpty()) {
            // Nothing to extract: no pass over the RefSeq files.
            hooks = null;
            set(new HashMap<>());
            return;
        }
        try {
            super.doMakeThis();
        } finally {
            hooks = null;
        }
    }

    /**
     * Returns the tax ids of the hooks of isolates in {@code additional.txt}.
     *
     * @return the tax ids
     * @throws IOException if the file cannot be read
     */
    protected Set<String> readHooks() throws IOException {
        Set<String> res = new HashSet<>();
        File additional = getProject().getAdditionalFile();
        if (additional.exists()) {
            try (CSVParser parser = AdditionalFastasGoal.FORMAT.parse(new InputStreamReader(
                    StreamProvider.getInputStreamForFile(additional), StandardCharsets.UTF_8))) {
                for (CSVRecord record : parser) {
                    String field = record.get(0);
                    int mark = field.indexOf(AdditionalFastasGoal.ISOLATE_MARK);
                    if (mark >= 0) {
                        res.add(field.substring(mark + 1));
                    }
                }
            }
        }
        return res;
    }

    @Override
    protected boolean isExtracted(String name, TaxTree.TaxIdNode node) {
        boolean belowHook = false;
        for (TaxTree.TaxIdNode n = node; n != null; n = n.getParent()) {
            if (n.getRankOrdinal() == Rank.ISOLATES.ordinal()) {
                // An isolate: read from its own files.
                return false;
            }
            if (hooks.contains(n.getTaxId())) {
                belowHook = true;
            }
        }
        return belowHook;
    }
}
