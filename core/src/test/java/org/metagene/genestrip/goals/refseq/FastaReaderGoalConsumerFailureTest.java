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
package org.metagene.genestrip.goals.refseq;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.fail;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.DefaultExecutionContext;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * A failure in a consumer thread must fail the pass. It used to be lost when it ended the last file of
 * the pass: the consumer counted the file as done before its exception reached the list of throwables,
 * the waiting main thread saw nothing left to do and cleared that list unchecked, and the pass reported
 * success with nothing read.
 */
public class FastaReaderGoalConsumerFailureTest {
    private static final TaxTree.TaxIdNode NODE = new TaxTree.TaxIdNode("9606");

    /** A reader that fails on every contig. */
    private static final class FailingReader extends AbstractRefSeqFastaReader {
        FailingReader(Set<TaxTree.TaxIdNode> taxNodes, StringLong2DigitTrie contigsPerTaxid) {
            super(4096, taxNodes, null, 31, 1, false, contigsPerTaxid);
        }

        @Override
        protected void infoLine() {
            super.infoLine();
            throw new IllegalStateException("failing reader");
        }

        @Override
        protected void dataLine() {
        }
    }

    private static final class FailingGoal extends FastaReaderGoal<Integer, GSProject> {
        @SuppressWarnings("unchecked")
        FailingGoal(GSProject project, ExecutionContext bundle,
                    ObjectGoal<Map<File, TaxTree.TaxIdNode>, GSProject> additionalGoal) {
            super(project, GSGoalKey.FILLSIZE, bundle, constant(project, GSGoalKey.CATEGORIES,
                            Collections.<org.metagene.genestrip.refseq.RefSeqCategory>emptySet()),
                    constant(project, GSGoalKey.TAXNODES, new TaxNodeSelection(
                            Collections.<TaxTree.TaxIdNode>emptySet(), Collections.<TaxTree.TaxIdNode>emptySet())),
                    null, additionalGoal, false);
        }

        @Override
        protected AbstractRefSeqFastaReader createFastaReader(
                AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            return new FailingReader(Collections.singleton(NODE), contigsPerTaxid);
        }

        @Override
        protected void doMakeThis() {
            try {
                readFastas();
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
            set(0);
        }
    }

    private static <T> ObjectGoal<T, GSProject> constant(GSProject project, GSGoalKey key, T value) {
        return new ObjectGoal<T, GSProject>(project, key) {
            @Override
            protected void doMakeThis() {
                set(value);
            }
        };
    }

    @Test
    public void aFailingConsumerFailsThePass() throws IOException {
        File dir = Files.createTempDirectory("fastareaderfail").toFile();
        dir.deleteOnExit();
        Map<File, TaxTree.TaxIdNode> fastas = new LinkedHashMap<>();
        File fasta = new File(dir, "g.fna");
        Files.write(fasta.toPath(), ">g test\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n".getBytes(StandardCharsets.UTF_8));
        fastas.put(fasta, NODE);

        GSProject project = new GSProject(new GSCommon(dir), "test", null, null, null, null, null,
                null, null, null, null, false);
        project.initConfigParam(GSConfigKey.PROGRESS_BAR, false);
        // Repeated, since the loss depended on which thread got there first.
        for (int i = 0; i < 20; i++) {
            ExecutionContext bundle = new DefaultExecutionContext(null, 2, 1000000);
            FailingGoal goal = new FailingGoal(project, bundle, constant(project, GSGoalKey.ADD_FASTAS, fastas));
            try {
                goal.make();
                fail("run " + i + ": the pass reported success although its consumer failed");
            } catch (RuntimeException e) {
                Throwable cause = e;
                while (cause.getCause() != null && !(cause instanceof IllegalStateException)) {
                    cause = cause.getCause();
                }
                assertEquals("failing reader", cause.getMessage());
            }
        }
    }
}
