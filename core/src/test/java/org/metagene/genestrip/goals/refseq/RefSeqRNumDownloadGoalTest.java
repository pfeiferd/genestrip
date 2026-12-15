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

import java.io.File;
import java.util.Arrays;

import org.junit.Test;
import org.metagene.genestrip.APITest;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSProject;

/**
 * Tests that the release goal fetches RefSeq's assembly summary together with the release number, from
 * where each of them lies on the server, so that a new release number comes with a new summary.
 */
public class RefSeqRNumDownloadGoalTest {
	@Test
	public void testReleaseNumberAndSummary() throws Exception {
		GSProject project = new GSProject(new GSCommon(APITest.getBaseDir()), "human_virus", true);
		RefSeqRNumDownloadGoal<GSProject> goal = new RefSeqRNumDownloadGoal<>(project, GSGoalKey.REFSEQRELEASE);
		File dir = project.getCommon().getRefSeqDir();
		File releaseNumber = new File(dir, "RELEASE_NUMBER");
		File summary = new File(dir, "assembly_summary_refseq.txt");

		assertEquals("the release number stays the goal's file", releaseNumber, goal.getFile());
		assertEquals(summary, goal.getAssemblySummaryFile());
		assertEquals("fetched and cleaned together", Arrays.asList(releaseNumber, summary), goal.getFiles());
		assertEquals("https://ftp.ncbi.nlm.nih.gov/refseq/release/RELEASE_NUMBER", goal.buildHttpURL(releaseNumber));
		assertEquals("https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt",
				goal.buildHttpURL(summary));
	}
}
