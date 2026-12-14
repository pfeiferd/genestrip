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
import java.io.IOException;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.metagene.genestrip.APITest;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.FileGoal;

/**
 * Tests that RefSeq's assembly summary is stored under the installed release, so that a new release
 * number asks for a new summary as it asks for a new catalog.
 */
public class RefSeqAssemblySummaryGoalTest {
	@Rule
	public TemporaryFolder tmp = new TemporaryFolder();

	private RefSeqAssemblySummaryGoal<GSProject> goalFor(String release) throws Exception {
		File releaseFile = tmp.newFile("RELEASE_NUMBER_" + release);
		Files.write(releaseFile.toPath(), (release + "\n").getBytes());
		GSProject project = new GSProject(new GSCommon(APITest.getBaseDir()), "human_virus", true);
		FileGoal<GSProject> releaseNumberGoal = new FileGoal<GSProject>(project, GSGoalKey.REFSEQRELEASE) {
			@Override
			public List<File> getFiles() {
				return Collections.singletonList(releaseFile);
			}

			@Override
			protected void makeFile(File file) throws IOException {
			}
		};
		return new RefSeqAssemblySummaryGoal<>(project, GSGoalKey.ASSEMBLY_SUMMARY, releaseNumberGoal);
	}

	@Test
	public void testSummaryLiesUnderTheRelease() throws Exception {
		File f236 = goalFor("236").getFile();
		assertEquals("assembly_summary_refseq.txt", f236.getName());
		assertEquals("release236", f236.getParentFile().getName());
		assertEquals("a new release, a new place", "release237", goalFor("237").getFile().getParentFile().getName());
	}
}
