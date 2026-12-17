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
package org.metagene.genestrip.goals;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Map;

import org.junit.Test;
import org.metagene.genestrip.APITest;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Checks that {@code match} matches only the keys of the fastq map whose CSV file is missing.
 */
public class MissingMatchesFastqMapGoalTest {
	@Test
	public void testOnlyMissingKeysAreMatched() throws IOException {
		File baseDir = APITest.getBaseDir();
		File fastq = new File(baseDir, "projects/human_virus/fastq/sample.fastq.gz");
		File csvDir = Files.createTempDirectory("missingmatches").toFile();
		File mapFile = new File(csvDir, "map.txt");
		Files.write(mapFile.toPath(), ("a " + fastq.getAbsolutePath() + "\nb " + fastq.getAbsolutePath() + "\n")
				.getBytes(StandardCharsets.UTF_8));

		// First run: both keys are matched.
		GSMaker<GSProject> maker = createMaker(baseDir, mapFile, csvDir);
		assertEquals(2, reducedMap(maker).size());
		Goal<GSProject> firstMatchGoal = maker.getGoal(GSGoalKey.MATCH);
		firstMatchGoal.make();
		GSProject project = firstMatchGoal.getProject();
		File a = project.getMatchFile(GSGoalKey.MATCH, "a");
		File b = project.getMatchFile(GSGoalKey.MATCH, "b");
		assertTrue(a.length() > 0);
		assertTrue(b.length() > 0);
		maker.dumpAll();

		// Second run with a's CSV file gone: only a is matched, b's file stays as it is.
		long bModified = b.lastModified();
		assertTrue(a.delete());
		maker = createMaker(baseDir, mapFile, csvDir);
		Map<String, StreamingResourceStream> reduced = reducedMap(maker);
		assertEquals(1, reduced.size());
		assertTrue(reduced.containsKey("a"));
		maker.getGoal(GSGoalKey.MATCH).make();
		assertTrue(a.length() > 0);
		assertEquals(bModified, b.lastModified());
		maker.dumpAll();

		// Third run with both files there: nothing is left to match.
		maker = createMaker(baseDir, mapFile, csvDir);
		assertTrue(reducedMap(maker).isEmpty());
		Goal<GSProject> matchGoal = maker.getGoal(GSGoalKey.MATCH);
		assertTrue(matchGoal.isMade());
		maker.dumpAll();

		for (File file : csvDir.listFiles()) {
			assertTrue(file.delete());
		}
		assertTrue(csvDir.delete());
		assertFalse(csvDir.exists());
	}

	private static GSMaker<GSProject> createMaker(File baseDir, File mapFile, File csvDir) throws IOException {
		GSProject project = new GSProject(new GSCommon(baseDir), "human_virus", null, null, mapFile.toString(),
				csvDir, null, null, null, null, null, false);
		return new GSMaker<>(project);
	}

	@SuppressWarnings("unchecked")
	private static Map<String, StreamingResourceStream> reducedMap(GSMaker<GSProject> maker) {
		return ((ObjectGoal<Map<String, StreamingResourceStream>, GSProject>) maker.getGoal(GSGoalKey.MATCHMAP)).get();
	}
}
