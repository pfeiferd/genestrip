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
package org.metagene.genestrip.gdist.goals;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.GDistGoalKey;
import org.metagene.genestrip.gdist.GDistMaker;
import org.metagene.genestrip.gdist.GDistProject;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.store.Database;

import it.unimi.dsi.fastutil.objects.Object2LongMap;

/**
 * Finds primer pairs for three viruses of the sample project {@code human_virus} and checks the fastq
 * files of the goal {@code primer}.
 */
public class PrimerGoalTest {
	@Test
	public void testPrimerGoal() throws IOException {
		// The project gets a base directory of its own, with the configuration of the release's
		// `human_virus'. The common folder is the release's, since re-fetching the RefSeq catalogue and
		// the viral genomes for a test would cost gigabytes.
		File data = dataDir();
		File releaseCommon = new File(data, "common");
		File base = Files.createTempDirectory("primer").toFile();
		GSCommon config = new GSCommon(base) {
			@Override
			public File getCommonDir() {
				return releaseCommon;
			}
		};
		String[] taxids = new String[] { "64320", "12637", "11053" };
		GDistProject project = new GDistProject(config, "human_virus", null, null, null, null, null, null, null,
				null, null, false);
		for (File dir : new File[] { project.getProjectDir(), project.getFastaDir(), project.getFastqDir(),
				project.getDBDir(), project.getKrakenOutDir(), project.getResultsDir(), project.getLogDir(),
				project.getFastqResDir() }) {
			dir.mkdirs();
		}
		File releaseProject = new File(data, "projects/human_virus");
		for (String name : new String[] { "taxids.txt", "categories.txt" }) {
			Files.copy(new File(releaseProject, name).toPath(), new File(project.getProjectDir(), name).toPath());
		}
		// Left at its default, which is to compress, so that the test shows primer does not.
		project.initConfigParam(GSConfigKey.TAX_IDS, Arrays.asList(taxids));
		project.initConfigParam(GDistConfigKey.PRIMER_COUNT, 5);

		GDistMaker<GDistProject> maker = new GDistMaker<>(project);
		@SuppressWarnings("unchecked")
		ObjectGoal<Database, GDistProject> storeGoal = (ObjectGoal<Database, GDistProject>) maker
				.getGoal(GSGoalKey.LOAD_DB);
		Object2LongMap<String> stats = storeGoal.get().getStats();

		PrimerGoal<?> goal = (PrimerGoal<?>) maker.getGoal(GDistGoalKey.PRIMER);
		goal.cleanThis();
		goal.make();
		for (String taxid : taxids) {
			assertTrue(taxid, stats.getLong(taxid) > 0);
			File file = goal.getOutputFile(taxid);
			assertTrue(file.getName(), file.getName().contains("_primer_") && file.getName().endsWith(".fastq"));
			List<String> lines = Files.readAllLines(file.toPath());
			// Two reads of four lines per pair; a viral genome of some ten thousand bases has at least one.
			int pairs = lines.size() / 8;
			assertEquals(8 * pairs, lines.size());
			assertTrue(taxid, pairs >= 1 && pairs <= 5);
			for (int i = 0; i < lines.size(); i += 8) {
				String forward = lines.get(i);
				String reverse = lines.get(i + 4);
				assertTrue(forward, forward.contains(":" + taxid + ":") && forward.contains(" primer=forward"));
				assertTrue(reverse, reverse.contains(":" + taxid + ":") && reverse.contains(" primer=reverse"));
				int amplicon = Integer.parseInt(forward.replaceAll(".* amplicon=([0-9]+).*", "$1"));
				assertTrue(forward, amplicon >= 80 && amplicon <= 300);
			}
			// Every primer is a k-mer of the tax id: matched against the database, all of them hit it.
			MatchingResult result = maker.cleanMatch(false, taxid, file.toString());
			assertEquals(2 * pairs, result.getTaxid2Stats().get(taxid).getKMers());
		}
		maker.dumpAll();
	}

	// The data directory of the Genestrip project, as in the tests of core.
	private static File dataDir() {
		String dir = System.getProperty("maven.multiModuleProjectDirectory");
		return new File(dir != null ? new File(dir) : new File("."), "data");
	}
}
