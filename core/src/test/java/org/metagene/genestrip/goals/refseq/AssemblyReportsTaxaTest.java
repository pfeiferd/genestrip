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
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.metagene.genestrip.APITest;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AssemblyReports;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * Tests that only the assembly reports of the project's taxa are wanted, unless a maker asks for those
 * of all taxa.
 */
public class AssemblyReportsTaxaTest {
	@Rule
	public TemporaryFolder tmp = new TemporaryFolder();

	// A summary row: the columns the reader looks at are 4 (refseq_category), 5 (taxid), 10 and 11
	// (assembly level and release type), 19 (ftp_path) and 24 (group).
	private static String row(String accession, int taxId, String group) {
		String[] f = new String[25];
		for (int i = 0; i < f.length; i++) {
			f[i] = "na";
		}
		f[0] = accession;
		f[4] = "na";
		f[5] = Integer.toString(taxId);
		f[10] = "latest";
		f[11] = "Complete Genome";
		f[19] = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/000/000/" + accession + "_x/";
		f[24] = group;
		return String.join("\t", f);
	}

	@SuppressWarnings("unchecked")
	private List<Integer> wantedTaxIds(boolean allTaxa) throws Exception {
		File summary = tmp.newFile("summary" + allTaxa + ".txt");
		Files.write(summary.toPath(), String.join("\n",
				"# header",
				row("GCF_000000001.1", 10804, "viral"), // selected in human_virus
				row("GCF_000000002.1", 562, "viral"), // E. coli: not one of the project's taxa
				row("GCF_000000003.1", 999999999, "viral")) // unknown to the taxonomy: kept
				.concat("\n").getBytes());
		GSProject project = new GSProject(new GSCommon(APITest.getBaseDir()), "human_virus", true);
		GSMaker<GSProject> maker = new GSMaker<>(project);
		File releaseNumber = tmp.newFile("RELEASE_NUMBER" + allTaxa);
		Files.write(releaseNumber.toPath(), "236\n".getBytes());
		// Both files there, so that making the goal fetches nothing.
		RefSeqRNumDownloadGoal<GSProject> releaseGoal = new RefSeqRNumDownloadGoal<GSProject>(project,
				GSGoalKey.REFSEQRELEASE) {
			@Override
			public File getAssemblySummaryFile() {
				return summary;
			}

			@Override
			public List<File> getFiles() {
				return Arrays.asList(releaseNumber, summary);
			}
		};
		AssemblyReportsDownloadGoal<GSProject> goal = new AssemblyReportsDownloadGoal<>(project,
				GSGoalKey.ASSEMBLY_REPORTS, (ObjectGoal<Set<RefSeqCategory>, GSProject>) maker.getGoal(GSGoalKey.CATEGORIES),
				(ObjectGoal<TaxTree, GSProject>) maker.getGoal(GSGoalKey.TAXTREE),
				(ObjectGoal<TaxNodeSelection, GSProject>) maker.getGoal(GSGoalKey.TAXNODES), allTaxa, releaseGoal);
		List<Integer> taxIds = new ArrayList<>();
		for (AssemblyReports.Entry e : goal.getEntries()) {
			taxIds.add(e.getTaxId());
		}
		maker.dumpAll();
		return taxIds;
	}

	@Test
	public void testOnlyTheProjectsTaxa() throws Exception {
		assertEquals(List.of(10804, 999999999), wantedTaxIds(false));
	}

	@Test
	public void testAllTaxa() throws Exception {
		assertEquals(List.of(10804, 562, 999999999), wantedTaxIds(true));
	}
}
