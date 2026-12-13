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
package org.metagene.genestrip.refseq;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.List;
import java.util.Set;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;

/** Tests reading the assembly summary and the assembly reports that tie assemblies to their sequences. */
public class AssemblyReportsTest {
	@Rule
	public TemporaryFolder tmp = new TemporaryFolder();

	private static String row(String acc, String ref, String taxid, String version, String level, String group) {
		String[] f = new String[38];
		Arrays.fill(f, "na");
		f[0] = acc;
		f[4] = ref;
		f[5] = taxid;
		f[6] = taxid;
		f[10] = version;
		f[11] = level;
		// The summary writes the directory with a slash at the end.
		f[19] = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/000/001/" + acc + "_ASM1v1/";
		f[24] = group;
		return String.join("\t", f);
	}

	@Test
	public void testReadSummary() throws Exception {
		File summary = tmp.newFile("assembly_summary_refseq.txt");
		Files.write(summary.toPath(), Arrays.asList("##  comment", "#assembly_accession\t...",
				row("GCF_1.1", "reference genome", "562", "latest", "Complete Genome", "bacteria"),
				row("GCF_2.1", "na", "562", "latest", "Chromosome", "bacteria"),
				row("GCF_3.1", "na", "562", "latest", "Contig", "bacteria"),
				row("GCF_4.1", "na", "10239", "latest", "Complete Genome", "viral")), StandardCharsets.UTF_8);

		List<AssemblyReports.Entry> complete = AssemblyReports.readSummary(summary, AssemblyInfo.COMPLETE_ONLY,
				AssemblyReports.summaryGroups(EnumSet.of(RefSeqCategory.BACTERIA)));
		assertEquals("one complete bacterium", 1, complete.size());
		AssemblyReports.Entry e = complete.get(0);
		assertEquals("the trailing slash is not part of the name", "GCF_1.1_ASM1v1_assembly_report.txt",
				e.getReportFileName());
		assertTrue(e.isReference());
		assertEquals(562, e.getTaxId());
		assertEquals(AssemblyQuality.COMPLETE_LATEST, e.getLevel());

		assertEquals("chromosome level as well", 2, AssemblyReports.readSummary(summary,
				AssemblyInfo.COMPLETE_OR_CHROMOSOME, AssemblyReports.summaryGroups(EnumSet.of(RefSeqCategory.BACTERIA))).size());
		assertEquals("all groups", 2, AssemblyReports.readSummary(summary, AssemblyInfo.COMPLETE_ONLY, null).size());
	}

	@Test
	public void testSummaryGroups() {
		Set<String> plasmid = AssemblyReports.summaryGroups(EnumSet.of(RefSeqCategory.PLASMID));
		assertTrue(plasmid.contains("bacteria") && plasmid.contains("archaea"));
		assertNull("complete may hold anything", AssemblyReports.summaryGroups(EnumSet.of(RefSeqCategory.COMPLETE)));
	}

	@Test
	public void testReadRefSeqAccessions() throws Exception {
		File report = tmp.newFile("r.txt");
		Files.write(report.toPath(), Arrays.asList("# Assembly name:  ASM1v1",
				"# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name",
				"ANONYMOUS\tassembled-molecule\tna\tChromosome\tCP000001.1\t=\tNZ_CP000001.1\tPrimary Assembly\t5000000\tna",
				"p1\tassembled-molecule\tp1\tPlasmid\tCP000002.1\t=\tNZ_CP000002.1\tPrimary Assembly\t100000\tna",
				"x\tunplaced-scaffold\tna\tna\tXX000003.1\t<>\tna\tPrimary Assembly\t500\tna"), StandardCharsets.UTF_8);
		assertEquals(Arrays.asList("NZ_CP000001.1", "NZ_CP000002.1"), AssemblyReports.readRefSeqAccessions(report));

		File marker = tmp.newFile("m.txt");
		Files.write(marker.toPath(), Arrays.asList(AssemblyReports.MISSING_MARKER), StandardCharsets.US_ASCII);
		assertTrue(AssemblyReports.readRefSeqAccessions(marker).isEmpty());
		assertTrue(AssemblyReports.readRefSeqAccessions(new File(tmp.getRoot(), "absent.txt")).isEmpty());
	}
}
