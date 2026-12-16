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
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.AdapterFastaGoal;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.util.CGATLongBuffer;

/**
 * The k-mers of the adapter files that {@code additional.txt} names with {@code adapter} in place of the tax id are left
 * out of a database, as dusty ones are.
 */
public class AdapterFilterTest extends DBGoalTest {
	// The first 240 bases of dengue1.fasta: the adapter file is a piece of the genome, so that its
	// k-mers are surely in the database unless they are left out.
	private static final String ADAPTER = "AGTTGTTAGTCTACGTGGACCGACAAGAACAGTTTCGAATCGGAAGCTTGCTTAACGTAGTTCTAACAGTTTTTTATTAG"
			+ "AGAGCAGATCTCTGATGAACAACCAACGGAAAAAGACGGGTCGACCGTCTTTCAATATGCTGAAACGCGCGAGAAACCGC"
			+ "GTGTCAACTGTTTCACAGTTGGCGAAGAGATTCTCAAAAGGATTGCTTTCAGGCCAAGGACCCATGAAATTGGTGATGGC";

	private List<Long> kmers(String seq, int k) {
		CGATLongBuffer buffer = new CGATLongBuffer(k, -1);
		List<Long> res = new ArrayList<>();
		for (int i = 0; i < seq.length(); i++) {
			buffer.put((byte) seq.charAt(i));
			if (buffer.isFilled()) {
				res.add(buffer.getStandardKMer());
			}
		}
		return res;
	}

	private String reverseComplement(String seq) {
		StringBuilder sb = new StringBuilder();
		for (int i = seq.length() - 1; i >= 0; i--) {
			char c = seq.charAt(i);
			sb.append(c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : 'C');
		}
		return sb.toString();
	}

	@Test
	public void testAdapterKMers() throws IOException {
		File fasta = File.createTempFile("adapters", ".fa");
		fasta.deleteOnExit();
		// Two lines, so the k-mers across the line break must be there too.
		Files.write(fasta.toPath(), (">a1 some adapter\n" + ADAPTER.substring(0, 50) + "\n" + ADAPTER.substring(50, 90)
				+ "\n").getBytes(StandardCharsets.US_ASCII));
		AdapterKMers adapters = new AdapterKMers(Collections.singletonList(fasta), 31, false, Collections.emptyList());
		List<Long> expected = kmers(ADAPTER.substring(0, 90), 31);
		assertEquals(60, expected.size());
		assertEquals(60, adapters.size());
		for (long kmer : expected) {
			assertTrue(adapters.contains(kmer));
		}
		// The reverse complement has the same canonical k-mers.
		for (long kmer : kmers(reverseComplement(ADAPTER.substring(0, 90)), 31)) {
			assertTrue(adapters.contains(kmer));
		}
		for (long kmer : kmers(ADAPTER.substring(100, 200), 31)) {
			assertFalse(adapters.contains(kmer));
		}
	}

	@Test
	public void testAdapterExcludes() throws IOException {
		File fasta = File.createTempFile("adapters", ".fa");
		fasta.deleteOnExit();
		Files.write(fasta.toPath(), (">gnl|uv|NGB00007.1:1-45 some primer\n" + ADAPTER.substring(0, 60) + "\n"
				+ ">Rapid_adapter Porechop adapter\n" + ADAPTER.substring(100, 160) + "\n"
				+ ">kept adapter\n" + ADAPTER.substring(180, 240) + "\n").getBytes(StandardCharsets.US_ASCII));
		List<Long> first = kmers(ADAPTER.substring(0, 60), 31);
		List<Long> second = kmers(ADAPTER.substring(100, 160), 31);
		List<Long> third = kmers(ADAPTER.substring(180, 240), 31);

		// The UniVec entry by its accession, the Porechop entry by its name; a name no entry has is
		// reported.
		AdapterKMers adapters = new AdapterKMers(Collections.singletonList(fasta), 31, false,
				Arrays.asList("NGB00007.1", "Rapid_adapter", "Typo_adapter"));
		for (long kmer : first) {
			assertFalse(adapters.contains(kmer));
		}
		for (long kmer : second) {
			assertFalse(adapters.contains(kmer));
		}
		for (long kmer : third) {
			assertTrue(adapters.contains(kmer));
		}
		assertEquals(third.size(), adapters.size());
		assertEquals(Collections.singleton("Typo_adapter"), adapters.getUnmatchedExcludes());

		// The full first word and the last part with its range name the UniVec entry as well.
		for (String name : new String[] { "gnl|uv|NGB00007.1:1-45", "NGB00007.1:1-45" }) {
			adapters = new AdapterKMers(Collections.singletonList(fasta), 31, false, Collections.singletonList(name));
			assertFalse(adapters.contains(first.get(0)));
			assertTrue(adapters.getUnmatchedExcludes().isEmpty());
		}
	}

	@Test
	public void testFilterAdapters() throws IOException {
		String univec = ">gnl|uv|J02459.1:1-48502-49 Enterobacteria phage lambda\nACGT\nACGT\n"
				+ ">gnl|uv|NGB00747.1:1-70 Illumina TruSeq i5 index D501 adapter\nCCCC\nGGGG\n"
				+ ">gnl|uv|NGB00001.1:1-20 pUC19 sequencing primer\nTTTT\n"
				+ ">gnl|uv|J01636.1:1-7477 E.coli lactose operon with lacI, lacZ, lacY and lacA genes\nAAAA\n";
		ByteArrayOutputStream out = new ByteArrayOutputStream();
		AdapterFastaGoal<GSProject> goal = new AdapterFastaGoal<>(createProject("dengue1", null), GSGoalKey.ADAPTER_FASTA);
		int kept = goal.filterAdapters(new ByteArrayInputStream(univec.getBytes(StandardCharsets.US_ASCII)), out);
		assertEquals(2, kept);
		assertEquals(">gnl|uv|NGB00747.1:1-70 Illumina TruSeq i5 index D501 adapter\nCCCC\nGGGG\n"
				+ ">gnl|uv|NGB00001.1:1-20 pUC19 sequencing primer\nTTTT\n", out.toString(StandardCharsets.US_ASCII));
	}

	@Test
	public void testDatabaseLeavesOutAdapters() throws IOException {
		GSProject plain = createProject("dengue1", null);
		createProjectGoal(plain).make();
		GSMaker plainMaker = new GSMaker(plain);
		long plainKmers = fill(plainMaker).getStats().getLong(null);
		plainMaker.dumpAll();

		// The same project, with the adapter file added under the adapter tax id.
		GSProject project = createProject("dengue1adapter", null);
		project.getProjectDir().mkdirs();
		project.getFastaDir().mkdirs();
		File source = plain.getProjectDir();
		for (String name : new String[] { "taxids.txt", "categories.txt" }) {
			Files.copy(new File(source, name).toPath(), new File(project.getProjectDir(), name).toPath(),
					java.nio.file.StandardCopyOption.REPLACE_EXISTING);
		}
		Files.copy(new File(plain.getFastaDir(), "dengue1.fasta").toPath(),
				new File(project.getFastaDir(), "dengue1.fasta").toPath(), java.nio.file.StandardCopyOption.REPLACE_EXISTING);
		Files.write(new File(project.getFastaDir(), "adapters.fa").toPath(),
				(">adapter\n" + ADAPTER + "\n").getBytes(StandardCharsets.US_ASCII));
		Files.write(new File(project.getProjectDir(), "additional.txt").toPath(),
				("9606 dengue1.fasta\n" + AdditionalFastasGoal.ADAPTER_KEY + " adapters.fa\n")
						.getBytes(StandardCharsets.US_ASCII));

		GSMaker maker = new GSMaker(project);
		maker.getGoal(GSGoalKey.CLEAR).make();
		Database filled = fill(maker);
		List<Long> adapterKmers = kmers(ADAPTER, 31);
		long distinctAdapterKmers = adapterKmers.stream().distinct().count();
		assertEquals(plainKmers - distinctAdapterKmers, filled.getStats().getLong(null));
		for (long kmer : adapterKmers) {
			assertNull(filled.getKmerStore().getLong(kmer, null));
		}

		@SuppressWarnings("unchecked")
		ObjectGoal<Database, GSProject> dbGoal = (ObjectGoal<Database, GSProject>) maker.getGoal(GSGoalKey.UPDATE_DB);
		KMerStore<String> store = dbGoal.get().getKmerStore();
		for (long kmer : adapterKmers) {
			assertNull(store.getLong(kmer, null));
		}
		// The rest of the genome is still there.
		List<String> lines = Files.readAllLines(new File(project.getFastaDir(), "dengue1.fasta").toPath());
		String genome = String.join("", lines.subList(1, lines.size()));
		List<Long> rest = kmers(genome.substring(400, 600), 31);
		assertEquals(170, rest.size());
		for (long kmer : rest) {
			assertNotNull(store.getLong(kmer, null));
		}
		maker.dumpAll();
	}

	@Test
	public void testAdapterFastaFromUniVec() throws IOException {
		GSProject project = createProject("dengue1univec", null);
		project.getProjectDir().mkdirs();
		project.getFastaDir().mkdirs();
		GSProject plain = createProject("dengue1", null);
		createProjectGoal(plain).make();
		for (String name : new String[] { "taxids.txt", "categories.txt" }) {
			Files.copy(new File(plain.getProjectDir(), name).toPath(), new File(project.getProjectDir(), name).toPath(),
					java.nio.file.StandardCopyOption.REPLACE_EXISTING);
		}
		Files.write(new File(project.getProjectDir(), "additional.txt").toPath(),
				(AdditionalFastasGoal.ADAPTER_KEY + " " + AdapterFastaGoal.UNIVEC_FILE_NAME + "\n"
						+ AdditionalFastasGoal.ADAPTER_KEY + " " + AdapterFastaGoal.PORECHOP_FILE_NAME + "\n")
						.getBytes(StandardCharsets.US_ASCII));
		GSMaker maker = new GSMaker(project);
		AdapterFastaGoal<?> goal = (AdapterFastaGoal<?>) maker.getGoal(GSGoalKey.ADAPTER_FASTA);
		goal.make();
		File file = new File(project.getCommon().getFastaDir(), AdapterFastaGoal.UNIVEC_FILE_NAME);
		File porechop = new File(project.getCommon().getFastaDir(), AdapterFastaGoal.PORECHOP_FILE_NAME);
		assertEquals(Arrays.asList(file, porechop), goal.getFiles());
		assertTrue(porechop.exists());
		// The Porechop file is the resource that ships with Genestrip: 211 distinct sequences.
		List<String> porechopLines = Files.readAllLines(porechop.toPath());
		assertEquals(422, porechopLines.size());
		assertEquals(211, porechopLines.stream().filter(l -> !l.startsWith(">")).distinct().count());
		assertTrue(file.exists());
		int entries = 0;
		for (String line : Files.readAllLines(file.toPath())) {
			if (line.startsWith(">")) {
				entries++;
				assertTrue(line, AdapterFastaGoal.ADAPTER_DESCRIPTION.matcher(line).find());
			}
		}
		// UniVec_Core held 449 adapter and primer entries in December 2026.
		assertTrue(entries > 300);

		@SuppressWarnings("unchecked")
		AdditionalFastasGoal<GSProject> additional = (AdditionalFastasGoal<GSProject>) maker.getGoal(GSGoalKey.ADD_FASTAS);
		// Both lines name files that adapterFastas names by default too; each is there once.
		assertEquals(new HashSet<>(Arrays.asList(file, porechop)), adapterFiles(additional));
		assertEquals(2, additional.get().size());
		assertTrue(adapterKMers(maker).size() > 5000);
		maker.dumpAll();
	}

	@Test
	public void testAdapterFastasByDefault() throws IOException {
		GSProject plain = createProject("dengue1", null);
		createProjectGoal(plain).make();
		GSProject project = createProject("dengue1defaultadapters", null);
		project.getProjectDir().mkdirs();
		project.getFastaDir().mkdirs();
		for (String name : new String[] { "taxids.txt", "categories.txt" }) {
			Files.copy(new File(plain.getProjectDir(), name).toPath(), new File(project.getProjectDir(), name).toPath(),
					java.nio.file.StandardCopyOption.REPLACE_EXISTING);
		}
		Files.write(new File(project.getProjectDir(), "additional.txt").toPath(), new byte[0]);

		// Without anything configured, both adapter files are used.
		GSMaker maker = new GSMaker(project);
		@SuppressWarnings("unchecked")
		AdditionalFastasGoal<GSProject> additional = (AdditionalFastasGoal<GSProject>) maker.getGoal(GSGoalKey.ADD_FASTAS);
		File common = project.getCommon().getFastaDir();
		assertEquals(new HashSet<>(Arrays.asList(new File(common, AdapterFastaGoal.UNIVEC_FILE_NAME),
				new File(common, AdapterFastaGoal.PORECHOP_FILE_NAME))), adapterFiles(additional));
		assertFalse(adapterKMers(maker).isEmpty());
		maker.dumpAll();

		// An empty adapterFastas switches them off.
		project.initConfigParam(GSConfigKey.ADAPTER_FASTAS, Collections.emptyList());
		maker = new GSMaker(project);
		@SuppressWarnings("unchecked")
		AdditionalFastasGoal<GSProject> none = (AdditionalFastasGoal<GSProject>) maker.getGoal(GSGoalKey.ADD_FASTAS);
		assertTrue(adapterFiles(none).isEmpty());
		assertTrue(adapterKMers(maker).isEmpty());
		maker.dumpAll();
	}

	// The files the result of AdditionalFastasGoal maps to the adapter node.
	private Set<File> adapterFiles(AdditionalFastasGoal<GSProject> goal) {
		Set<File> res = new HashSet<>();
		for (Map.Entry<File, TaxIdNode> entry : goal.get().entrySet()) {
			if (AdditionalFastasGoal.isAdapterNode(entry.getValue())) {
				res.add(entry.getKey());
			}
		}
		return res;
	}

	@SuppressWarnings("unchecked")
	private AdapterKMers adapterKMers(GSMaker maker) {
		return ((ObjectGoal<AdapterKMers, GSProject>) maker.getGoal(GSGoalKey.ADAPTER_KMERS)).get();
	}

	@SuppressWarnings("unchecked")
	private Database fill(GSMaker maker) {
		return ((ObjectGoal<Database, GSProject>) maker.getGoal(GSGoalKey.FILL_DB)).get();
	}
}
