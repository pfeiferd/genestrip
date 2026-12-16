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
package org.metagene.genestrip.fastqgen;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.CGAT;

/**
 * The goal {@code primer} writes, per tax id, the k-mers best suited as primers.
 * <p>
 * The test tree has the root 1 with the children 2 and 3. Penalties of the sequences below, as the
 * generator computes them, are given in the comments.
 */
public class PrimerFastqGeneratorTest {
	private static final String[] TAXIDS = new String[] { "1", "2", "3" };

	// Penalty 0.
	private static final String B = "TGCAGTTCGAGTCAGCTTGACGATCCAGTCG";
	// Penalty 4; A0 is the same region shifted by one base, penalty 6, and overlaps it by 30 bases.
	private static final String SHIFT_A = "ATCAGTCCAGTACTGAGCATTGCAGACTGAC";
	private static final String A0 = "GATCAGTCCAGTACTGAGCATTGCAGACTGA";
	// Penalty 14: GC content of 90 %.
	private static final String GC_RICH = "GCGGCCGCGGCGCCGGCGCGGCCGCGGCGCG";
	// Penalty 14.5: long runs.
	private static final String RUNS = "AAAAAAAAAAAAAAAACCCCCCCCCCCCCCC";
	// Penalty 97.5: a dinucleotide repeat that is its own reverse complement.
	private static final String AT = "ATATATATATATATATATATATATATATATA";
	// Penalty 2, stored for tax id 3.
	private static final String C = "CAGTGTCTCAGGTACAGCTGATGCTTGAGCC";

	private Database database() {
		File treePath = new File(getClass().getClassLoader().getResource("taxtree").getFile());
		TaxTree tree = new TaxTree(treePath, false);
		for (String tax : TAXIDS) {
			tree.getNodeByTaxId(tax).markRequired();
		}
		SmallTaxTree smallTree = tree.toSmallTaxTree();
		String[][] entries = { { B, "2" }, { SHIFT_A, "2" }, { A0, "2" }, { GC_RICH, "2" }, { RUNS, "2" }, { AT, "2" },
				{ C, "3" } };
		int radixBits = RadixKMerStore.DEFAULT_RADIX_BITS;
		int[] bucketSizes = new int[1 << radixBits];
		for (String[] e : entries) {
			bucketSizes[RadixKMerStore.radixOf(kmer(e[0]), radixBits)]++;
		}
		KMerStore<String> store = new RadixKMerStore<>(31, radixBits, bucketSizes, 0.0001, 0.0001, Arrays.asList(TAXIDS),
				true);
		for (String[] e : entries) {
			assertTrue(store.putLong(kmer(e[0]), e[1]));
		}
		store.optimize();
		Database db = new Database(store, smallTree, null);
		db.initStoreIndices();
		return db;
	}

	private long kmer(String s) {
		return CGAT.kMerToLong(s.getBytes(StandardCharsets.US_ASCII), 0, s.length(), null);
	}

	private String reverseComplement(String s) {
		StringBuilder sb = new StringBuilder();
		for (int i = s.length() - 1; i >= 0; i--) {
			char c = s.charAt(i);
			sb.append(c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : 'C');
		}
		return sb.toString();
	}

	// The reads written, each turned back into the orientation listed above.
	private List<String> primers(int count, String taxid, boolean withDesc) throws IOException {
		ByteArrayOutputStream out = new ByteArrayOutputStream();
		new PrimerFastqGenerator(database(), count).generateFastq(out, taxid, "test:", withDesc);
		String[] lines = out.toString(StandardCharsets.US_ASCII).split("\n");
		assertEquals(0, lines.length % 4);
		List<String> res = new ArrayList<>();
		List<String> known = Arrays.asList(B, SHIFT_A, A0, GC_RICH, RUNS, AT, C);
		for (int i = 0; i < lines.length; i += 4) {
			assertTrue(lines[i], lines[i].startsWith("@GENESTRIP:test::"));
			assertTrue(lines[i], lines[i].contains(" penalty="));
			String read = lines[i + 1];
			res.add(known.contains(read) ? read : reverseComplement(read));
		}
		return res;
	}

	@Test
	public void testBestFirstAndOverlap() throws IOException {
		assertEquals(Arrays.asList(B, SHIFT_A), primers(2, "2", false));
		// A0 overlaps SHIFT_A by 30 bases, so the next one without overlap comes before it.
		assertEquals(Arrays.asList(B, SHIFT_A, GC_RICH), primers(3, "2", false));
		// Only when nothing else is left, an overlapping one is taken after all.
		assertEquals(Arrays.asList(B, SHIFT_A, A0, GC_RICH, RUNS, AT), primers(10, "2", false));
	}

	@Test
	public void testTaxidChoice() throws IOException {
		// Tax id 3 alone, and the root with its descendants.
		assertEquals(Arrays.asList(C), primers(10, "3", false));
		assertEquals(Arrays.asList(B, C), primers(2, "1", true));
	}

	@Test
	public void testRules() {
		PrimerFastqGenerator g = new PrimerFastqGenerator(database(), 10);
		assertEquals(0, g.gcPenalty(B.getBytes()), 0);
		assertEquals(4, g.gcPenalty(GC_RICH.getBytes()), 1e-9);
		assertEquals(13, g.runPenalty(RUNS.getBytes()), 0);
		assertEquals(0, g.runPenalty("ACGTTTACG".getBytes()), 0);
		assertEquals(1, g.runPenalty("ACGTTTTACG".getBytes()), 0);
		assertEquals(0, g.repeatPenalty("GATATATCG".getBytes()), 0);
		assertEquals(1, g.repeatPenalty("GATATATATCG".getBytes()), 0);
		// The 3' end: no G or C among the last five, too many, the last base not G or C.
		assertEquals(1.5, g.clampPenalty("ACGTGCATTTA".getBytes()), 0);
		assertEquals(2, g.clampPenalty("ACGTAGGCCG".getBytes()), 0);
		assertEquals(0, g.clampPenalty("ACGTAATAGC".getBytes()), 0);
	}

	@Test
	public void testMeltingTemperature() {
		// Values of Primer3 (primer3-py calc_tm with mv_conc=50, dv_conc=0, dntp_conc=0, dna_conc=50).
		PrimerFastqGenerator g = new PrimerFastqGenerator(database(), 10);
		assertEquals(61.08, g.meltingTemperature("AGTTGTTAGTCTACGTGGACCGACAAGAACA".getBytes()), 0.01);
		assertEquals(72.11, g.meltingTemperature("GCGCGCATATGCGCGCATATATGCGCGCGCA".getBytes()), 0.01);
		assertEquals(62.68, g.meltingTemperature("ACGTACGTACGTACGTACGTACGTACGTACG".getBytes()), 0.01);
	}
}
