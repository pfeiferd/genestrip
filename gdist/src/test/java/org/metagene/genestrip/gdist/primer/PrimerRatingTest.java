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
package org.metagene.genestrip.gdist.primer;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

public class PrimerRatingTest {
	private final PrimerRating rating = new PrimerRating();

	@Test
	public void testRules() {
		assertEquals(0, rating.gcPenalty("TGCAGTTCGAGTCAGCTTGACGATCCAGTCG".getBytes()), 0);
		assertEquals(4, rating.gcPenalty("GCGGCCGCGGCGCCGGCGCGGCCGCGGCGCG".getBytes()), 1e-9);
		assertEquals(13, rating.runPenalty("AAAAAAAAAAAAAAAACCCCCCCCCCCCCCC".getBytes()), 0);
		assertEquals(0, rating.runPenalty("ACGTTTACG".getBytes()), 0);
		assertEquals(1, rating.runPenalty("ACGTTTTACG".getBytes()), 0);
		assertEquals(0, rating.repeatPenalty("GATATATCG".getBytes()), 0);
		assertEquals(1, rating.repeatPenalty("GATATATATCG".getBytes()), 0);
		// The 3' end: no G or C among the last five, too many, the last base not G or C.
		assertEquals(1.5, rating.clampPenalty("ACGTGCATTTA".getBytes()), 0);
		assertEquals(2, rating.clampPenalty("ACGTAGGCCG".getBytes()), 0);
		assertEquals(0, rating.clampPenalty("ACGTAATAGC".getBytes()), 0);
	}

	@Test
	public void testPrimerPenalty() {
		byte[] good = "TGCAGTTCGAGTCAGCTTGACGATCCAGTCG".getBytes();
		byte[] reverse = new byte[good.length];
		rating.reverseComplement(good, reverse);
		assertEquals(0, rating.primerPenalty(good, reverse), 0);
		// A palindrome pairs with itself all along.
		byte[] at = "ATATATATATATATATATATATATATATATA".getBytes();
		rating.reverseComplement(at, reverse);
		assertTrue(rating.primerPenalty(at, reverse) > 50);
	}

	@Test
	public void testCrossDimer() {
		byte[] a = "TGCAGTTCGAGTCAGCTTGACGATCCAGTCG".getBytes();
		byte[] ra = new byte[a.length];
		rating.reverseComplement(a, ra);
		// A primer and its own reverse complement pair completely, 3' ends included.
		assertEquals(27 + 2 * 28 + 2 * 28, rating.crossDimerPenalty(a, ra), 0);
		// Two unrelated primers hardly pair: here by a stretch of six bases, which is common for 31-mers.
		assertEquals(2, rating.crossDimerPenalty(a, "CAGTGTCTCAGGTACAGCTGATGCTTGAGCC".getBytes()), 0);
	}

	@Test
	public void testMeltingTemperature() {
		// Values of Primer3 (primer3-py calc_tm with mv_conc=50, dv_conc=0, dntp_conc=0, dna_conc=50).
		assertEquals(61.08, rating.meltingTemperature("AGTTGTTAGTCTACGTGGACCGACAAGAACA".getBytes()), 0.01);
		assertEquals(72.11, rating.meltingTemperature("GCGCGCATATGCGCGCATATATGCGCGCGCA".getBytes()), 0.01);
		assertEquals(62.68, rating.meltingTemperature("ACGTACGTACGTACGTACGTACGTACGTACG".getBytes()), 0.01);
	}
}
