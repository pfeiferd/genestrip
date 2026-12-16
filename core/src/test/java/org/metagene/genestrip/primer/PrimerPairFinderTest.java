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
package org.metagene.genestrip.primer;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.util.CGAT;

public class PrimerPairFinderTest {
	private static final int K = 31;
	private final PrimerRating rating = new PrimerRating();

	private byte[] randomContig(int length, long seed) {
		Random r = new Random(seed);
		byte[] s = new byte[length];
		for (int i = 0; i < length; i++) {
			s[i] = (byte) "ACGT".charAt(r.nextInt(4));
		}
		return s;
	}

	// Runs the finder over the contig, handing it the k-mers at the given positions (all if null).
	private List<PrimerPair> find(byte[] contig, Set<Integer> specific, int min, int max, double maxPenalty) {
		List<PrimerPair> pairs = new ArrayList<>();
		PrimerPairFinder finder = new PrimerPairFinder(K, min, max, maxPenalty, rating, pairs::add);
		finder.startContig("c1", "42");
		for (int pos = 0; pos + K <= contig.length; pos++) {
			if (specific == null || specific.contains(pos)) {
				// Handed over as the reader does: encoded as it stands on the contig.
				finder.add(pos, CGAT.kMerToLongStraight(contig, pos, K, null));
			}
		}
		finder.endContig();
		return pairs;
	}

	@Test
	public void testPairsAreOnTheContig() {
		byte[] contig = randomContig(20000, 1);
		List<PrimerPair> pairs = find(contig, null, 80, 300, 1);
		assertTrue(pairs.size() > 20);
		long lastBin = -1;
		for (PrimerPair p : pairs) {
			assertEquals("c1", p.getContig());
			assertEquals("42", p.getTaxid());
			// The forward primer stands on the contig, the reverse one is the reverse complement downstream.
			assertArrayEquals(Arrays.copyOfRange(contig, (int) p.getForwardPos(), (int) p.getForwardPos() + K), p.getForward());
			byte[] rc = new byte[K];
			rating.reverseComplement(Arrays.copyOfRange(contig, (int) p.getReversePos(), (int) p.getReversePos() + K), rc);
			assertArrayEquals(rc, p.getReverse());
			assertTrue(p.getForwardPos() + K <= p.getReversePos());
			assertEquals(p.getReversePos() + K - p.getForwardPos(), p.getAmplicon());
			assertTrue(p.getAmplicon() >= 80 && p.getAmplicon() <= 300);
			assertTrue(p.getForwardPenalty() <= 1 && p.getReversePenalty() <= 1);
			assertTrue(p.getPenalty() >= p.getForwardPenalty() + p.getReversePenalty());
			// One pair per stretch of the maximum amplicon length, by the reverse primer's start.
			long bin = p.getReversePos() / 300;
			assertTrue(bin > lastBin);
			lastBin = bin;
		}
	}

	@Test
	public void testOnlySpecificKMers() {
		byte[] contig = randomContig(5000, 2);
		Set<Integer> specific = new HashSet<>();
		for (int pos = 0; pos < 5000; pos += 3) {
			specific.add(pos);
		}
		List<PrimerPair> pairs = find(contig, specific, 80, 300, 2);
		assertFalse(pairs.isEmpty());
		for (PrimerPair p : pairs) {
			assertTrue(specific.contains((int) p.getForwardPos()));
			assertTrue(specific.contains((int) p.getReversePos()));
		}
		// Without specific k-mers there are no pairs.
		assertTrue(find(contig, new HashSet<>(), 80, 300, 2).isEmpty());
	}

	@Test
	public void testAmpliconRange() {
		byte[] contig = randomContig(20000, 3);
		for (PrimerPair p : find(contig, null, 150, 160, 2)) {
			assertTrue(p.getAmplicon() >= 150 && p.getAmplicon() <= 160);
		}
	}
}
