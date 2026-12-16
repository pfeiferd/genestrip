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

import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.util.CGAT;

public class PrimerOffTargetsTest {
	private static final int K = 31;
	private final PrimerRating rating = new PrimerRating();

	private byte[] random(int length, Random r) {
		byte[] s = new byte[length];
		for (int i = 0; i < length; i++) {
			s[i] = (byte) "ACGT".charAt(r.nextInt(4));
		}
		return s;
	}

	// A copy of s with the bases at the given positions changed.
	private byte[] mutate(byte[] s, int... positions) {
		byte[] res = s.clone();
		for (int p : positions) {
			res[p] = (byte) (res[p] == 'A' ? 'C' : 'A');
		}
		return res;
	}

	private PrimerOffTargets scanned(byte[] other, PrimerPair pair) {
		PrimerOffTargets offTargets = new PrimerOffTargets(K, 12, 6, PrimerSites.DEFAULT_MAX_PRODUCT);
		offTargets.watch(pair);
		for (int pos = 0; pos + K <= other.length; pos++) {
			offTargets.scan("o1", pos, CGAT.kMerToLongStraight(other, pos, K, null));
		}
		return offTargets;
	}

	private int[] search(byte[] other, PrimerPair pair) {
		return scanned(other, pair).count(pair, c -> true);
	}

	@Test
	public void testMismatches() {
		PrimerOffTargets o = new PrimerOffTargets(K, 12, 6, 3000);
		byte[] a = random(K, new Random(1));
		long x = CGAT.kMerToLongStraight(a, 0, K, null);
		assertEquals(0, o.mismatches(x, x));
		assertEquals(3, o.mismatches(x, CGAT.kMerToLongStraight(mutate(a, 0, 15, 30), 0, K, null)));
	}

	@Test
	public void testSitesAndProducts() {
		Random r = new Random(5);
		byte[] f = random(K, r);
		byte[] target = random(K, r);
		byte[] rev = new byte[K];
		rating.reverseComplement(target, rev);
		PrimerPair pair = new PrimerPair("1", "c1", 0, 200, 231, f, rev, 0, 0, 60, 60, 0);

		// Another genome without any similar site.
		byte[] other = random(5000, r);
		assertArrayEquals(new int[] { 0, 0, 0, -1 }, search(other, pair));

		// The forward primer with three mismatches towards its 5' end: a site.
		System.arraycopy(mutate(f, 0, 5, 10), 0, other, 1000, K);
		assertArrayEquals(new int[] { 1, 0, 0, 3 }, search(other, pair));

		// The reverse primer's site 200 bases downstream with two mismatches at its 5' end, which is the
		// end of the window on the contig: a product of 231 bases.
		System.arraycopy(mutate(target, 29, 30), 0, other, 1200, K);
		assertArrayEquals(new int[] { 1, 1, 1, 2 }, search(other, pair));

		// A mismatch in the 3' anchor, or more than six in all, makes no site.
		System.arraycopy(mutate(f, 30), 0, other, 3000, K);
		System.arraycopy(mutate(f, 0, 2, 4, 6, 8, 10, 12), 0, other, 3500, K);
		assertArrayEquals(new int[] { 1, 1, 1, 2 }, search(other, pair));

		// A contig that is of the pair's own target does not count.
		assertArrayEquals(new int[] { 0, 0, 0, -1 }, scanned(other, pair).count(pair, c -> !c.equals("o1")));
	}
}
