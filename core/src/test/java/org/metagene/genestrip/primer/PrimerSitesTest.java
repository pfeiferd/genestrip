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

import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.util.CGAT;

public class PrimerSitesTest {
	private static final int K = 31;
	private final PrimerRating rating = new PrimerRating();

	private byte[] random(int length, Random r) {
		byte[] s = new byte[length];
		for (int i = 0; i < length; i++) {
			s[i] = (byte) "ACGT".charAt(r.nextInt(4));
		}
		return s;
	}

	private void put(byte[] contig, int pos, byte[] s) {
		System.arraycopy(s, 0, contig, pos, s.length);
	}

	// Records the sites of the pair's primers in the contig, as the second pass does.
	private int[] count(byte[] contig, PrimerPair pair) {
		PrimerSites sites = new PrimerSites(K, PrimerSites.DEFAULT_MAX_PRODUCT);
		sites.watch(pair);
		for (int pos = 0; pos + K <= contig.length; pos++) {
			long straight = CGAT.kMerToLongStraight(contig, pos, K, null);
			long canonical = CGAT.standardKMer(straight, CGAT.kMerToLongReverse(contig, pos, K, null));
			if (sites.isWatched(canonical)) {
				sites.add(canonical, "c1", pos, straight);
			}
		}
		return sites.count(pair, c -> true);
	}

	@Test
	public void testCopiesAndProducts() {
		Random r = new Random(7);
		byte[] contig = random(20000, r);
		byte[] f = random(K, r);
		byte[] target = random(K, r);
		byte[] rev = new byte[K];
		rating.reverseComplement(target, rev);
		// The intended amplicon: f at 1000, the reverse primer's target at 1120, 151 bases in all.
		put(contig, 1000, f);
		put(contig, 1120, target);
		PrimerPair pair = new PrimerPair("1", "c1", 1000, 1120, 151, f, rev, 0, 0, 60, 60, 0);
		assertArrayEquals(new int[] { 1, 1, 1, 0 }, count(contig, pair));

		// A second copy of the forward primer far from anything: one more site, no product.
		put(contig, 10000, f);
		assertArrayEquals(new int[] { 2, 1, 1, 0 }, count(contig, pair));

		// A copy of the target region elsewhere, of the same length: a product counted as on target.
		put(contig, 5000, f);
		put(contig, 5120, target);
		assertArrayEquals(new int[] { 3, 2, 2, 0 }, count(contig, pair));

		// The reverse primer's target 400 bases downstream of the far forward copy: an off-target product.
		put(contig, 10400, target);
		assertArrayEquals(new int[] { 3, 3, 3, 1 }, count(contig, pair));

		// The forward primer on the other strand, downstream of a forward copy: a product of the forward
		// primer alone, from an inverted repeat.
		byte[] rf = new byte[K];
		rating.reverseComplement(f, rf);
		put(contig, 15000, f);
		put(contig, 15500, rf);
		assertArrayEquals(new int[] { 5, 3, 4, 2 }, count(contig, pair));
	}
}
