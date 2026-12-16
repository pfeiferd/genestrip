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

import java.util.ArrayList;
import java.util.List;
import java.util.function.Predicate;

import org.metagene.genestrip.util.CGAT;

import it.unimi.dsi.fastutil.longs.Long2ObjectOpenHashMap;

/**
 * Looks for the sites in other genomes where the primers of candidate pairs could bind despite
 * mismatches, and counts per pair those sites and the products they would yield.
 * <p>
 * A primer is extended from its 3' end, so mismatches there prevent the extension best, and mismatches
 * towards the 5' end are tolerated. A site counts if the primer's last {@code anchor} bases stand there
 * exactly and the whole primer differs in at most {@code maxMismatches} bases. Sites are found window by
 * window: a window that ends with the anchor of a primer, or starts with the anchor of its reverse
 * complement, is compared base by base. The anchor is short, so the lookups find many windows, but
 * comparing two encoded k-mers costs a few instructions.
 * <p>
 * As for {@link PrimerSites}, a site where the primer's sequence stands extends to the right, one where its
 * reverse complement stands to the left, and two facing sites at most {@link PrimerSites#DEFAULT_MAX_PRODUCT}
 * bases apart on one contig yield a product - here in a genome that is not the target's, so any such
 * product is a false positive of the pair.
 */
public class PrimerOffTargets {
	// At most this many sites are recorded per primer; more are counted only.
	private static final int MAX_SITES = 10000;

	private final int k;
	private final int anchor;
	private final int maxMismatches;
	private final int maxProduct;
	private final long anchorMask;
	// The primers by the anchor that ends a window where they stand, and by the anchor that starts a window
	// where their reverse complement stands.
	private final Long2ObjectOpenHashMap<List<Primer>> byEnd;
	private final Long2ObjectOpenHashMap<List<Primer>> byStart;
	private final Long2ObjectOpenHashMap<Primer> primers;

	private static class Site {
		final String contig;
		final long pos;
		final boolean right;
		final int mismatches;

		Site(String contig, long pos, boolean right, int mismatches) {
			this.contig = contig;
			this.pos = pos;
			this.right = right;
			this.mismatches = mismatches;
		}
	}

	private static class Primer {
		final long straight;
		final long reverse;
		final List<Site> sites = new ArrayList<>();
		int count;

		Primer(long straight, long reverse) {
			this.straight = straight;
			this.reverse = reverse;
		}
	}

	/**
	 * Creates the search.
	 *
	 * @param k             the k-mer length, which is the primer length
	 * @param anchor        the number of bases at the 3' end that must match exactly
	 * @param maxMismatches the most mismatches of the whole primer at a site
	 * @param maxProduct    the longest product counted
	 */
	public PrimerOffTargets(int k, int anchor, int maxMismatches, int maxProduct) {
		if (anchor < 1 || anchor > k) {
			throw new IllegalArgumentException("The anchor must have 1 to " + k + " bases: " + anchor);
		}
		this.k = k;
		this.anchor = anchor;
		this.maxMismatches = maxMismatches;
		this.maxProduct = maxProduct;
		anchorMask = anchor == 32 ? -1L : (1L << (2 * anchor)) - 1;
		byEnd = new Long2ObjectOpenHashMap<>();
		byStart = new Long2ObjectOpenHashMap<>();
		primers = new Long2ObjectOpenHashMap<>();
	}

	/**
	 * Has the sites of the pair's primers searched. To be called for all pairs before the genomes are read.
	 *
	 * @param pair the pair
	 */
	public void watch(PrimerPair pair) {
		watch(pair.getForward());
		watch(pair.getReverse());
	}

	private void watch(byte[] primer) {
		long straight = CGAT.kMerToLongStraight(primer, 0, k, null);
		if (primers.containsKey(straight)) {
			return;
		}
		// The reverse complement as it would stand on the contig, encoded alike.
		byte[] rc = new byte[k];
		new PrimerRating().reverseComplement(primer, rc);
		Primer p = new Primer(straight, CGAT.kMerToLongStraight(rc, 0, k, null));
		primers.put(straight, p);
		// Where the primer stands, its 3' end is the window's end; where its reverse complement stands,
		// the window's start.
		byEnd.computeIfAbsent(p.straight & anchorMask, x -> new ArrayList<>()).add(p);
		byStart.computeIfAbsent(start(p.reverse), x -> new ArrayList<>()).add(p);
	}

	private long start(long window) {
		return (window >>> (2 * (k - anchor))) & anchorMask;
	}

	/**
	 * Compares a window of another genome with the primers whose anchor it has. Safe to call from several
	 * threads.
	 *
	 * @param contig the contig's name
	 * @param pos    the 0-based start of the window
	 * @param window the window as it stands on the contig, encoded as {@link CGAT#kMerToLongStraight} does
	 */
	public void scan(String contig, long pos, long window) {
		List<Primer> list = byEnd.get(window & anchorMask);
		if (list != null) {
			for (Primer p : list) {
				check(p, p.straight, contig, pos, window, true);
			}
		}
		list = byStart.get(start(window));
		if (list != null) {
			for (Primer p : list) {
				check(p, p.reverse, contig, pos, window, false);
			}
		}
	}

	private void check(Primer p, long expected, String contig, long pos, long window, boolean right) {
		int mismatches = mismatches(expected, window);
		if (mismatches <= maxMismatches) {
			synchronized (p) {
				p.count++;
				if (p.sites.size() < MAX_SITES) {
					p.sites.add(new Site(contig, pos, right, mismatches));
				}
			}
		}
	}

	/**
	 * Returns the number of bases in which two encoded k-mers differ.
	 *
	 * @param a one k-mer
	 * @param b the other
	 * @return the number of mismatches
	 */
	public int mismatches(long a, long b) {
		long x = a ^ b;
		// A base differs if either of its two bits does.
		return Long.bitCount((x | (x >>> 1)) & 0x5555555555555555L);
	}

	/**
	 * Counts the pair's sites in other genomes and the products they would yield.
	 *
	 * @param pair  the pair
	 * @param other which contigs are of other genomes than the pair's target, by name
	 * @return the forward primer's sites, the reverse primer's sites, the products, and the fewest
	 *         mismatches at any site, or -1 if there is none
	 */
	public int[] count(PrimerPair pair, Predicate<String> other) {
		Primer f = primers.get(CGAT.kMerToLongStraight(pair.getForward(), 0, k, null));
		Primer r = primers.get(CGAT.kMerToLongStraight(pair.getReverse(), 0, k, null));
		List<Site> right = new ArrayList<>();
		List<Site> left = new ArrayList<>();
		int[] sites = new int[2];
		int min = Integer.MAX_VALUE;
		Primer[] both = { f, r };
		for (int i = 0; i < 2; i++) {
			Primer p = both[i];
			if (p != null) {
				for (Site s : p.sites) {
					if (other.test(s.contig)) {
						(s.right ? right : left).add(s);
						sites[i]++;
						min = Math.min(min, s.mismatches);
					}
				}
				// Sites beyond the recorded ones are counted, but neither placed nor attributed.
				sites[i] += p.count - p.sites.size();
			}
		}
		int products = 0;
		for (Site a : right) {
			for (Site b : left) {
				if (a.contig.equals(b.contig) && b.pos >= a.pos && b.pos + k - a.pos <= maxProduct) {
					products++;
				}
			}
		}
		return new int[] { sites[0], sites[1], products, min == Integer.MAX_VALUE ? -1 : min };
	}
}
