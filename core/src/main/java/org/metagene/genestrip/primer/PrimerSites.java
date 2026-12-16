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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;

import org.metagene.genestrip.util.CGAT;

/**
 * Records where the primers of candidate pairs occur in a genome, and counts per pair the sites of its
 * primers and the products they would yield.
 * <p>
 * A primer binds wherever its sequence or its reverse complement stands on the contig. Where its sequence
 * stands, it extends to the right; where its reverse complement stands, to the left. Any site extending to
 * the right and any site downstream of it extending to the left, within {@link #getMaxProduct()} bases,
 * yield a product - with either primer of the pair at either site, as a single primer can make a product
 * from an inverted repeat. The intended product is one of them. A product of another length than the
 * amplicon makes an extra band and counts as off target; one of the same length is taken for a copy of
 * the target, as in another genome of the same taxon.
 */
public class PrimerSites {
	/** The longest product counted, a length a standard PCR still amplifies. */
	public static final int DEFAULT_MAX_PRODUCT = 3000;

	// At most this many sites are recorded per k-mer; more are counted only.
	private static final int MAX_SITES = 10000;

	private final int k;
	private final int maxProduct;
	private final Map<Long, Sites> sites;

	private static class Site {
		final String contig;
		final long pos;
		final long straight;

		Site(String contig, long pos, long straight) {
			this.contig = contig;
			this.pos = pos;
			this.straight = straight;
		}
	}

	private static class Sites {
		final List<Site> list = new ArrayList<>();
		int count;
	}

	/**
	 * Creates the record.
	 *
	 * @param k          the k-mer length, which is the primer length
	 * @param maxProduct the longest product counted
	 */
	public PrimerSites(int k, int maxProduct) {
		this.k = k;
		this.maxProduct = maxProduct;
		sites = new HashMap<>();
	}

	public int getMaxProduct() {
		return maxProduct;
	}

	/**
	 * Has the sites of the primers of the pair recorded. To be called for all pairs before the genome is
	 * read.
	 *
	 * @param pair the pair
	 */
	public void watch(PrimerPair pair) {
		sites.putIfAbsent(canonical(pair.getForward()), new Sites());
		sites.putIfAbsent(canonical(pair.getReverse()), new Sites());
	}

	/**
	 * Returns whether sites of the k-mer are recorded.
	 *
	 * @param canonical the canonical k-mer
	 * @return whether it is a watched primer's
	 */
	public boolean isWatched(long canonical) {
		return sites.containsKey(canonical);
	}

	/**
	 * Records a site of a watched k-mer. Safe to call from several threads.
	 *
	 * @param canonical the canonical k-mer
	 * @param contig    the contig's name
	 * @param pos       the 0-based start of the k-mer on the contig
	 * @param straight  the k-mer as it stands on the contig
	 */
	public void add(long canonical, String contig, long pos, long straight) {
		Sites s = sites.get(canonical);
		if (s != null) {
			synchronized (s) {
				s.count++;
				if (s.list.size() < MAX_SITES) {
					s.list.add(new Site(contig, pos, straight));
				}
			}
		}
	}

	/**
	 * Counts the sites of the pair's primers and the products they would yield, on the contigs the filter
	 * admits.
	 *
	 * @param pair   the pair
	 * @param contig which contigs count, by name
	 * @return the forward primer's sites, the reverse primer's sites, the products and the off-target
	 *         products
	 */
	public int[] count(PrimerPair pair, Predicate<String> contig) {
		long forward = straight(pair.getForward());
		long reverse = straight(pair.getReverse());
		List<Site> right = new ArrayList<>();
		List<Site> left = new ArrayList<>();
		int forwardCopies = collect(pair.getForward(), forward, contig, right, left);
		int reverseCopies = collect(pair.getReverse(), reverse, contig, right, left);
		int products = 0;
		int offTarget = 0;
		for (Site r : right) {
			for (Site l : left) {
				if (r.contig.equals(l.contig) && l.pos >= r.pos) {
					long length = l.pos + k - r.pos;
					if (length <= maxProduct) {
						products++;
						if (length != pair.getAmplicon()) {
							offTarget++;
						}
					}
				}
			}
		}
		return new int[] { forwardCopies, reverseCopies, products, offTarget };
	}

	// Adds the primer's sites to those extending right or left and returns how many there are.
	private int collect(byte[] primer, long straight, Predicate<String> contig, List<Site> right, List<Site> left) {
		Sites s = sites.get(canonical(primer));
		if (s == null) {
			return 0;
		}
		int n = 0;
		for (Site site : s.list) {
			if (contig.test(site.contig)) {
				n++;
				(site.straight == straight ? right : left).add(site);
			}
		}
		// Sites beyond the recorded ones are counted, but not placed.
		return n + Math.max(0, s.count - s.list.size());
	}

	private long straight(byte[] primer) {
		return CGAT.kMerToLongStraight(primer, 0, k, null);
	}

	private long canonical(byte[] primer) {
		return CGAT.standardKMer(straight(primer), CGAT.kMerToLongReverse(primer, 0, k, null));
	}
}
