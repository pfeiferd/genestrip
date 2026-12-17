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

import java.util.Comparator;

/**
 * A pair of PCR primers on one contig: the forward primer as it stands on the contig, and the reverse
 * primer as the reverse complement of the contig downstream of it. Both are <i>k</i>-mers that the
 * database files at the taxon the pair is for.
 */
public class PrimerPair {
	/**
	 * Orders pairs best first: by penalty, then by contig and position, so that the order does not
	 * depend on the order in which contigs are read.
	 */
	public static final Comparator<PrimerPair> BEST_FIRST = Comparator.comparingDouble(PrimerPair::getPenalty)
			.thenComparing(PrimerPair::getContig).thenComparingLong(PrimerPair::getForwardPos);

	private final String taxid;
	private final String contig;
	private final long forwardPos;
	private final long reversePos;
	private final int amplicon;
	private final byte[] forward;
	private final byte[] reverse;
	private final double forwardPenalty;
	private final double reversePenalty;
	private final double forwardTm;
	private final double reverseTm;
	private final double penalty;
	// Set by the count of copies; -1 while not counted.
	private final int forwardCopies;
	private final int reverseCopies;
	private final int products;
	private final int offTargetProducts;
	// Set by the search in other genomes; -1 while not searched.
	private final int otherSites;
	private final int otherProducts;
	private final int otherMinMismatches;

	/**
	 * Creates a pair.
	 *
	 * @param taxid          the tax id the pair is for
	 * @param contig         the name of the contig
	 * @param forwardPos     the 0-based start of the forward primer on the contig
	 * @param reversePos     the 0-based start, on the contig, of the k-mer whose reverse complement is
	 *                       the reverse primer
	 * @param amplicon       the length of the amplicon, primers included
	 * @param forward        the forward primer, 5' to 3'
	 * @param reverse        the reverse primer, 5' to 3'
	 * @param forwardPenalty the forward primer's penalty
	 * @param reversePenalty the reverse primer's penalty
	 * @param forwardTm      the forward primer's melting temperature
	 * @param reverseTm      the reverse primer's melting temperature
	 * @param penalty        the pair's penalty
	 */
	public PrimerPair(String taxid, String contig, long forwardPos, long reversePos, int amplicon, byte[] forward,
			byte[] reverse, double forwardPenalty, double reversePenalty, double forwardTm, double reverseTm,
			double penalty) {
		this(taxid, contig, forwardPos, reversePos, amplicon, forward, reverse, forwardPenalty, reversePenalty,
				forwardTm, reverseTm, penalty, -1, -1, -1, -1, -1, -1, -1);
	}

	private PrimerPair(String taxid, String contig, long forwardPos, long reversePos, int amplicon, byte[] forward,
			byte[] reverse, double forwardPenalty, double reversePenalty, double forwardTm, double reverseTm,
			double penalty, int forwardCopies, int reverseCopies, int products, int offTargetProducts,
			int otherSites, int otherProducts, int otherMinMismatches) {
		this.otherSites = otherSites;
		this.otherProducts = otherProducts;
		this.otherMinMismatches = otherMinMismatches;
		this.forwardCopies = forwardCopies;
		this.reverseCopies = reverseCopies;
		this.products = products;
		this.offTargetProducts = offTargetProducts;
		this.taxid = taxid;
		this.contig = contig;
		this.forwardPos = forwardPos;
		this.reversePos = reversePos;
		this.amplicon = amplicon;
		this.forward = forward;
		this.reverse = reverse;
		this.forwardPenalty = forwardPenalty;
		this.reversePenalty = reversePenalty;
		this.forwardTm = forwardTm;
		this.reverseTm = reverseTm;
		this.penalty = penalty;
	}

	/**
	 * Returns the tax id the pair is for.
	 *
	 * @return the tax id the pair is for
	 */
	public String getTaxid() {
		return taxid;
	}

	/**
	 * Returns the contig the pair was found on.
	 *
	 * @return the contig the pair was found on
	 */
	public String getContig() {
		return contig;
	}

	/**
	 * Returns the position of the forward primer on the contig.
	 *
	 * @return the position of the forward primer on the contig
	 */
	public long getForwardPos() {
		return forwardPos;
	}

	/**
	 * Returns the position of the reverse primer's site on the contig.
	 *
	 * @return the position of the reverse primer's site on the contig
	 */
	public long getReversePos() {
		return reversePos;
	}

	/**
	 * Returns the length of the amplicon, primers included.
	 *
	 * @return the length of the amplicon, primers included
	 */
	public int getAmplicon() {
		return amplicon;
	}

	/**
	 * Returns the forward primer's bases.
	 *
	 * @return the forward primer's bases
	 */
	public byte[] getForward() {
		return forward;
	}

	/**
	 * Returns the reverse primer's bases, as the reverse complement of the contig.
	 *
	 * @return the reverse primer's bases, as the reverse complement of the contig
	 */
	public byte[] getReverse() {
		return reverse;
	}

	/**
	 * Returns the forward primer's penalty.
	 *
	 * @return the forward primer's penalty
	 */
	public double getForwardPenalty() {
		return forwardPenalty;
	}

	/**
	 * Returns the reverse primer's penalty.
	 *
	 * @return the reverse primer's penalty
	 */
	public double getReversePenalty() {
		return reversePenalty;
	}

	/**
	 * Returns the forward primer's melting temperature in degrees Celsius.
	 *
	 * @return the forward primer's melting temperature in degrees Celsius
	 */
	public double getForwardTm() {
		return forwardTm;
	}

	/**
	 * Returns the reverse primer's melting temperature in degrees Celsius.
	 *
	 * @return the reverse primer's melting temperature in degrees Celsius
	 */
	public double getReverseTm() {
		return reverseTm;
	}

	/**
	 * Returns the pair's penalty.
	 *
	 * @return the pair's penalty
	 */
	public double getPenalty() {
		return penalty;
	}

	/**
	 * Returns this pair with the result of counting its primers in the genome, and its penalty raised by
	 * the given amount.
	 *
	 * @param forwardCopies     the number of sites of the forward primer, on either strand
	 * @param reverseCopies     the number of sites of the reverse primer, on either strand
	 * @param products          the number of products the primers would yield
	 * @param offTargetProducts the number of them whose length differs from the amplicon's
	 * @param extraPenalty      what to add to the penalty
	 * @return the pair with the counts
	 */
	public PrimerPair withCopies(int forwardCopies, int reverseCopies, int products, int offTargetProducts,
			double extraPenalty) {
		return new PrimerPair(taxid, contig, forwardPos, reversePos, amplicon, forward, reverse, forwardPenalty,
				reversePenalty, forwardTm, reverseTm, penalty + extraPenalty, forwardCopies, reverseCopies, products,
				offTargetProducts, otherSites, otherProducts, otherMinMismatches);
	}

	/**
	 * Returns this pair with the result of the search in other genomes, and its penalty raised by the
	 * given amount.
	 *
	 * @param otherSites         the number of sites of either primer in other genomes
	 * @param otherProducts      the number of products the primers would yield there
	 * @param otherMinMismatches the fewest mismatches at any such site, or -1 if there is none
	 * @param extraPenalty       what to add to the penalty
	 * @return the pair with the result
	 */
	public PrimerPair withOtherGenomes(int otherSites, int otherProducts, int otherMinMismatches,
			double extraPenalty) {
		return new PrimerPair(taxid, contig, forwardPos, reversePos, amplicon, forward, reverse, forwardPenalty,
				reversePenalty, forwardTm, reverseTm, penalty + extraPenalty, forwardCopies, reverseCopies, products,
				offTargetProducts, otherSites, otherProducts, otherMinMismatches);
	}

	/**
	 * Returns the number of sites of either primer in other genomes than the target's, where it could
	 * bind despite mismatches.
	 *
	 * @return the number, or -1 if not searched
	 */
	public int getOtherSites() {
		return otherSites;
	}

	/**
	 * Returns the number of products the primers would yield in other genomes than the target's.
	 *
	 * @return the number, or -1 if not searched
	 */
	public int getOtherProducts() {
		return otherProducts;
	}

	/**
	 * Returns the fewest mismatches at a site in another genome.
	 *
	 * @return the number, or -1 if there is no such site or none was searched
	 */
	public int getOtherMinMismatches() {
		return otherMinMismatches;
	}

	/**
	 * Returns the number of sites of the forward primer in the genome, on either strand.
	 *
	 * @return the number, or -1 if not counted
	 */
	public int getForwardCopies() {
		return forwardCopies;
	}

	/**
	 * Returns the number of sites of the reverse primer in the genome, on either strand.
	 *
	 * @return the number, or -1 if not counted
	 */
	public int getReverseCopies() {
		return reverseCopies;
	}

	/**
	 * Returns the number of products the primers would yield in the genome, the intended one included.
	 *
	 * @return the number, or -1 if not counted
	 */
	public int getProducts() {
		return products;
	}

	/**
	 * Returns the number of products whose length differs from the amplicon's, which are off target.
	 *
	 * @return the number, or -1 if not counted
	 */
	public int getOffTargetProducts() {
		return offTargetProducts;
	}

	/**
	 * Returns whether the amplicons of the two pairs overlap.
	 *
	 * @param other the other pair
	 * @return whether they are on the same contig and their amplicons share a base
	 */
	public boolean overlaps(PrimerPair other) {
		return contig.equals(other.contig) && forwardPos < other.forwardPos + other.amplicon
				&& other.forwardPos < forwardPos + amplicon;
	}
}
