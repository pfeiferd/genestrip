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

	public String getTaxid() {
		return taxid;
	}

	public String getContig() {
		return contig;
	}

	public long getForwardPos() {
		return forwardPos;
	}

	public long getReversePos() {
		return reversePos;
	}

	public int getAmplicon() {
		return amplicon;
	}

	public byte[] getForward() {
		return forward;
	}

	public byte[] getReverse() {
		return reverse;
	}

	public double getForwardPenalty() {
		return forwardPenalty;
	}

	public double getReversePenalty() {
		return reversePenalty;
	}

	public double getForwardTm() {
		return forwardTm;
	}

	public double getReverseTm() {
		return reverseTm;
	}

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
