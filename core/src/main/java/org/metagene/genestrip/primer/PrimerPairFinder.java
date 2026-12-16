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

import java.util.ArrayDeque;
import java.util.Deque;
import java.util.function.Consumer;

import org.metagene.genestrip.util.CGAT;

/**
 * Finds primer pairs along a contig, from the <i>k</i>-mers that are specific to the contig's taxon.
 * <p>
 * The caller walks the contig and hands over each specific <i>k</i>-mer with its position. A k-mer may
 * serve as forward primer, as it stands, or, by its reverse complement, as reverse primer; each role is
 * rated with {@link PrimerRating}, and a role whose penalty exceeds the limit is not considered. A reverse
 * primer is paired with the forward primers upstream of it whose amplicon - from the start of the forward
 * primer to the end of the reverse one - lies between the minimum and the maximum length; the primers do
 * not overlap. A pair's penalty is the sum of both primers' penalties, half a point per degree of
 * difference in melting temperature, and the penalty for the two pairing with each other. Only the
 * forward primers within reach are kept, so the contig is processed in one pass and in memory bounded by
 * the maximum amplicon length.
 * <p>
 * Of all pairs whose reverse primer starts within one stretch of the maximum amplicon length, only the
 * best is passed on, so that the pairs found spread over the genome instead of piling up where it suits
 * primers best.
 */
public class PrimerPairFinder {
	// How many of the best forward primers by their own penalties are tried with a reverse primer in full,
	// with the cross-dimer check.
	private static final int TRIED_FORWARDS = 3;

	private final int k;
	private final int minAmplicon;
	private final int maxAmplicon;
	private final double maxPenalty;
	private final PrimerRating rating;
	private final Consumer<PrimerPair> sink;

	private final Deque<Candidate> forwards;
	private final byte[] bases;
	private final byte[] reverse;
	private final Candidate[] tried;

	private String contig;
	private String taxid;
	private long bin;
	private PrimerPair binBest;

	// A k-mer usable as forward primer.
	private static class Candidate {
		final long pos;
		final byte[] bases;
		final double penalty;
		final double tm;
		double base;

		Candidate(long pos, byte[] bases, double penalty, double tm) {
			this.pos = pos;
			this.bases = bases;
			this.penalty = penalty;
			this.tm = tm;
		}
	}

	/**
	 * Creates a finder.
	 *
	 * @param k           the k-mer length, which is the primer length
	 * @param minAmplicon the minimum amplicon length
	 * @param maxAmplicon the maximum amplicon length
	 * @param maxPenalty  the largest penalty a primer may have
	 * @param rating      the rating of primers
	 * @param sink        where the best pair of each stretch goes
	 */
	public PrimerPairFinder(int k, int minAmplicon, int maxAmplicon, double maxPenalty, PrimerRating rating,
			Consumer<PrimerPair> sink) {
		this.k = k;
		this.minAmplicon = minAmplicon;
		this.maxAmplicon = maxAmplicon;
		this.maxPenalty = maxPenalty;
		this.rating = rating;
		this.sink = sink;
		forwards = new ArrayDeque<>();
		bases = new byte[k];
		reverse = new byte[k];
		tried = new Candidate[TRIED_FORWARDS];
	}

	/**
	 * Starts a contig.
	 *
	 * @param contig the contig's name
	 * @param taxid  the tax id the contig's pairs are for
	 */
	public void startContig(String contig, String taxid) {
		this.contig = contig;
		this.taxid = taxid;
		forwards.clear();
		bin = -1;
		binBest = null;
	}

	/**
	 * Takes the next specific k-mer of the contig. Positions must come in ascending order.
	 *
	 * @param pos  the 0-based start of the k-mer on the contig
	 * @param kmer the k-mer as it stands on the contig, encoded as {@link CGAT#kMerToLongStraight} does
	 */
	public void add(long pos, long kmer) {
		CGAT.longToKMerStraight(kmer, bases, 0, k);
		add(pos, bases);
	}

	/**
	 * Takes the next specific k-mer of the contig, as bases. Positions must come in ascending order.
	 *
	 * @param pos the 0-based start of the k-mer on the contig
	 * @param s   the k-mer as it stands on the contig
	 */
	public void add(long pos, byte[] s) {
		// Forward primers too far upstream for any amplicon with this one or a later one go.
		while (!forwards.isEmpty() && pos + k - forwards.peekFirst().pos > maxAmplicon) {
			forwards.pollFirst();
		}
		double cheap = rating.cheapPenalty(s);
		if (cheap > maxPenalty) {
			return;
		}
		rating.reverseComplement(s, reverse);
		double clampForward = rating.clampPenalty(s);
		double clampReverse = rating.clampPenalty(reverse);
		if (cheap + Math.min(clampForward, clampReverse) > maxPenalty) {
			return;
		}
		double self = rating.selfComplementarityPenalty(s, reverse);
		double forwardPenalty = cheap + self + clampForward + rating.threePrimePenalty(s, reverse);
		double reversePenalty = cheap + self + clampReverse + rating.threePrimePenalty(reverse, s);
		if (Math.min(forwardPenalty, reversePenalty) > maxPenalty) {
			return;
		}
		double tm = rating.meltingTemperature(s);
		if (reversePenalty <= maxPenalty) {
			pairWith(pos, reverse.clone(), reversePenalty, tm);
		}
		if (forwardPenalty <= maxPenalty) {
			forwards.addLast(new Candidate(pos, s.clone(), forwardPenalty, tm));
		}
	}

	// Pairs the reverse primer at 'pos' with the best forward primers within reach and keeps the best
	// pair of the current stretch.
	private void pairWith(long pos, byte[] reversePrimer, double reversePenalty, double reverseTm) {
		int n = 0;
		for (Candidate f : forwards) {
			long amplicon = pos + k - f.pos;
			if (f.pos + k > pos || amplicon < minAmplicon) {
				// The deque is ordered by position, so the rest are even closer.
				break;
			}
			f.base = f.penalty + reversePenalty + 0.5 * Math.abs(f.tm - reverseTm);
			// Keep the best few by this partial penalty, in 'tried'.
			if (n < tried.length) {
				tried[n++] = f;
			} else {
				int worst = 0;
				for (int i = 1; i < n; i++) {
					if (tried[i].base > tried[worst].base) {
						worst = i;
					}
				}
				if (f.base < tried[worst].base) {
					tried[worst] = f;
				}
			}
		}
		PrimerPair best = null;
		for (int i = 0; i < n; i++) {
			Candidate f = tried[i];
			double penalty = f.base + rating.crossDimerPenalty(f.bases, reversePrimer);
			PrimerPair pair = new PrimerPair(taxid, contig, f.pos, pos, (int) (pos + k - f.pos), f.bases,
					reversePrimer, f.penalty, reversePenalty, f.tm, reverseTm, penalty);
			if (best == null || PrimerPair.BEST_FIRST.compare(pair, best) < 0) {
				best = pair;
			}
			tried[i] = null;
		}
		if (best == null) {
			return;
		}
		long b = pos / maxAmplicon;
		if (b != bin) {
			flush();
			bin = b;
		}
		if (binBest == null || PrimerPair.BEST_FIRST.compare(best, binBest) < 0) {
			binBest = best;
		}
	}

	private void flush() {
		if (binBest != null) {
			sink.accept(binBest);
			binBest = null;
		}
	}

	/**
	 * Ends the contig, passing on the best pair of the last stretch.
	 */
	public void endContig() {
		flush();
		forwards.clear();
	}
}
