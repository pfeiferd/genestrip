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

import java.io.IOException;
import java.io.OutputStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.PriorityQueue;

import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.store.KMerStore.IndexedKMerStoreVisitor;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.util.CGAT;

/**
 * Writes, instead of all <i>k</i>-mers of a tax id, only the ones best suited as PCR primers, a fixed
 * number per output file.
 * <p>
 * Every <i>k</i>-mer is taken whole, as a primer of length <i>k</i>: the database vouches for the
 * specificity of the whole <i>k</i>-mer and not of a part of it. It is rated by the usual rules of primer
 * design, each of which adds a penalty; the lower the sum, the better:
 * <ul>
 * <li>a GC content within 40 to 60 %;</li>
 * <li>a GC clamp: one to three G or C among the five bases at the 3' end, preferably ending in one;</li>
 * <li>no run of four or more equal bases;</li>
 * <li>no dinucleotide repeated four or more times in a row;</li>
 * <li>little self-complementarity, which makes for hairpins and primer dimers, and the least at the
 * 3' end, where the polymerase starts.</li>
 * </ul>
 * The 3' rules depend on the strand, so both orientations of a <i>k</i>-mer are rated and the better one
 * is written. Overlapping <i>k</i>-mers of one region of a genome are near-copies of each other, so a
 * <i>k</i>-mer that overlaps an already chosen one by half its length or more is only taken if there are
 * not enough others. The melting temperature, by the nearest-neighbor method of SantaLucia (1998) at
 * 50 mM Na<sup>+</sup> and 50 nM oligo, is written with each primer for information; the GC content
 * already steers it.
 */
public class PrimerFastqGenerator extends KMerFastqGenerator {
	// How many more candidates than primers are kept, for the choice of non-overlapping ones.
	private static final int CANDIDATE_FACTOR = 50;

	// Nearest-neighbor enthalpies (kcal/mol) and entropies (cal/(K mol)), SantaLucia 1998, indexed by
	// 4 * first + second base (A=0, C=1, G=2, T=3) of the top strand read 5' to 3'.
	private static final double[] NN_DH = { -7.9, -8.4, -7.8, -7.2, -8.5, -8.0, -10.6, -7.8, -8.2, -9.8, -8.0, -8.4,
			-7.2, -8.2, -8.5, -7.9 };
	private static final double[] NN_DS = { -22.2, -22.4, -21.0, -20.4, -22.7, -19.9, -27.2, -21.0, -22.2, -24.4,
			-19.9, -22.4, -21.3, -22.2, -22.7, -22.2 };

	private final int count;

	/**
	 * Creates the generator.
	 *
	 * @param database the database whose k-mers are rated
	 * @param count    the number of primers per output file
	 */
	public PrimerFastqGenerator(Database database, int count) {
		super(database);
		this.count = count;
	}

	/** A rated k-mer, in the orientation that is written. */
	protected static class Candidate {
		final long kmer;
		final byte[] bases;
		final String taxid;
		final double penalty;

		Candidate(long kmer, byte[] bases, String taxid, double penalty) {
			this.kmer = kmer;
			this.bases = bases;
			this.taxid = taxid;
			this.penalty = penalty;
		}
	}

	// Best first: lower penalty, then the lower k-mer, so that the choice does not depend on the order
	// in which the store is visited.
	private static final Comparator<Candidate> BEST_FIRST = Comparator.comparingDouble((Candidate c) -> c.penalty)
			.thenComparingLong(c -> c.kmer);

	@Override
	public void generateFastq(OutputStream out, String taxid, String header, boolean withDesc) throws IOException {
		int k = data.length;
		int keep = Math.max(count, count * CANDIDATE_FACTOR);
		// Worst on top, so that it is the one to go when a better candidate comes.
		PriorityQueue<Candidate> heap = new PriorityQueue<>(BEST_FIRST.reversed());
		byte[] straight = new byte[k];
		byte[] reverse = new byte[k];
		kmerStore.visit(new IndexedKMerStoreVisitor<SmallTaxTree.SmallTaxIdNode>() {
			@Override
			public void nextValue(KMerStore<SmallTaxTree.SmallTaxIdNode> trie, long kmer, int index, long i) {
				SmallTaxTree.SmallTaxIdNode node = kmerStore.getValueForIndex(index);
				if (!isMatchingNode(node, taxid, withDesc)) {
					return;
				}
				double bound = heap.size() < keep ? Double.MAX_VALUE : heap.peek().penalty;
				CGAT.longToKMerStraight(kmer, straight, 0, k);
				// The cheap rules first: a k-mer that is already worse than the worst kept one is
				// dropped before the quadratic self-complementarity checks.
				double penalty = gcPenalty(straight) + runPenalty(straight) + repeatPenalty(straight);
				if (penalty > bound) {
					return;
				}
				reverseComplement(straight, reverse);
				double forward = clampPenalty(straight);
				double backward = clampPenalty(reverse);
				if (penalty + Math.min(forward, backward) > bound) {
					return;
				}
				penalty += selfComplementarityPenalty(straight, reverse);
				forward += threePrimePenalty(straight, reverse);
				backward += threePrimePenalty(reverse, straight);
				boolean useForward = forward <= backward;
				penalty += useForward ? forward : backward;
				if (penalty > bound || (penalty == bound && heap.size() >= keep && kmer > heap.peek().kmer)) {
					return;
				}
				heap.add(new Candidate(kmer, (useForward ? straight : reverse).clone(), node.getTaxId(), penalty));
				if (heap.size() > keep) {
					heap.poll();
				}
			}
		});
		List<Candidate> sorted = new ArrayList<>(heap);
		sorted.sort(BEST_FIRST);

		FastQWriter writer = new FastQWriter(GENESTRIP_ID + ":" + header, out);
		writer.start();
		for (Candidate c : choose(sorted)) {
			writer.addRead(c.taxid, c.bases, describe(c));
		}
		writer.done();
	}

	/**
	 * Chooses the primers from the candidates, best first, passing over a candidate that overlaps an
	 * already chosen one by half the k-mer length or more, unless there are not enough others.
	 *
	 * @param sorted the candidates, best first
	 * @return the chosen primers, at most {@code count}
	 */
	protected List<Candidate> choose(List<Candidate> sorted) {
		List<Candidate> chosen = new ArrayList<>();
		List<Candidate> passed = new ArrayList<>();
		byte[] reverse = new byte[data.length];
		for (Candidate c : sorted) {
			if (chosen.size() == count) {
				break;
			}
			boolean overlaps = false;
			for (Candidate d : chosen) {
				reverseComplement(d.bases, reverse);
				if (overlap(c.bases, d.bases) * 2 >= data.length || overlap(c.bases, reverse) * 2 >= data.length) {
					overlaps = true;
					break;
				}
			}
			(overlaps ? passed : chosen).add(c);
		}
		for (int i = 0; chosen.size() < count && i < passed.size(); i++) {
			chosen.add(passed.get(i));
		}
		chosen.sort(BEST_FIRST);
		return chosen;
	}

	/**
	 * Returns what is written after a primer's name: its penalty, GC content and melting temperature.
	 *
	 * @param c the primer
	 * @return the description
	 */
	protected String describe(Candidate c) {
		return String.format(Locale.ROOT, "penalty=%.2f gc=%.1f tm=%.1f", c.penalty, 100 * gcContent(c.bases),
				meltingTemperature(c.bases));
	}

	/**
	 * Returns the share of G and C.
	 *
	 * @param s the bases
	 * @return the GC content between 0 and 1
	 */
	protected double gcContent(byte[] s) {
		int gc = 0;
		for (byte b : s) {
			if (b == 'G' || b == 'C') {
				gc++;
			}
		}
		return ((double) gc) / s.length;
	}

	/**
	 * Penalizes a GC content outside 40 to 60 %: one per ten percentage points beyond.
	 *
	 * @param s the bases
	 * @return the penalty
	 */
	protected double gcPenalty(byte[] s) {
		return Math.max(0, Math.abs(gcContent(s) - 0.5) - 0.1) * 10;
	}

	/**
	 * Penalizes runs of equal bases: one per base of the longest run beyond three.
	 *
	 * @param s the bases
	 * @return the penalty
	 */
	protected double runPenalty(byte[] s) {
		int max = 1;
		int run = 1;
		for (int i = 1; i < s.length; i++) {
			run = s[i] == s[i - 1] ? run + 1 : 1;
			max = Math.max(max, run);
		}
		return Math.max(0, max - 3);
	}

	/**
	 * Penalizes dinucleotide repeats such as {@code ATATATAT}: one per repeat of the longest beyond three.
	 *
	 * @param s the bases
	 * @return the penalty
	 */
	protected double repeatPenalty(byte[] s) {
		int max = 1;
		for (int start = 0; start + 1 < s.length; start++) {
			if (s[start] == s[start + 1]) {
				continue;
			}
			int repeats = 1;
			for (int j = start + 2; j + 1 < s.length && s[j] == s[start] && s[j + 1] == s[start + 1]; j += 2) {
				repeats++;
			}
			max = Math.max(max, repeats);
		}
		return Math.max(0, max - 3);
	}

	/**
	 * Penalizes a missing or too strong GC clamp: none among the last five bases costs one, each beyond
	 * three costs one, and a last base other than G or C costs a half.
	 *
	 * @param s the bases, 5' to 3'
	 * @return the penalty
	 */
	protected double clampPenalty(byte[] s) {
		int gc = 0;
		for (int i = Math.max(0, s.length - 5); i < s.length; i++) {
			if (s[i] == 'G' || s[i] == 'C') {
				gc++;
			}
		}
		double penalty = gc == 0 ? 1 : Math.max(0, gc - 3);
		byte last = s[s.length - 1];
		if (last != 'G' && last != 'C') {
			penalty += 0.5;
		}
		return penalty;
	}

	/**
	 * Penalizes self-complementarity, where the primer folds onto itself or pairs with a copy of itself:
	 * one per base of the longest stretch that is also in its reverse complement, beyond four.
	 *
	 * @param s       the bases
	 * @param reverse the reverse complement of {@code s}
	 * @return the penalty
	 */
	protected double selfComplementarityPenalty(byte[] s, byte[] reverse) {
		int max = 0;
		int[] prev = new int[reverse.length + 1];
		int[] cur = new int[reverse.length + 1];
		for (int i = 1; i <= s.length; i++) {
			for (int j = 1; j <= reverse.length; j++) {
				cur[j] = s[i - 1] == reverse[j - 1] ? prev[j - 1] + 1 : 0;
				max = Math.max(max, cur[j]);
			}
			int[] t = prev;
			prev = cur;
			cur = t;
		}
		return Math.max(0, max - 4);
	}

	/**
	 * Penalizes a 3' end that can pair with the primer itself, from which the polymerase would extend a
	 * primer dimer: two per base of the longest 3' end that is also in the reverse complement, beyond
	 * three.
	 *
	 * @param s       the bases, 5' to 3'
	 * @param reverse the reverse complement of {@code s}
	 * @return the penalty
	 */
	protected double threePrimePenalty(byte[] s, byte[] reverse) {
		int best = 0;
		for (int len = 1; len <= s.length; len++) {
			if (!contains(reverse, s, s.length - len, len)) {
				break;
			}
			best = len;
		}
		return 2 * Math.max(0, best - 3);
	}

	// Whether 'part' (len bases from 'from') occurs in 's'.
	private boolean contains(byte[] s, byte[] part, int from, int len) {
		outer: for (int i = 0; i + len <= s.length; i++) {
			for (int j = 0; j < len; j++) {
				if (s[i + j] != part[from + j]) {
					continue outer;
				}
			}
			return true;
		}
		return false;
	}

	/**
	 * Returns the longest overlap of the end of one sequence with the start of the other, either way
	 * round.
	 *
	 * @param a one sequence
	 * @param b the other, of the same length
	 * @return the length of the overlap
	 */
	protected int overlap(byte[] a, byte[] b) {
		int max = 0;
		for (int len = a.length - 1; len > max; len--) {
			if (regionEquals(a, a.length - len, b, 0, len) || regionEquals(b, b.length - len, a, 0, len)) {
				max = len;
			}
		}
		return max;
	}

	private boolean regionEquals(byte[] a, int aFrom, byte[] b, int bFrom, int len) {
		for (int i = 0; i < len; i++) {
			if (a[aFrom + i] != b[bFrom + i]) {
				return false;
			}
		}
		return true;
	}

	/**
	 * Writes the reverse complement of {@code s} into {@code target}.
	 *
	 * @param s      the bases
	 * @param target the array to write to, of the same length
	 */
	protected void reverseComplement(byte[] s, byte[] target) {
		for (int i = 0; i < s.length; i++) {
			byte b = s[s.length - 1 - i];
			target[i] = (byte) (b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : 'C');
		}
	}

	/**
	 * Returns the melting temperature by the nearest-neighbor method with the unified parameters of
	 * SantaLucia (1998), at 50 mM Na<sup>+</sup> and 50 nM oligo, as Primer3 computes it by default.
	 *
	 * @param s the bases
	 * @return the melting temperature in degrees Celsius
	 */
	protected double meltingTemperature(byte[] s) {
		double dh = 0;
		double ds = 0;
		for (int i = 0; i + 1 < s.length; i++) {
			int idx = 4 * baseIndex(s[i]) + baseIndex(s[i + 1]);
			dh += NN_DH[idx];
			ds += NN_DS[idx];
		}
		for (byte end : new byte[] { s[0], s[s.length - 1] }) {
			if (end == 'G' || end == 'C') {
				dh += 0.1;
				ds += -2.8;
			} else {
				dh += 2.3;
				ds += 4.1;
			}
		}
		byte[] reverse = new byte[s.length];
		reverseComplement(s, reverse);
		boolean selfComplementary = Arrays.equals(s, reverse);
		if (selfComplementary) {
			ds += -1.4;
		}
		ds += 0.368 * (s.length - 1) * Math.log(0.05);
		double ct = 50e-9;
		double r = 1.987;
		return 1000 * dh / (ds + r * Math.log(selfComplementary ? ct : ct / 4)) - 273.15;
	}

	private int baseIndex(byte b) {
		switch (b) {
		case 'A':
			return 0;
		case 'C':
			return 1;
		case 'G':
			return 2;
		default:
			return 3;
		}
	}
}
