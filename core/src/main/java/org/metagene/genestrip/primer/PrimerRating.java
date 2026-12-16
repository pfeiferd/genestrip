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

import java.util.Arrays;

/**
 * Rates a sequence as a PCR primer by the usual rules of primer design. Each rule adds a penalty; the lower
 * the sum, the better:
 * <ul>
 * <li>a GC content within 40 to 60 %;</li>
 * <li>a GC clamp: one to three G or C among the five bases at the 3' end, preferably ending in one;</li>
 * <li>no run of four or more equal bases;</li>
 * <li>no dinucleotide repeated four or more times in a row;</li>
 * <li>little self-complementarity, which makes for hairpins and primer dimers, and the least at the
 * 3' end, where the polymerase starts.</li>
 * </ul>
 * The melting temperature is computed by the nearest-neighbor method of SantaLucia (1998) at 50 mM
 * Na<sup>+</sup> and 50 nM oligo, as Primer3 does by default.
 */
public class PrimerRating {
	// Nearest-neighbor enthalpies (kcal/mol) and entropies (cal/(K mol)), SantaLucia 1998, indexed by
	// 4 * first + second base (A=0, C=1, G=2, T=3) of the top strand read 5' to 3'.
	private static final double[] NN_DH = { -7.9, -8.4, -7.8, -7.2, -8.5, -8.0, -10.6, -7.8, -8.2, -9.8, -8.0, -8.4,
			-7.2, -8.2, -8.5, -7.9 };
	private static final double[] NN_DS = { -22.2, -22.4, -21.0, -20.4, -22.7, -19.9, -27.2, -21.0, -22.2, -24.4,
			-19.9, -22.4, -21.3, -22.2, -22.7, -22.2 };

	/**
	 * Returns the penalty of the rules that do not depend on the strand: GC content, runs and repeats. It
	 * is cheap and a lower bound of {@link #primerPenalty}, so it serves to drop hopeless sequences early.
	 *
	 * @param s the bases
	 * @return the penalty
	 */
	public double cheapPenalty(byte[] s) {
		return gcPenalty(s) + runPenalty(s) + repeatPenalty(s);
	}

	/**
	 * Returns the full penalty of a primer, read 5' to 3'.
	 *
	 * @param s       the primer's bases, 5' to 3'
	 * @param reverse the reverse complement of {@code s}
	 * @return the penalty
	 */
	public double primerPenalty(byte[] s, byte[] reverse) {
		return cheapPenalty(s) + selfComplementarityPenalty(s, reverse) + clampPenalty(s)
				+ threePrimePenalty(s, reverse);
	}

	/**
	 * Returns the penalty for two primers that pair with each other: the longest stretch of one that is
	 * also in the reverse complement of the other, beyond four, and their 3' ends, doubled, beyond three.
	 *
	 * @param a one primer, 5' to 3'
	 * @param b the other primer, 5' to 3'
	 * @return the penalty
	 */
	public double crossDimerPenalty(byte[] a, byte[] b) {
		byte[] ra = new byte[a.length];
		byte[] rb = new byte[b.length];
		reverseComplement(a, ra);
		reverseComplement(b, rb);
		return selfComplementarityPenalty(a, rb) + threePrimePenalty(a, rb) + threePrimePenalty(b, ra);
	}

	/**
	 * Returns the share of G and C.
	 *
	 * @param s the bases
	 * @return the GC content between 0 and 1
	 */
	public double gcContent(byte[] s) {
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
	public double gcPenalty(byte[] s) {
		return Math.max(0, Math.abs(gcContent(s) - 0.5) - 0.1) * 10;
	}

	/**
	 * Penalizes runs of equal bases: one per base of the longest run beyond three.
	 *
	 * @param s the bases
	 * @return the penalty
	 */
	public double runPenalty(byte[] s) {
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
	public double repeatPenalty(byte[] s) {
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
	public double clampPenalty(byte[] s) {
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
	 * Penalizes complementarity between {@code s} and the sequence whose reverse complement is
	 * {@code reverse} - with {@code s} itself, self-complementarity, which makes for hairpins and self
	 * dimers: one per base of the longest stretch of {@code s} that is also in {@code reverse}, beyond
	 * four.
	 *
	 * @param s       the bases
	 * @param reverse a reverse complement, of {@code s} or of another primer
	 * @return the penalty
	 */
	public double selfComplementarityPenalty(byte[] s, byte[] reverse) {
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
	 * Penalizes a 3' end that can pair with the sequence whose reverse complement is {@code reverse}, from
	 * which the polymerase would extend a primer dimer: two per base of the longest 3' end of {@code s}
	 * that is also in {@code reverse}, beyond three.
	 *
	 * @param s       the bases, 5' to 3'
	 * @param reverse a reverse complement, of {@code s} or of another primer
	 * @return the penalty
	 */
	public double threePrimePenalty(byte[] s, byte[] reverse) {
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
	 * Writes the reverse complement of {@code s} into {@code target}.
	 *
	 * @param s      the bases
	 * @param target the array to write to, of the same length
	 */
	public void reverseComplement(byte[] s, byte[] target) {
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
	public double meltingTemperature(byte[] s) {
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
