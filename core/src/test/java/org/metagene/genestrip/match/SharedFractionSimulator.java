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
package org.metagene.genestrip.match;

import java.util.Arrays;
import java.util.Random;
import java.util.function.Consumer;

/**
 * Simulates isolates and their reads against one database node, as described in
 * {@code SharedFraction.md}: a circular genome carries runs of k-mers specific to the node, an isolate
 * lacks some of them through deletions and SNPs, and reads drawn from it hit the node's k-mers in runs.
 * Used by {@link SharedFractionSimulationTest} and {@link SharedFractionFigures}.
 */
class SharedFractionSimulator {
	static final int K = 31;
	static final int L = 150;
	static final int W = L - K + 1;

	private final int g;
	private final boolean[] specific;

	/**
	 * @param random    the source of the node's k-mers
	 * @param g         the genome length in k-mer positions
	 * @param share     the share of the genome in node-specific runs
	 * @param runLength the mean length of these runs
	 */
	SharedFractionSimulator(Random random, int g, double share, int runLength) {
		this.g = g;
		specific = new boolean[g];
		runs(random, specific, share, runLength);
	}

	/**
	 * @param random         the source of the isolate's losses
	 * @param deletedShare   the share of the genome deleted in the isolate
	 * @param deletionLength the mean length of a deletion
	 * @param snpRate        the SNP rate per base
	 */
	Isolate isolate(Random random, double deletedShare, int deletionLength, double snpRate) {
		return new Isolate(random, deletedShare, deletionLength, snpRate);
	}

	private void runs(Random random, boolean[] mask, double share, int meanLength) {
		int marked = 0;
		while (marked < share * g) {
			int start = random.nextInt(g);
			int length = Math.max(1, (int) (-meanLength * Math.log(1 - random.nextDouble())));
			for (int i = 0; i < length; i++) {
				int p = (start + i) % g;
				if (!mask[p]) {
					mask[p] = true;
					marked++;
				}
			}
		}
	}

	/** The counts after a sample of reads, as the matcher would report them for the node. */
	static class Counts implements Cloneable {
		long n, c, u, f1, f2, runs, runSquares;

		double x() {
			return (double) c / n;
		}

		double b() {
			return SharedFractionEstimator.runLength(runSquares, runs);
		}

		double[] endpoint(SharedFractionEstimator estimator) {
			return estimator.endpointInterval(c, u, n, b());
		}

		double[] chao(SharedFractionEstimator estimator) {
			return estimator.chaoInterval(u, f1, f2, n, b());
		}

		@Override
		protected Counts clone() {
			try {
				return (Counts) super.clone();
			} catch (CloneNotSupportedException e) {
				throw new IllegalStateException(e);
			}
		}
	}

	/** An isolate: the genome with the node's k-mers, less the isolate's losses. */
	class Isolate {
		final boolean[] deleted = new boolean[g];
		final boolean[] present = new boolean[g];
		final int n;
		final int m;
		final double pi;

		private Isolate(Random random, double deletedShare, int deletionLength, double snpRate) {
			runs(random, deleted, deletedShare, deletionLength);
			boolean[] destroyed = new boolean[g];
			for (int i = 0; i < g; i++) {
				if (random.nextDouble() < snpRate) {
					// A SNP at base i destroys the k-mers starting at i - k + 1 .. i.
					for (int d = 0; d < K; d++) {
						destroyed[Math.floorMod(i - d, g)] = true;
					}
				}
			}
			int count = 0, shared = 0;
			for (int i = 0; i < g; i++) {
				present[i] = specific[i] && !deleted[i] && !destroyed[i];
				count += specific[i] ? 1 : 0;
				shared += present[i] ? 1 : 0;
			}
			n = count;
			m = shared;
			pi = (double) shared / count;
		}

		/**
		 * Read-start weights for a plasmid: one stretch holding {@code share} of the shared k-mers is
		 * covered {@code copies} times as often as the rest.
		 */
		double[] plasmidWeights(Random random, double share, double copies) {
			double[] weights = new double[g];
			Arrays.fill(weights, 1);
			int[] shared = new int[g];
			int count = 0;
			for (int i = 0; i < g; i++) {
				if (present[i]) {
					shared[count++] = i;
				}
			}
			int first = random.nextInt(count - (int) (share * count));
			for (int i = shared[first]; i <= shared[first + (int) (share * count)]; i++) {
				weights[i] = copies;
			}
			return weights;
		}

		/**
		 * Read-start weights constant on 1 kb windows and gamma-distributed across them, with mean one and
		 * the given shape (coefficient of variation {@code 1 / sqrt(shape)}).
		 */
		double[] gammaWeights(Random random, double shape) {
			double[] weights = new double[g];
			for (int window = 0; window * 1000 < g; window++) {
				double w = gamma(random, shape) / shape;
				for (int i = window * 1000; i < Math.min(g, (window + 1) * 1000); i++) {
					weights[i] = w;
				}
			}
			return weights;
		}

		Counts sample(Random random, double x, double[] weights, double errorRate) {
			return sample(random, x, weights, errorRate, 0, null);
		}

		/**
		 * Draws reads until the hits reach {@code x} per stored k-mer. Reads start at random,
		 * proportionally to {@code weights} if given; reads from a deleted segment do not exist. With an
		 * error rate, each base is wrong with that probability, and a k-mer spanning a wrong base does not
		 * hit. If {@code recorder} is given, it gets a copy of the counts whenever the hits per stored
		 * k-mer have grown by {@code step}, and at the end.
		 */
		Counts sample(Random random, double x, double[] weights, double errorRate, double step,
				Consumer<Counts> recorder) {
			double[] cumulative = new double[g];
			double total = 0;
			for (int i = 0; i < g; i++) {
				total += deleted[i] ? 0 : (weights == null ? 1 : weights[i]);
				cumulative[i] = total;
			}
			int[] hits = new int[g];
			boolean[] error = new boolean[L];
			Counts counts = new Counts();
			counts.n = n;
			double nextRecord = step;
			while (counts.c < x * n) {
				int start = Arrays.binarySearch(cumulative, random.nextDouble() * total);
				start = start < 0 ? -start - 1 : start;
				if (deleted[start] || deleted[(start + L - 1) % g]) {
					continue;
				}
				for (int j = 0; j < L; j++) {
					error[j] = errorRate > 0 && random.nextDouble() < errorRate;
				}
				int errorsInKMer = 0;
				for (int j = 0; j < K - 1; j++) {
					errorsInKMer += error[j] ? 1 : 0;
				}
				int run = 0;
				for (int i = 0; i < W; i++) {
					errorsInKMer += error[i + K - 1] ? 1 : 0;
					int p = (start + i) % g;
					if (present[p] && errorsInKMer == 0) {
						int old = hits[p]++;
						counts.c++;
						if (old == 0) {
							counts.u++;
							counts.f1++;
						} else if (old == 1) {
							counts.f1--;
							counts.f2++;
						} else if (old == 2) {
							counts.f2--;
						}
						run++;
					} else if (run > 0) {
						counts.runs += run;
						counts.runSquares += (long) run * run;
						run = 0;
					}
					errorsInKMer -= error[i] ? 1 : 0;
				}
				if (run > 0) {
					counts.runs += run;
					counts.runSquares += (long) run * run;
				}
				if (recorder != null && counts.x() >= nextRecord) {
					recorder.accept(counts.clone());
					nextRecord = (Math.floor(counts.x() / step) + 1) * step;
				}
			}
			if (recorder != null) {
				recorder.accept(counts.clone());
			}
			return counts;
		}
	}

	/** Marsaglia and Tsang's method for a gamma variable with the given shape and scale one. */
	private static double gamma(Random random, double shape) {
		double d = shape - 1.0 / 3;
		double c = 1 / Math.sqrt(9 * d);
		while (true) {
			double z = random.nextGaussian();
			double v = Math.pow(1 + c * z, 3);
			if (v > 0 && Math.log(random.nextDouble()) < z * z / 2 + d - d * v + d * Math.log(v)) {
				return d * v;
			}
		}
	}
}
