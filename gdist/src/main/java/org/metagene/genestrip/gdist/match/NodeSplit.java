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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.SharedFractionEstimator;

/**
 * Splits the hits of a node into a deep and a thin part and says how much of the node each covers.
 * <p>
 * The hits at a node can be of two kinds at once. A few k-mers are hit as often as an abundant organism
 * that shares them, and many k-mers are hit once by an organism of the node that is thinly covered, or
 * by sequencing errors in the reads of another one. One depth read from all hits fits neither. A part
 * has a number of k-mers {@code B} and a depth {@code lambda}, the mean hits of each of them.
 * <p>
 * The deep part is read from the k-mers hit three times or more, {@code n3}. Their mean hits give its
 * depth by {@code E[X | X >= 3]} for a Poisson variable, and their number its size,
 * {@code B = n3 / P(X >= 3)}. There is a deep part only if it is deeper than the k-mers hit once and
 * twice are, {@code lambda > 2 f2 / f1}, and if a k-mer was hit more than three times. Otherwise the
 * k-mers hit once, twice and three times or more are of one depth, and there is one part, read from all
 * hits as without the counters (see below): a depth read from the k-mers hit three times alone would go
 * to zero and a size to anything, and Chao's estimate of a thin part, which holds for a small depth
 * only, would grow exponentially with a depth read from the k-mers hit once and twice. That is the case
 * of bleed-through, which hits a few short stretches of a relative as deep as the organism, so that
 * the k-mers hit once and twice are only the edges of these stretches.
 * <p>
 * The thin part is read from what the deep part leaves of the k-mers hit once and twice,
 * {@code r1 = f1 - B P(X = 1)} and {@code r2 = f2 - B P(X = 2)}: its depth is {@code 2 r2 / r1} and
 * its size {@code r1 / (lambda e^-lambda)}, which is Chao's estimate. That estimate is smallest at a
 * depth of one and grows above it, where fewer k-mers should be left unhit, not more: above a depth of
 * one the size is the part's hits over its depth, at least the k-mers hit once and twice. Without a
 * k-mer hit twice its depth cannot be read, and its size is taken as the k-mers that were hit,
 * {@code r1}: sequencing errors make such parts at the nodes of relatives, and taken as large they
 * would pass for a genome that is thinly covered.
 * <p>
 * A part covers the share {@code B / (g N)} of what a genome holds at the node, with {@code N} the
 * node's k-mers in the database and {@code g} the share of them one genome of the node's taxon carries.
 * The cover of the larger part is the shared fraction {@code f}: the share of the k-mers a genome has at
 * the node that the organism in the sample holds.
 * <p>
 * The hits once and twice are only known with {@code kmerHitCounterBits=2}. Without them there is one
 * part, read from all hits.
 */
public class NodeSplit {
	/** One part of the hits of a node. */
	public static class Part {
		private final double kmers;
		private final double depth;
		private final double hits;
		private final double cover;
		private final double coverLow;
		private final double coverHigh;

		/**
		 * Creates the part.
		 *
		 * @param kmers     the k-mers of the node the part has, hit or not
		 * @param depth     the mean hits of each of them, {@code NaN} where it cannot be read
		 * @param hits      the hits of the part
		 * @param cover     the share of what a genome holds at the node that the part covers
		 * @param coverLow  the lower bound of the confidence interval of the cover
		 * @param coverHigh the upper bound, infinite where the size of the part is not bounded above
		 */
		public Part(double kmers, double depth, double hits, double cover, double coverLow, double coverHigh) {
			this.kmers = kmers;
			this.depth = depth;
			this.hits = hits;
			this.cover = cover;
			this.coverLow = coverLow;
			this.coverHigh = coverHigh;
		}

		/**
		 * Returns the k-mers of the node the part has, hit or not.
		 *
		 * @return the number of k-mers
		 */
		public double getKMers() {
			return kmers;
		}

		/**
		 * Returns the mean hits of a k-mer of the part.
		 *
		 * @return the depth, {@code NaN} where it cannot be read
		 */
		public double getDepth() {
			return depth;
		}

		/**
		 * Returns the hits of the part.
		 *
		 * @return the hits
		 */
		public double getHits() {
			return hits;
		}

		/**
		 * Returns the share of what a genome holds at the node that the part covers.
		 *
		 * @return the cover; above one where more k-mers are hit than one genome carries
		 */
		public double getCover() {
			return cover;
		}

		/**
		 * Returns the lower bound of the confidence interval of the cover.
		 *
		 * @return the bound
		 */
		public double getCoverLow() {
			return coverLow;
		}

		/**
		 * Returns the upper bound of the confidence interval of the cover.
		 *
		 * @return the bound, infinite where the size of the part is not bounded above
		 */
		public double getCoverHigh() {
			return coverHigh;
		}
	}

	/** The two parts of a node. */
	public static class Split {
		private final Part deep;
		private final Part thin;

		/**
		 * Creates the split.
		 *
		 * @param deep the deep part, or {@code null} if there is none
		 * @param thin the thin part, or {@code null} if there is none
		 */
		public Split(Part deep, Part thin) {
			this.deep = deep;
			this.thin = thin;
		}

		/**
		 * Returns the deep part.
		 *
		 * @return the part, or {@code null} if there is none
		 */
		public Part getDeep() {
			return deep;
		}

		/**
		 * Returns the thin part.
		 *
		 * @return the part, or {@code null} if there is none
		 */
		public Part getThin() {
			return thin;
		}

		/**
		 * Returns the part with the more k-mers. Its cover is the shared fraction of the node.
		 *
		 * @return the part, or {@code null} if the node has no hits
		 */
		public Part getLarger() {
			if (deep == null) {
				return thin;
			}
			return thin == null || deep.getKMers() >= thin.getKMers() ? deep : thin;
		}

		/**
		 * Returns the greatest cover of a part: a genome of the node is taken as possibly present if one
		 * part covers enough of the node.
		 *
		 * @return the cover, zero if the node has no hits
		 */
		public double getMaxCover() {
			return Math.max(deep == null ? 0 : deep.getCover(), thin == null ? 0 : thin.getCover());
		}
	}

	private final double z;

	/**
	 * Creates the split.
	 *
	 * @param confidence the confidence level of the intervals of the covers
	 */
	public NodeSplit(double confidence) {
		this.z = SharedFractionEstimator.normalQuantile(1 - (1 - confidence) / 2);
	}

	/**
	 * Splits the hits of a node.
	 *
	 * @param counts      the node's counts
	 * @param genomeShare the share of the node's k-mers one genome of its taxon carries, in (0, 1], or
	 *                    {@code NaN} for one
	 * @return the split, or {@code null} if the node has no k-mers in the database or none hit
	 */
	public Split split(CountsPerTaxid counts, double genomeShare) {
		double g = Double.isNaN(genomeShare) || genomeShare <= 0 ? 1 : Math.min(1, genomeShare);
		long n = counts.getDbKMers();
		long u = counts.getUniqueKMers();
		long s = counts.getKMers();
		if (n <= 0 || u <= 0) {
			return null;
		}
		Long once = counts.getKMersHitOnce();
		Long twice = counts.getKMersHitTwice();
		if (once == null || twice == null) {
			return new Split(null, onePart(u, s, n, g));
		}
		return split(u, s, once, twice, n, g);
	}

	/**
	 * Splits the hits of a node of which the k-mers hit once and twice are known.
	 *
	 * @param u  the distinct k-mers hit
	 * @param s  the hits
	 * @param f1 the k-mers hit once
	 * @param f2 the k-mers hit twice
	 * @param n  the node's k-mers in the database
	 * @param g  the share of them one genome carries
	 * @return the split
	 */
	protected Split split(long u, long s, long f1, long f2, long n, double g) {
		long n3 = u - f1 - f2;
		long s3 = s - f1 - 2 * f2;
		Part deep = null;
		double deepKMers = 0;
		double deepHits = 0;
		double p1 = 0;
		double p2 = 0;
		if (n3 > 0 && s3 > 3 * n3) {
			double lambda = depthAtLeast3(s3 / (double) n3);
			if (f1 > 0 && f2 > 0 && lambda <= 2.0 * f2 / f1) {
				// One depth for all k-mers hit: one part, read from all hits.
				return new Split(null, onePart(u, s, n, g));
			} else {
				double p0 = Math.exp(-lambda);
				p1 = p0 * lambda;
				p2 = p1 * lambda / 2;
				double atLeast3 = atLeast3(lambda);
				deepKMers = Math.min(n, n3 / atLeast3);
				deepHits = Math.min(s, deepKMers * lambda);
				// The k-mers hit at least three times are taken as Poisson, so their count carries a
				// relative error of 1/sqrt(n3); the size falls as the depth rises, so the low bound of the
				// depth gives the high bound of the size.
				double countFactor = Math.exp(z / Math.sqrt(n3));
				double[] bounds = depthInterval(s3 / (double) n3, n3);
				double high = bounds[0] <= 0 ? Double.POSITIVE_INFINITY : Math.min(n, n3 * countFactor / atLeast3(bounds[0]));
				double low = Math.min(deepKMers, n3 / countFactor / atLeast3(bounds[1]));
				deep = new Part(deepKMers, lambda, deepHits, deepKMers / (g * n), low / (g * n), high / (g * n));
			}
		}
		double r1 = Math.max(0, f1 - deepKMers * p1);
		double r2 = Math.max(0, f2 - deepKMers * p2);
		Part thin = null;
		if (r1 > 0) {
			double rest = n - deepKMers;
			double hits = Math.max(0, s - deepHits);
			if (r2 > 0) {
				double lambda = Math.max(2 * r2 / r1, 1e-3);
				double kmers = Math.min(rest,
						lambda <= 1 ? r1 / (lambda * Math.exp(-lambda)) : Math.max(r1 + r2, hits / lambda));
				// The size is about r1^2 / (2 r2), with Poisson counts r1 and r2.
				double factor = Math.exp(z * Math.sqrt(4 / r1 + 1 / r2));
				double low = Math.min(kmers, Math.max(r1 + r2, kmers / factor));
				double high = Math.min(rest, kmers * factor);
				thin = new Part(kmers, lambda, hits, kmers / (g * n), low / (g * n), high / (g * n));
			} else {
				// No k-mer hit twice: the depth cannot be read and the size is not bounded above.
				double kmers = Math.min(rest, r1);
				thin = new Part(kmers, Double.NaN, hits, kmers / (g * n), kmers / (g * n), Double.POSITIVE_INFINITY);
			}
		} else if (deep != null && deepHits < s) {
			// All hits are those of the deep part.
			deep = new Part(deep.getKMers(), deep.getDepth(), s, deep.getCover(), deep.getCoverLow(),
					deep.getCoverHigh());
		}
		return new Split(deep, thin);
	}

	/**
	 * Returns the one part of a node of which only the hits and the distinct k-mers hit are known.
	 *
	 * @param u the distinct k-mers hit
	 * @param s the hits
	 * @param n the node's k-mers in the database
	 * @param g the share of them one genome carries
	 * @return the part
	 */
	protected Part onePart(long u, long s, long n, double g) {
		if (s <= u) {
			// Every k-mer hit once: the depth cannot be read and the size is not bounded above.
			return new Part(u, Double.NaN, s, u / (g * n), u / (g * n), Double.POSITIVE_INFINITY);
		}
		double mean = s / (double) u;
		double lambda = depthAtLeast1(mean);
		double kmers = Math.min(n, u / hitShare(lambda));
		double countFactor = Math.exp(z / Math.sqrt(u));
		// The spread of the mean hits of the k-mers hit, by the delta method on the zero-truncated mean.
		double se = Math.sqrt(Math.max(0, varianceAtLeast1(lambda)) / u);
		double lambdaLow = mean - z * se > 1 ? depthAtLeast1(mean - z * se) : 0;
		double lambdaHigh = depthAtLeast1(mean + z * se);
		double high = lambdaLow <= 0 ? Double.POSITIVE_INFINITY : Math.min(n, u * countFactor / hitShare(lambdaLow));
		double low = Math.min(kmers, u / countFactor / hitShare(lambdaHigh));
		return new Part(kmers, lambda, s, kmers / (g * n), low / (g * n), high / (g * n));
	}

	// The depths between which the observed mean hits of the k-mers hit at least three times lie within z
	// standard errors of the expected one; the lower one is zero if even a depth of zero is.
	private double[] depthInterval(double meanHits, double count) {
		double top = Math.max(2 * meanHits, 3);
		while (meanAtLeast3(top) - z * Math.sqrt(varianceAtLeast3(top) / count) <= meanHits && top < 1e9) {
			top *= 2;
		}
		double lo = 0;
		double hi = top;
		for (int i = 0; i < 200; i++) {
			double mid = (lo + hi) / 2;
			if (meanAtLeast3(mid) + z * Math.sqrt(varianceAtLeast3(mid) / count) < meanHits) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		double lower = meanHits <= 3 ? 0 : hi;
		lo = 0;
		hi = top;
		for (int i = 0; i < 200; i++) {
			double mid = (lo + hi) / 2;
			if (meanAtLeast3(mid) - z * Math.sqrt(varianceAtLeast3(mid) / count) <= meanHits) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		return new double[] { lower, lo };
	}

	/**
	 * Solves for the depth at which the k-mers hit at least three times are hit {@code meanHits} times on
	 * average.
	 *
	 * @param meanHits the mean hits per k-mer hit at least three times, above three
	 * @return the depth
	 */
	protected double depthAtLeast3(double meanHits) {
		double lo = 1e-9;
		double hi = Math.max(2 * meanHits, 3);
		for (int i = 0; i < 200; i++) {
			double mid = (lo + hi) / 2;
			if (meanAtLeast3(mid) < meanHits) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		return (lo + hi) / 2;
	}

	/**
	 * Solves {@code meanHits = lambda / (1 - e^-lambda)} for the depth at which the k-mers hit are hit
	 * {@code meanHits} times on average.
	 *
	 * @param meanHits the mean hits per k-mer hit, above one
	 * @return the depth
	 */
	protected double depthAtLeast1(double meanHits) {
		double lo = 1e-12;
		double hi = Math.max(2 * meanHits, 1);
		for (int i = 0; i < 200; i++) {
			double mid = (lo + hi) / 2;
			if (mid / hitShare(mid) < meanHits) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		return (lo + hi) / 2;
	}

	// P(X >= 1) for a Poisson variable at lambda.
	private double hitShare(double lambda) {
		return -Math.expm1(-lambda);
	}

	// P(X >= 3) for a Poisson variable at lambda.
	private double atLeast3(double lambda) {
		double p0 = Math.exp(-lambda);
		double p1 = p0 * lambda;
		return Math.max(1e-300, -Math.expm1(-lambda) - p1 - p1 * lambda / 2);
	}

	// E[X | X >= 3] for a Poisson variable at lambda.
	private double meanAtLeast3(double lambda) {
		double p0 = Math.exp(-lambda);
		double p1 = p0 * lambda;
		double p2 = p1 * lambda / 2;
		double atLeast3 = -Math.expm1(-lambda) - p1 - p2;
		if (atLeast3 <= 0) {
			return 3;
		}
		// E[X; X >= 3] = lambda P(X >= 2).
		return lambda * (-Math.expm1(-lambda) - p1) / atLeast3;
	}

	// Var[X | X >= 3] for a Poisson variable at lambda.
	private double varianceAtLeast3(double lambda) {
		double p0 = Math.exp(-lambda);
		double p1 = p0 * lambda;
		double p2 = p1 * lambda / 2;
		double atLeast1 = -Math.expm1(-lambda);
		double atLeast3 = atLeast1 - p1 - p2;
		if (atLeast3 <= 0) {
			return 0;
		}
		// E[X(X-1); X >= 3] = lambda^2 P(X >= 1) and E[X; X >= 3] = lambda P(X >= 2).
		double first = lambda * (atLeast1 - p1);
		double mean = first / atLeast3;
		return Math.max(0, (lambda * lambda * atLeast1 + first) / atLeast3 - mean * mean);
	}

	// Var[X | X >= 1] for a Poisson variable at lambda.
	private double varianceAtLeast1(double lambda) {
		double atLeast1 = hitShare(lambda);
		double mean = lambda / atLeast1;
		return Math.max(0, (lambda * lambda + lambda) / atLeast1 - mean * mean);
	}
}
