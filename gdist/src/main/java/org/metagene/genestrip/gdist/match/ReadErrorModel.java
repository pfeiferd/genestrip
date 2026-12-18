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

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;

import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.SharedFractionEstimator;

/**
 * The error model of a match: which part of a node's hits come from sequencing errors, and whether
 * the rest fits an organism that is present or only bleed-through.
 * <p>
 * A node can receive hits for three reasons. If its organism is present, its reads cover the genome
 * with some depth {@code lambda}, and nearly all its k-mers are hit, each about {@code lambda} times.
 * A sequencing error in a read of another organism may make a k-mer of the node; such k-mers are hit
 * a Poisson number of times with a small mean {@code mu}, which is a property of the sample. Bleed-through
 * is sequence of another organism that the database knows only from this node, such as a plasmid or a
 * horizontally transferred gene; its few k-mers are hit as often as that organism's own.
 * <p>
 * {@code mu} is estimated once per sample: twice the median of {@code f2 / f1} over the nodes with at
 * least {@link #getMinF1ForMu()} k-mers hit once and less than {@link #getMaxShareForMu()} of their k-mers
 * hit, where {@code f1} and {@code f2} are the k-mers hit once and twice. For a node, the part that is
 * not sequencing error is anchored on its {@code f3}, the k-mers hit three times or more, which errors
 * rarely reach. Their mean hits give the depth {@code lambda} of that part, and from it the k-mers of
 * that part hit once and twice. The k-mers hit once and twice beyond these are taken as errors. The
 * consistency of the part without errors is {@code c = (U / N) / (g (1 - e^-lambda))}, with {@code U} its
 * distinct k-mers hit, {@code N} the node's k-mers in the database and {@code g} the share of them one
 * genome of the node's taxon carries. A present organism has {@code c} near one, bleed-through far below
 * one.
 * <p>
 * The hits once and twice are only known with {@code kmerHitCounterBits=2}. Without them no hits are
 * taken as errors, and {@code c} is computed on all hits.
 */
public class ReadErrorModel {
	/** The verdicts on a node. */
	public enum Verdict {
		/** The hits fit an organism that is present. */
		CONSISTENT("consistent"),
		/** Too few k-mers are hit for how often they are hit. */
		BLEED_THROUGH("bleed-through"),
		/** Nearly all k-mers hit are sequencing errors in the reads of another organism. */
		SEQUENCING_ERROR("sequencing error");

		private final String name;

		Verdict(String name) {
			this.name = name;
		}

		@Override
		public String toString() {
			return name;
		}
	}

	/** What the model says about a node. */
	public static class Estimate {
		private final double errorKMers;
		private final double kmersCorrected;
		private final double uniqueKMersCorrected;
		private final double lambda;
		private final double consistency;
		private final double consistencyLow;
		private final double consistencyHigh;
		private final Verdict verdict;

		/**
		 * Creates the estimate.
		 *
		 * @param errorKMers           the distinct k-mers hit taken as sequencing errors
		 * @param kmersCorrected       the hits without those of the errors
		 * @param uniqueKMersCorrected the distinct k-mers hit without the errors
		 * @param lambda               the depth estimated from the corrected hits
		 * @param consistency          {@code c} on the corrected hits, {@code NaN} where the depth is not
	 *                             pinned down and {@code c} is therefore unbounded above
		 * @param consistencyLow       the lower bound of the confidence interval of {@code c}
		 * @param consistencyHigh      the upper bound of the confidence interval of {@code c}
		 * @param verdict              the verdict
		 */
		public Estimate(double errorKMers, double kmersCorrected, double uniqueKMersCorrected, double lambda,
				double consistency, double consistencyLow, double consistencyHigh, Verdict verdict) {
			this.errorKMers = errorKMers;
			this.kmersCorrected = kmersCorrected;
			this.uniqueKMersCorrected = uniqueKMersCorrected;
			this.lambda = lambda;
			this.consistency = consistency;
			this.consistencyLow = consistencyLow;
			this.consistencyHigh = consistencyHigh;
			this.verdict = verdict;
		}

		/**
		 * Returns the lower bound of the confidence interval of {@code c}.
		 *
		 * @return the bound, {@code NaN} if unknown
		 */
		public double getConsistencyLow() {
			return consistencyLow;
		}

		/**
		 * Returns the upper bound of the confidence interval of {@code c}.
		 *
		 * @return the bound, {@code NaN} if unknown
		 */
		public double getConsistencyHigh() {
			return consistencyHigh;
		}

		/**
		 * Returns the distinct k-mers hit that are taken as sequencing errors.
		 *
		 * @return the number, {@code NaN} if unknown
		 */
		public double getErrorKMers() {
			return errorKMers;
		}

		/**
		 * Returns the hits without those of sequencing errors.
		 *
		 * @return the number, {@code NaN} if unknown
		 */
		public double getKMersCorrected() {
			return kmersCorrected;
		}

		/**
		 * Returns the distinct k-mers hit without those of sequencing errors.
		 *
		 * @return the number, {@code NaN} if unknown
		 */
		public double getUniqueKMersCorrected() {
			return uniqueKMersCorrected;
		}

		/**
		 * Returns the depth estimated from the hits without errors.
		 *
		 * @return {@code lambda}, {@code NaN} if unknown
		 */
		public double getLambda() {
			return lambda;
		}

		/**
		 * Returns the consistency {@code c} of the hits without errors.
		 *
		 * @return {@code c}, {@code NaN} if unknown
		 */
		public double getConsistency() {
			return consistency;
		}

		/**
		 * Returns the verdict.
		 *
		 * @return the verdict, {@code null} if there is too little to judge
		 */
		public Verdict getVerdict() {
			return verdict;
		}
	}

	private final double consistencyMin;
	private final double rhoMin;
	private final double z;

	/**
	 * Creates the model.
	 *
	 * @param consistencyMin the least {@code c} of a consistent node; a node whose interval lies wholly
	 *                       below it is bleed-through
	 * @param rhoMin         the least spread of the hits over the genome of a consistent node, which
	 *                       decides where {@code c} does not
	 * @param confidence     the confidence level of the interval of {@code c}
	 */
	public ReadErrorModel(double consistencyMin, double rhoMin, double confidence) {
		this.consistencyMin = consistencyMin;
		this.rhoMin = rhoMin;
		this.z = SharedFractionEstimator.normalQuantile(1 - (1 - confidence) / 2);
	}

	/**
	 * Returns the share of a node's distinct k-mers hit from which on its verdict is sequencing error.
	 *
	 * @return the share, 0.9
	 */
	protected double getErrorShareForVerdict() {
		return 0.9;
	}

	/**
	 * Returns the least depth of the part of a node that is not sequencing error. k-mers hit three times
	 * and more at a lower depth cannot come from an even cover of the node: their mean hits then tend to
	 * three, and the depth estimated from them to zero. Bounding the depth keeps such nodes from passing
	 * as consistent. It also means that an organism present at a depth below about one half is taken
	 * for bleed-through, since its hits cannot be told from errors.
	 *
	 * @return the depth, 1
	 */
	protected double getMinOwnDepth() {
		return 1;
	}

	/**
	 * Returns the least spread of the hits over the genome of a consistent node.
	 *
	 * @return the least spread
	 */
	public double getRhoMin() {
		return rhoMin;
	}

	/**
	 * Returns the least number of k-mers hit once of a node that enters the estimate of {@code mu}.
	 *
	 * @return the number, 50
	 */
	protected long getMinF1ForMu() {
		return 50;
	}

	/**
	 * Returns the largest share of its k-mers hit of a node that enters the estimate of {@code mu}.
	 * Nodes of a present organism are kept out this way.
	 *
	 * @return the share, 0.05
	 */
	protected double getMaxShareForMu() {
		return 0.05;
	}

	/**
	 * Returns the least number of nodes the estimate of {@code mu} needs.
	 *
	 * @return the number, 3
	 */
	protected int getMinNodesForMu() {
		return 3;
	}

	/**
	 * Estimates the mean {@code mu} of the Poisson number of times a k-mer made by a sequencing error is
	 * hit, from all nodes of one sample.
	 *
	 * @param counts the counts of the sample's nodes
	 * @return {@code mu}, or {@code NaN} if the hits once and twice are not known or too few nodes qualify
	 */
	public double estimateMu(Collection<CountsPerTaxid> counts) {
		List<Double> ratios = new ArrayList<>();
		for (CountsPerTaxid c : counts) {
			Long f1 = c.getKMersHitOnce();
			Long f2 = c.getKMersHitTwice();
			long n = c.getDbKMers();
			if (f1 == null || f2 == null || n <= 0 || f1 < getMinF1ForMu()) {
				continue;
			}
			if ((double) c.getUniqueKMers() / n < getMaxShareForMu()) {
				ratios.add((double) f2 / f1);
			}
		}
		if (ratios.size() < getMinNodesForMu()) {
			return Double.NaN;
		}
		Collections.sort(ratios);
		int m = ratios.size() / 2;
		double median = ratios.size() % 2 == 1 ? ratios.get(m) : (ratios.get(m - 1) + ratios.get(m)) / 2;
		return 2 * median;
	}

	/**
	 * Applies the model to one node whose k-mers one genome of its taxon carries in full, as at the data
	 * node of a database of one reference genome per species.
	 *
	 * @param counts the node's counts
	 * @param mu     the sample's {@code mu}, see {@link #estimateMu}, or {@code NaN}
	 * @return the estimate, or {@code null} if the node has no k-mers in the database or none hit
	 */
	public Estimate estimate(CountsPerTaxid counts, double mu) {
		return estimate(counts, mu, 1, Double.NaN);
	}

	/**
	 * Applies the model to one node. A present organism carries only the share {@code genomeShare} of the
	 * node's k-mers: the mean share a genome at or below the node carries, see the rows of the topic
	 * model. The expected share of k-mers hit is that times {@code 1 - e^-lambda}.
	 *
	 * @param counts      the node's counts
	 * @param mu          the sample's {@code mu}, see {@link #estimateMu}, or {@code NaN}
	 * @param genomeShare the share of the node's k-mers one genome of its taxon carries, in (0, 1], or
	 *                    {@code NaN} for one
	 * @param rho         how far the hits spread over the genome, or {@code NaN} if not measured or not
	 *                    measurable; it decides the verdict where the hits do not bound {@code c}. Too
	 *                    few reads cannot cover enough parts of a genome to reach {@link #getRhoMin()}
	 *                    however they spread, so there it says nothing and is to be {@code NaN}
	 * @return the estimate, or {@code null} if the node has no k-mers in the database or none hit
	 */
	public Estimate estimate(CountsPerTaxid counts, double mu, double genomeShare, double rho) {
		double g = Double.isNaN(genomeShare) || genomeShare <= 0 ? 1 : Math.min(1, genomeShare);
		long n = counts.getDbKMers();
		long u = counts.getUniqueKMers();
		long s = counts.getKMers();
		if (n <= 0 || u <= 0) {
			return null;
		}
		Long f1 = counts.getKMersHitOnce();
		Long f2 = counts.getKMersHitTwice();
		if (f1 == null || f2 == null || Double.isNaN(mu) || mu <= 0) {
			// Nothing is known of errors: the consistency of all hits.
			double mean = (double) s / u;
			return estimateWithInterval(Double.NaN, Double.NaN, Double.NaN, lambda(mean), u, mean, 1, n, g, rho);
		}
		long f3 = u - f1 - f2;
		long s3 = s - f1 - 2 * f2;
		double errorHits = mu / hitShare(mu);
		double errors = f1 + f2;
		double uCorr = 0;
		double lambda = Double.NaN;
		if (f3 > 0 && s3 >= 3 * f3) {
			// The part without errors, anchored on f3. Errors reach three hits with the small share
			// truncatedAtLeast(mu, 3) only, which is taken off f3 in a second round.
			double errorF3 = 0;
			for (int round = 0; round < 2; round++) {
				double g3 = Math.max(0, f3 - errorF3);
				if (g3 <= 0) {
					break;
				}
				lambda = Math.max(getMinOwnDepth(), lambdaAtLeast3(s3 / (double) f3));
				uCorr = g3 / truncatedAtLeast(lambda, 3);
				double own12 = uCorr * (truncatedPoisson(lambda, 1) + truncatedPoisson(lambda, 2));
				errors = Math.max(0, f1 + f2 - own12);
				errorF3 = errors * truncatedAtLeast(mu, 3);
			}
			uCorr = Math.min(uCorr, u - errors);
			// All distinct k-mers hit that are not the node's own count as errors, those hit three times
			// or more included, so that the two add up to the k-mers hit.
			errors = u - Math.max(0, uCorr);
		}
		if (uCorr < 1 || errors >= getErrorShareForVerdict() * u) {
			double own = uCorr < 1 ? 0 : uCorr;
			double ownHits = own == 0 ? 0 : Math.max(own, s - errors * errorHits);
			return new Estimate(u - own, ownHits, own, lambda, Double.NaN, Double.NaN, Double.NaN,
					Verdict.SEQUENCING_ERROR);
		}
		double sCorr = Math.max(uCorr, s - errors * errorHits);
		double ownF3 = Math.max(1, f3 - errors * truncatedAtLeast(mu, 3));
		return estimateWithInterval(errors, sCorr, uCorr, lambda, ownF3, s3 / (double) f3, 3, n, g, rho);
	}

	// The estimate with c's interval c * exp(-+ z sd) and the verdict: bleed-through only if the whole
	// interval lies below consistencyMin.
	// The estimate with c's interval and the verdict: bleed-through only if the whole interval lies
	// below consistencyMin, so a node whose depth the hits cannot pin down is never called that.
	private Estimate estimateWithInterval(double errors, double sCorr, double uCorr, double lambda,
			double anchor, double meanHits, int t, double n, double g, double rho) {
		double c = consistencyAt(anchor, lambda, t, n, g);
		// The anchor k-mers are taken as Poisson, so their count carries a relative error of 1/sqrt(anchor).
		double countFactor = Math.exp(z / Math.sqrt(Math.max(1, anchor)));
		double[] bounds = lambdaInterval(meanHits, anchor, t);
		// c falls as lambda rises, so the low bound of lambda gives the high bound of c.
		double high = consistencyAt(anchor * countFactor, bounds[0], t, n, g);
		double low = consistencyAt(anchor / countFactor, bounds[1], t, n, g);
		// Where the depth is unbounded below, so is the consistency, and there is no point estimate of
		// it either: the hits are those of any depth below about one. The lower bound still says how
		// little of the node's k-mers were hit for the hits they got.
		return new Estimate(errors, sCorr, uCorr, lambda, Double.isInfinite(high) ? Double.NaN : c, low, high,
				verdict(high, rho));
	}

	/**
	 * Returns the verdict on a node that is not all sequencing error. The consistency decides where the
	 * hits bound it: a node whose whole interval lies below the least consistency is bleed-through.
	 * Where they do not, which is a depth too low to tell presence from error, the spread of the hits
	 * over the genome decides instead, since bleed-through comes from few places of it. Without either
	 * the node counts as consistent, which is to say that nothing speaks against it.
	 *
	 * @param consistencyHigh the upper bound of the consistency, infinite if the hits do not bound it
	 * @param rho             how far the hits spread over the genome, or {@code NaN} if not measured
	 * @return the verdict
	 */
	protected Verdict verdict(double consistencyHigh, double rho) {
		if (consistencyHigh < consistencyMin) {
			return Verdict.BLEED_THROUGH;
		}
		if (Double.isInfinite(consistencyHigh) && !Double.isNaN(rho) && rho < rhoMin) {
			return Verdict.BLEED_THROUGH;
		}
		return Verdict.CONSISTENT;
	}

	/**
	 * Returns the consistency at a given depth: the share of the node's k-mers hit over the share
	 * expected of a genome of its taxon at that depth.
	 *
	 * @param anchor the node's own k-mers hit at least {@code t} times
	 * @param lambda the depth, {@code 0} for a depth the hits do not pin down
	 * @param t      one if the anchor is all k-mers hit, three if it is those hit three times or more
	 * @param n      the node's k-mers in the database
	 * @param g      the share of them one genome of the node's taxon carries
	 * @return the consistency, {@link Double#POSITIVE_INFINITY} at a depth of zero
	 */
	protected double consistencyAt(double anchor, double lambda, int t, double n, double g) {
		if (lambda <= 0) {
			return Double.POSITIVE_INFINITY;
		}
		return anchor / (truncatedAtLeast(lambda, t) * hitShare(lambda) * n * g);
	}

	/**
	 * Returns the confidence interval of the depth from the mean hits of the k-mers hit at least
	 * {@code t} times. The interval holds the depths at which the observed mean lies within {@code z}
	 * standard errors of the expected one. The mean rises with the depth and is {@code t} at a depth of
	 * zero, so a mean of {@code t} leaves the depth unbounded below: the data then cannot tell a node
	 * that is barely covered from one that is not there, and the lower bound is zero.
	 *
	 * @param meanHits the mean hits of the k-mers hit at least {@code t} times
	 * @param m        the number of those k-mers
	 * @param t        one if the anchor is all k-mers hit, three if it is those hit three times or more
	 * @return the bounds, the lower one first
	 */
	protected double[] lambdaInterval(double meanHits, double m, int t) {
		double count = Math.max(1, m);
		double top = 1;
		while (meanAtLeast(top, t) < meanHits + z * Math.sqrt(varianceAtLeast(top, t) / count) && top < 1e9) {
			top *= 2;
		}
		return new double[] { boundary(meanHits, count, t, top, true), boundary(meanHits, count, t, top, false) };
	}

	// The lowest (lower) or highest (upper) depth up to top at which the observed mean is within z
	// standard errors of the expected one; zero if even a depth of zero is.
	private double boundary(double meanHits, double count, int t, double top, boolean lower) {
		if (lower && meanHits <= t) {
			return 0;
		}
		double lo = 0;
		double hi = top;
		for (int i = 0; i < 200; i++) {
			double mid = (lo + hi) / 2;
			double error = z * Math.sqrt(varianceAtLeast(mid, t) / count);
			boolean belowBoundary = lower ? meanAtLeast(mid, t) + error < meanHits : meanAtLeast(mid, t) - error <= meanHits;
			if (belowBoundary) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		return lower ? hi : lo;
	}

	// E[X | X >= t] for a Poisson variable at lambda, t one or three.
	private double meanAtLeast(double lambda, int t) {
		return t == 1 ? lambda / hitShare(lambda) : meanAtLeast3(lambda);
	}

	// Var[X | X >= t] for a Poisson variable at lambda, t one or three.
	private double varianceAtLeast(double lambda, int t) {
		double p0 = Math.exp(-lambda);
		double p1 = p0 * lambda;
		double p2 = p1 * lambda / 2;
		double atLeast1 = -Math.expm1(-lambda);
		double atLeastT = t == 1 ? atLeast1 : atLeast1 - p1 - p2;
		if (atLeastT <= 0) {
			return 0;
		}
		// E[X(X-1); X >= t] = lambda^2 P(X >= t - 2) and E[X; X >= t] = lambda P(X >= t - 1).
		double secondFactorial = lambda * lambda * (t == 1 ? 1 : atLeast1);
		double first = lambda * (t == 1 ? 1 : atLeast1 - p1);
		double mean = first / atLeastT;
		return Math.max(0, (secondFactorial + first) / atLeastT - mean * mean);
	}

	/**
	 * Returns the probability that a k-mer hit at least once is hit at least {@code t} times, at a
	 * Poisson depth {@code lambda}.
	 *
	 * @param lambda the depth
	 * @param t      the least number of hits, at least one
	 * @return the probability
	 */
	protected double truncatedAtLeast(double lambda, int t) {
		double below = 0;
		for (int k = 1; k < t; k++) {
			below += truncatedPoisson(lambda, k);
		}
		return Math.max(0, 1 - below);
	}

	/**
	 * Solves for the depth {@code lambda} at which the k-mers hit at least three times are hit
	 * {@code meanHits} times on average.
	 *
	 * @param meanHits the mean hits per k-mer hit at least three times, at least three
	 * @return {@code lambda}
	 */
	protected double lambdaAtLeast3(double meanHits) {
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

	// The mean of a Poisson variable at lambda given that it is at least three.
	private double meanAtLeast3(double lambda) {
		double p0 = Math.exp(-lambda);
		double p1 = p0 * lambda;
		double p2 = p1 * lambda / 2;
		double atLeast3 = -Math.expm1(-lambda) - p1 - p2;
		if (atLeast3 <= 0) {
			return 3;
		}
		// E[X; X >= 3] = lambda * P(X >= 2) = lambda * (1 - p0 - p1).
		double atLeast2 = -Math.expm1(-lambda) - p1;
		return lambda * atLeast2 / atLeast3;
	}

	/**
	 * Returns the share of k-mers hit at least once at a Poisson depth {@code lambda}.
	 *
	 * @param lambda the depth
	 * @return {@code 1 - e^-lambda}
	 */
	protected double hitShare(double lambda) {
		return -Math.expm1(-lambda);
	}

	/**
	 * Returns the probability that a k-mer hit at least once is hit {@code k} times, at a Poisson
	 * depth {@code lambda}.
	 *
	 * @param lambda the depth
	 * @param k      the number of hits, at least one
	 * @return the zero-truncated Poisson probability
	 */
	protected double truncatedPoisson(double lambda, int k) {
		double p = Math.exp(-lambda);
		for (int i = 1; i <= k; i++) {
			p *= lambda / i;
		}
		return p / hitShare(lambda);
	}

	/**
	 * Solves {@code meanHits = lambda / (1 - e^-lambda)} for {@code lambda}, the depth at which the k-mers
	 * hit are hit {@code meanHits} times on average.
	 *
	 * @param meanHits the mean hits per k-mer hit
	 * @return {@code lambda}, near zero for a mean of one
	 */
	protected double lambda(double meanHits) {
		if (!(meanHits > 1)) {
			return 1e-9;
		}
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
}
