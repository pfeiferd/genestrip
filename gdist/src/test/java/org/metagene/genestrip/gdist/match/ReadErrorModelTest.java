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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.match.CountsPerTaxid;

/**
 * Checks the error model on counts taken from an isolate of Staphylococcus epidermidis (sample BK48940)
 * matched against a database of reference genomes.
 */
public class ReadErrorModelTest {
	private final ReadErrorModel model = new ReadErrorModel(0.05, 0.5, 0.95);

	// Counts with given database k-mers, distinct k-mers hit, hits, and k-mers hit once and twice.
	private static CountsPerTaxid counts(long n, long u, long s, Long f1, Long f2) {
		return new CountsPerTaxid(1, "1", 100) {
			@Override
			public long getDbKMers() {
				return n;
			}

			@Override
			public long getUniqueKMers() {
				return u;
			}

			@Override
			public long getKMers() {
				return s;
			}

			@Override
			public Long getKMersHitOnce() {
				return f1;
			}

			@Override
			public Long getKMersHitTwice() {
				return f2;
			}

			@Override
			public int getPos() {
				return 1;
			}
		};
	}

	@Test
	public void testMu() {
		List<CountsPerTaxid> list = new ArrayList<>();
		// The isolate: most k-mers hit, so it does not enter mu.
		list.add(counts(2203385, 1918025, 301875967, 6730L, 1180L));
		// Nodes with few k-mers hit: f2 / f1 of 0.16, 0.15, 0.13 and 0.20.
		list.add(counts(2215262, 3828, 274410, 1824L, 291L));
		list.add(counts(2392121, 2127, 212846, 1148L, 168L));
		list.add(counts(2130250, 1171, 122811, 404L, 52L));
		list.add(counts(2026363, 1040, 125558, 212L, 43L));
		// Too few k-mers hit once to enter.
		list.add(counts(1690568, 681, 109181, 35L, 1L));
		double mu = model.estimateMu(list);
		// Twice the median of 0.130, 0.146, 0.160, 0.203.
		assertEquals(2 * (0.1463 + 0.1595) / 2, mu, 0.01);
		// Without the hits once and twice there is no mu.
		List<CountsPerTaxid> without = new ArrayList<>();
		for (int i = 0; i < 5; i++) {
			without.add(counts(1000000, 1000, 100000, null, null));
		}
		assertTrue(Double.isNaN(model.estimateMu(without)));
	}

	@Test
	public void testVerdicts() {
		double mu = 0.3;
		// The isolate: consistent, depth about 157, few hits taken as errors.
		ReadErrorModel.Estimate isolate = model.estimate(counts(2203385, 1918025, 301875967, 6730L, 1180L), mu);
		assertEquals(ReadErrorModel.Verdict.CONSISTENT, isolate.getVerdict());
		assertEquals(157, isolate.getLambda(), 2);
		assertTrue(isolate.getErrorKMers() < 0.01 * 1918025);

		// S. saccharolyticus: 0.17 % of its k-mers hit at the isolate's depth is bleed-through.
		ReadErrorModel.Estimate bleed = model.estimate(counts(2215262, 3828, 274410, 1824L, 291L), mu);
		assertEquals(ReadErrorModel.Verdict.BLEED_THROUGH, bleed.getVerdict());
		// The k-mers hit once and twice beyond the depth are taken as errors and removed.
		assertTrue(bleed.getErrorKMers() > 1500 && bleed.getErrorKMers() < 2200);
		assertEquals(3828 - bleed.getErrorKMers(), bleed.getUniqueKMersCorrected(), 1e-6);
		assertTrue(bleed.getKMersCorrected() < 274410);

		// Nearly all k-mers hit once or twice: sequencing errors. The two k-mers hit about seven times
		// each are kept as the node's own.
		ReadErrorModel.Estimate errors = model.estimate(counts(2000000, 300, 330, 280L, 18L), mu);
		assertEquals(ReadErrorModel.Verdict.SEQUENCING_ERROR, errors.getVerdict());
		assertTrue(errors.getErrorKMers() >= 0.9 * 300);
		assertTrue(errors.getUniqueKMersCorrected() < 5);
		assertEquals(300, errors.getErrorKMers() + errors.getUniqueKMersCorrected(), 1e-6);

		// The interval holds c and is narrow for the many k-mers of the isolate, wider for the few of a
		// node with bleed-through.
		assertTrue(isolate.getConsistencyLow() < isolate.getConsistency()
				&& isolate.getConsistency() < isolate.getConsistencyHigh());
		double isolateWidth = Math.log(isolate.getConsistencyHigh() / isolate.getConsistencyLow());
		double bleedWidth = Math.log(bleed.getConsistencyHigh() / bleed.getConsistencyLow());
		assertTrue(isolateWidth < 0.05);
		assertTrue(bleedWidth > isolateWidth);
		assertTrue(bleed.getConsistencyHigh() < 0.05);

		// A node every k-mer of which was hit once: the depth is not pinned down, so the interval is
		// open above and the node is not called bleed-through, however few of its k-mers were hit.
		ReadErrorModel.Estimate thin = model.estimate(counts(591390, 1059, 1059, null, null), Double.NaN);
		assertEquals(ReadErrorModel.Verdict.CONSISTENT, thin.getVerdict());
		assertEquals(Double.POSITIVE_INFINITY, thin.getConsistencyHigh(), 0);
		assertTrue(thin.getConsistencyLow() > 0 && thin.getConsistencyLow() < 1);
		// Where the hits do not bound the consistency, the spread over the genome decides: a thin cover
		// spreads, bleed-through comes from few places.
		assertEquals(ReadErrorModel.Verdict.CONSISTENT,
				model.estimate(counts(591390, 1059, 1059, null, null), Double.NaN, 1, 0.9).getVerdict());
		assertEquals(ReadErrorModel.Verdict.BLEED_THROUGH,
				model.estimate(counts(591390, 1059, 1059, null, null), Double.NaN, 1, 0.1).getVerdict());

		// A node of which one genome carries a tenth only: the same hits are consistent with that genome.
		// 102,880 own k-mers of 1,575,832 at depth 160 give c = 0.065 at a share of one, 0.65 at a tenth.
		CountsPerTaxid pan = counts(1575832, 131171, 16614110, 24187L, 3739L);
		ReadErrorModel.Estimate full = model.estimate(pan, mu, 1, Double.NaN);
		ReadErrorModel.Estimate tenth = model.estimate(pan, mu, 0.1, Double.NaN);
		assertEquals(10 * full.getConsistency(), tenth.getConsistency(), 1e-9);
		assertEquals(full.getConsistency(), model.estimate(pan, mu).getConsistency(), 1e-12);
		assertEquals(full.getConsistency(), model.estimate(pan, mu, Double.NaN, Double.NaN).getConsistency(), 1e-12);

		// Without mu nothing is taken as an error, and the consistency of all hits decides.
		ReadErrorModel.Estimate noMu = model.estimate(counts(2215262, 3828, 274410, 1824L, 291L), Double.NaN);
		assertEquals(ReadErrorModel.Verdict.BLEED_THROUGH, noMu.getVerdict());
		assertTrue(Double.isNaN(noMu.getErrorKMers()));
	}
}
