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
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import org.junit.Test;
import org.metagene.genestrip.match.CountsPerTaxid;

/**
 * Checks the split of a node's hits on counts taken from an isolate of Staphylococcus epidermidis
 * (sample BK48940) matched against a database of reference genomes.
 */
public class NodeSplitTest {
	private final NodeSplit nodeSplit = new NodeSplit(0.95);

	// Counts with given database k-mers, distinct k-mers hit, hits, and k-mers hit once and twice.
	private static CountsPerTaxid counts(long n, long u, long s, Long f1, Long f2) {
		return new CountsPerTaxid(1, "1", 0) {
			private static final long serialVersionUID = 1L;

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
		};
	}

	@Test
	public void testIsolate() {
		// The isolate: nearly all its hits are a deep part at a depth of about 157 that covers most of
		// the node.
		NodeSplit.Split split = nodeSplit.split(counts(2203385, 1918025, 301875967, 6730L, 1180L), Double.NaN);
		NodeSplit.Part deep = split.getDeep();
		assertNotNull(deep);
		assertEquals(157, deep.getDepth(), 2);
		assertEquals(0.87, deep.getCover(), 0.01);
		assertTrue(deep == split.getLarger());
		// The interval holds the cover and is narrow for the many k-mers.
		assertTrue(deep.getCoverLow() <= deep.getCover() && deep.getCover() <= deep.getCoverHigh());
		assertTrue(Math.log(deep.getCoverHigh() / deep.getCoverLow()) < 0.05);
		// What is left of the k-mers hit once and twice is a thin part that covers little: the k-mers
		// that sequencing errors made.
		assertNotNull(split.getThin());
		assertTrue(split.getThin().getCover() < 0.02);
		assertTrue(split.getThin().getDepth() < 1);
		assertTrue(split.getThin().getHits() < 0.001 * 301875967);
	}

	@Test
	public void testBleedThrough() {
		// S. saccharolyticus: 0.17 % of its k-mers hit at the isolate's depth is bleed-through. The
		// deep part is as deep as the isolate and covers far too little of the node for a genome.
		NodeSplit.Split split = nodeSplit.split(counts(2215262, 3828, 274410, 1824L, 291L), Double.NaN);
		assertNotNull(split.getDeep());
		assertTrue(split.getDeep().getDepth() > 100);
		assertTrue(split.getDeep().getCover() < 0.001);
		// The k-mers hit once and twice beyond the deep part are a thin part of their own.
		assertNotNull(split.getThin());
		assertTrue(split.getMaxCover() < 0.05);
	}

	@Test
	public void testThinParts() {
		// Nearly all k-mers hit once or twice: the two k-mers hit about seven times each are a deep part
		// of two k-mers, and the others a thin part whose size follows from the k-mers hit once and twice.
		NodeSplit.Split errors = nodeSplit.split(counts(2000000, 300, 330, 280L, 18L), Double.NaN);
		assertTrue(errors.getDeep().getKMers() < 5);
		NodeSplit.Part thin = errors.getThin();
		assertEquals(2 * 18 / 280.0, thin.getDepth(), 0.01);
		assertEquals(280 / (thin.getDepth() * Math.exp(-thin.getDepth())), thin.getKMers(), 1);
		assertTrue(thin == errors.getLarger());
		assertTrue(thin.getCoverLow() < thin.getCover() && thin.getCover() < thin.getCoverHigh());
		assertTrue(errors.getMaxCover() < 0.05);

		// No k-mer hit twice: the depth cannot be read. The part has the size of its k-mers hit once and
		// is not bounded above.
		NodeSplit.Part single = nodeSplit.split(counts(2000000, 300, 300, 300L, 0L), Double.NaN).getThin();
		assertEquals(300, single.getKMers(), 1e-9);
		assertTrue(Double.isNaN(single.getDepth()));
		assertEquals(Double.POSITIVE_INFINITY, single.getCoverHigh(), 0);

		// k-mers hit three times that a thin part explains are no deep part: none hit more than three
		// times, or a depth that is not above that of the k-mers hit once and twice.
		NodeSplit.Split three = nodeSplit.split(counts(2000000, 35, 43, 30L, 2L), Double.NaN);
		assertNull(three.getDeep());
		assertEquals(43, three.getThin().getHits(), 1e-9);
		NodeSplit.Split shallow = nodeSplit.split(counts(2000000, 13050, 14151, 12000L, 1000L), Double.NaN);
		assertNull(shallow.getDeep());
		assertTrue(shallow.getMaxCover() < 0.05);
	}

	@Test
	public void testBleedThroughOfOneDepth() {
		// Bleed-through from a few short stretches of a relative: 310 of 17978 k-mers hit, as deep as the
		// organism, and only 4 hit once and 26 twice, the edges of the stretches. The k-mers hit once and
		// twice are not thinner than the others, so there is one part, read from all hits; Chao's estimate
		// at a depth of 13 would have taken the whole node.
		NodeSplit.Split split = nodeSplit.split(counts(17978, 310, 2371, 4L, 26L), Double.NaN);
		assertNull(split.getDeep());
		NodeSplit.Part part = split.getLarger();
		assertEquals(310.0 / 17978, part.getCover(), 0.001);
		assertEquals(7.6, part.getDepth(), 0.1);
		assertTrue(split.getMaxCover() < 0.02);

		// A deep part with more k-mers hit twice than its depth leaves: what is left is a part nearly as
		// deep, whose size is its hits over its depth, not Chao's estimate, which at a depth of 8 would be
		// six times all k-mers hit.
		NodeSplit.Split edges = nodeSplit.split(counts(100000, 1100, 9100, 20L, 80L), Double.NaN);
		assertNotNull(edges.getDeep());
		assertTrue(edges.getThin().getDepth() > 1);
		assertTrue(edges.getThin().getKMers() <= 100);
		assertTrue(edges.getMaxCover() < 1100.0 / 100000 * 1.1);
		// The k-mers hit once and twice deeper than the deep part: one part of all hits.
		NodeSplit.Split deeper = nodeSplit.split(counts(100000, 1100, 9100, 10L, 80L), Double.NaN);
		assertNull(deeper.getDeep());
		assertTrue(deeper.getMaxCover() < 1100.0 / 100000 * 1.1);
	}

	@Test
	public void testWithoutCounters() {
		// Without the k-mers hit once and twice there is one part, read from all hits.
		NodeSplit.Split split = nodeSplit.split(counts(2203385, 1918025, 301875967, null, null), Double.NaN);
		assertNull(split.getDeep());
		assertEquals(0.87, split.getThin().getCover(), 0.01);
		assertEquals(157, split.getThin().getDepth(), 2);

		// A node every k-mer of which was hit once: the depth is not pinned down, so the part has the
		// size of the k-mers hit and is not bounded above.
		NodeSplit.Part thin = nodeSplit.split(counts(591390, 1059, 1059, null, null), Double.NaN).getThin();
		assertEquals(1059.0 / 591390, thin.getCover(), 1e-12);
		assertEquals(Double.POSITIVE_INFINITY, thin.getCoverHigh(), 0);
		assertTrue(Double.isNaN(thin.getDepth()));
	}

	@Test
	public void testGenomeShare() {
		// A node of which one genome carries a tenth only: the same hits cover ten times as much of what
		// a genome holds there.
		CountsPerTaxid pan = counts(1575832, 131171, 16614110, 24187L, 3739L);
		double full = nodeSplit.split(pan, 1).getDeep().getCover();
		double tenth = nodeSplit.split(pan, 0.1).getDeep().getCover();
		assertEquals(10 * full, tenth, 1e-9);
		assertEquals(full, nodeSplit.split(pan, Double.NaN).getDeep().getCover(), 1e-12);
		// No hits, no split.
		assertNull(nodeSplit.split(counts(1000, 0, 0, 0L, 0L), Double.NaN));
	}
}
