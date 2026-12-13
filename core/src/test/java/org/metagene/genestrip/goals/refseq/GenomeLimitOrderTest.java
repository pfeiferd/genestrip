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
package org.metagene.genestrip.goals.refseq;

import static org.junit.Assert.assertEquals;

import org.junit.Test;

/**
 * Tests the order in which {@code maxGenomesPerTaxid} lets genomes in under
 * {@code refseq.preferReference} and {@code refseq.preferComplete}: the reference genome, then the
 * complete genomes, then the rest.
 */
public class GenomeLimitOrderTest {
	private static final int MAX = 50;

	/** Without any preference every genome gets the whole limit. */
	@Test
	public void testNoPreference() {
		assertEquals(MAX, AccessionMapGoal.roomFor(MAX, false, false, false, false, 0));
	}

	/** The reference alone: what preferRefFirst did, one place held until it arrives. */
	@Test
	public void testReferenceOnly() {
		assertEquals("the reference itself is turned away only by a full limit", MAX,
				AccessionMapGoal.roomFor(MAX, true, false, true, false, 0));
		assertEquals("any other genome leaves its place", MAX - 1,
				AccessionMapGoal.roomFor(MAX, false, false, true, false, 0));
		assertEquals("once it has arrived nothing is held", MAX,
				AccessionMapGoal.roomFor(MAX, false, false, false, false, 0));
	}

	/** Complete genomes alone: a draft leaves a place for each complete genome still to come. */
	@Test
	public void testCompleteOnly() {
		assertEquals(MAX, AccessionMapGoal.roomFor(MAX, false, true, false, false, 7));
		assertEquals(MAX - 7, AccessionMapGoal.roomFor(MAX, false, false, false, false, 7));
		assertEquals("more complete genomes than places leave no draft room", MAX - 80,
				AccessionMapGoal.roomFor(MAX, false, false, false, false, 80));
	}

	/** Both: a complete genome leaves the reference's place, a draft leaves both. */
	@Test
	public void testReferenceThenComplete() {
		assertEquals(MAX - 1, AccessionMapGoal.roomFor(MAX, false, true, true, false, 7));
		assertEquals(MAX - 8, AccessionMapGoal.roomFor(MAX, false, false, true, false, 7));
		assertEquals(MAX, AccessionMapGoal.roomFor(MAX, true, false, true, false, 7));
	}

	/**
	 * A reference that is itself complete is among the complete genomes still to come, so a draft
	 * must not leave a place for it twice - else the limit would end one genome short.
	 */
	@Test
	public void testCompleteReferenceIsNotCountedTwice() {
		assertEquals(MAX - 7, AccessionMapGoal.roomFor(MAX, false, false, true, true, 7));
		assertEquals("a complete non-reference still leaves the reference's place", MAX - 1,
				AccessionMapGoal.roomFor(MAX, false, true, true, true, 7));
	}

	/** A walk through one taxon: whatever the catalog order, the limit fills reference, complete, rest. */
	@Test
	public void testWalk() {
		// Limit 3; the taxon has a draft reference, 2 complete genomes and 5 other drafts, and the
		// catalog lists the drafts first, then the complete genomes, then the reference.
		int max = 3, taken = 0, pending = 2;
		boolean refAdmitted = false;
		String admitted = "";
		String[] order = { "d", "d", "d", "d", "d", "c", "c", "r" };
		for (String g : order) {
			boolean marked = g.equals("r"), complete = g.equals("c");
			if (complete) {
				pending--;
			}
			if (taken < AccessionMapGoal.roomFor(max, marked, complete, !refAdmitted, false, pending)) {
				taken++;
				admitted += g;
				refAdmitted |= marked;
			}
		}
		assertEquals("ccr", admitted);
	}
}
