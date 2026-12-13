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

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.junit.Test;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;
import org.metagene.genestrip.refseq.AssemblyInfo;

/**
 * Tests which genomic sequences {@code refseq.genomesOnly=completeOrRef} keeps: those of a complete
 * assembly and those of the assembly marked as reference genome, whatever its level.
 */
public class CompleteOrRefTest {

	private static AssemblyInfo of(AssemblyQuality level, boolean reference) {
		return new AssemblyInfo(new byte[] { 'N', 'Z', '_', 'C', 'P', '0', '0', '1' }, level, reference);
	}

	/** A complete assembly is kept whether or not it is the reference. */
	@Test
	public void testCompleteIsKept() {
		for (AssemblyQuality q : new AssemblyQuality[] { AssemblyQuality.COMPLETE_LATEST, AssemblyQuality.COMPLETE }) {
			assertTrue(q + " must be kept", AccessionMapGoal.isCompleteOrReference(of(q, false), false));
			assertTrue(q + " must be kept", AccessionMapGoal.isCompleteOrReference(of(q, true), false));
		}
	}

	/**
	 * The index of this setting holds chromosome-level assemblies too, so that such a reference is
	 * found. A chromosome-level assembly that is not the reference must not slip through with it.
	 */
	@Test
	public void testChromosomeLevelOnlyAsReference() {
		for (AssemblyQuality q : new AssemblyQuality[] { AssemblyQuality.CHROMOSOME_LATEST, AssemblyQuality.CHROMOSOME }) {
			assertFalse(q + " without the mark must stay out", AccessionMapGoal.isCompleteOrReference(of(q, false), false));
			assertTrue(q + " as reference must be kept", AccessionMapGoal.isCompleteOrReference(of(q, true), false));
		}
	}

	/** A draft is in no index; only its mark as reference, found by its WGS prefix, lets it in. */
	@Test
	public void testDraftOnlyAsReference() {
		assertFalse(AccessionMapGoal.isCompleteOrReference(null, false));
		assertTrue(AccessionMapGoal.isCompleteOrReference(null, true));
	}
}
