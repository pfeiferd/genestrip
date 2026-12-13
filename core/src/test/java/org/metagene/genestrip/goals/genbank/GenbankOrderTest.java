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
package org.metagene.genestrip.goals.genbank;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;

/**
 * Tests which Genbank files {@code genbank.maxPerTaxid} gives up first under
 * {@code genbank.preferReference} and {@code genbank.preferComplete}.
 */
public class GenbankOrderTest {

	private static AssemblyEntry entry(String name, AssemblyQuality q, boolean ref) {
		return new AssemblyEntry("1", "https://x/" + name + "/", q, null, ref, "1");
	}

	/** Reduces the list to {@code n} entries the way the goal does and names what is left. */
	private static String keep(List<AssemblyEntry> entries, int n, boolean preferReference, boolean preferComplete) {
		List<AssemblyEntry> list = new ArrayList<>(entries);
		Comparator<AssemblyEntry> c = FastaFilesFromGenbankGoal.leastWantedFirst(preferReference, preferComplete);
		if (c == null) {
			list.subList(n, list.size()).clear();
		} else {
			Collections.sort(list, c);
			while (list.size() > n) {
				list.remove(0);
			}
		}
		StringBuilder b = new StringBuilder();
		for (AssemblyEntry e : list) {
			b.append(e.getFileName().charAt(0));
		}
		return b.toString();
	}

	private static final List<AssemblyEntry> ENTRIES = Arrays.asList(
			entry("a", AssemblyQuality.CONTIG_LATEST, false),
			entry("b", AssemblyQuality.COMPLETE_LATEST, false),
			entry("r", AssemblyQuality.SCAFFOLD_LATEST, true),
			entry("c", AssemblyQuality.CHROMOSOME_LATEST, false),
			entry("d", AssemblyQuality.COMPLETE_LATEST, false));

	/** Neither preference: nothing to order, the first ones listed are kept. */
	@Test
	public void testNoPreference() {
		assertNull(FastaFilesFromGenbankGoal.leastWantedFirst(false, false));
		assertEquals("abr", keep(ENTRIES, 3, false, false));
	}

	/**
	 * The default, quality alone: exactly what the goal did before the preferences were keys of their
	 * own, including the tie between the two complete files, of which the later one stays.
	 */
	@Test
	public void testQualityAloneSelectsAsBefore() {
		assertEquals("cbd", keep(ENTRIES, 3, false, true));
		assertEquals("d", keep(ENTRIES, 1, false, true));
	}

	/** The reference first, then by quality. */
	@Test
	public void testReferenceThenQuality() {
		assertEquals("bdr", keep(ENTRIES, 3, true, true));
		assertEquals("r", keep(ENTRIES, 1, true, true));
	}

	/** The reference first, the rest in the order listed. */
	@Test
	public void testReferenceAlone() {
		assertEquals("r", keep(ENTRIES, 1, true, false));
	}
}
