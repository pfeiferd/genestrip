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
package org.metagene.genestrip.finertree;

import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.io.File;

import org.junit.Test;
import org.metagene.genestrip.GSCommon;

/** Tests that the retired FT key is refused with its replacement named. */
public class FTReplacedConfigKeysTest {
	@Test
	public void testTikzScaleFactorIsRefused() throws Exception {
		// As in FTRefSeqDependencyTest: the core test classes, APITest among them, are not on the ft
		// test classpath, only AbstractGenDocFiles from the core test jar is.
		File baseDir = new File(System.getProperty("buildDirectory", "target"), "data");
		FTProject project = new FTProject(new GSCommon(baseDir), "human_virus", null, null, null, null, null, null,
				null, null, null, true);
		String hint = project.getReplacementHint("ft.tikzScaleFactor");
		assertTrue(hint, hint.contains("ft.xFactorLatex") && hint.contains("ft.yFactorLatex"));
		assertTrue(project.getReplacementHint("refSeq.limitForGenbankAccess").contains("refseq.limitForGenbankAccess"));
		assertNull(project.getReplacementHint("ft.xFactorLatex"));
	}
}
