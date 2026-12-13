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
package org.metagene.genestrip;

import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.util.Properties;

import org.junit.Test;

/**
 * Tests that a renamed or replaced configuration key is refused with its replacement named, whatever
 * the strictness of the check, and that the new keys are accepted.
 */
public class ReplacedConfigKeysTest {

	private static GSProject project(String key, String value) throws Exception {
		Properties props = new Properties();
		props.setProperty(key, value);
		return new GSProject(new GSCommon(APITest.getBaseDir()), "human_virus", null, null, null, null, null, null,
				props, GSGoalKey.DB, null, true);
	}

	private static void assertRefused(String key, String value, String replacement) throws Exception {
		try {
			project(key, value);
			fail(key + " must be refused");
		} catch (IllegalArgumentException e) {
			assertTrue(e.getMessage(), e.getMessage().contains(key) && e.getMessage().contains(replacement));
		}
	}

	/** The old names end the run and say what to write instead. */
	@Test
	public void testOldNamesAreRefused() throws Exception {
		assertRefused("refSeq.limitForGenbankAccess", "1", "refseq.limitForGenbankAccess");
		assertRefused("refSeq.limitForGenbankRank", "species", "refseq.limitForGenbankRank");
		assertRefused("reqseq.extract.gzip", "true", "refseq.extract.gzip");
		assertRefused("posRatioFilter", "0.2", "minPosCountFilter");
		assertRefused("svgKmerNodeIndentFactor", "100", "svgNodeIndentFactor");
		assertRefused("svgDistanceIndent", "true", "svgNodeIndentBasis=distance");
		assertRefused("refseq.assemblyMetadataGap", "100", "assembly reports");
	}

	/** The new names are taken. */
	@Test
	public void testNewNamesAreTaken() throws Exception {
		org.junit.Assert.assertEquals(7, project("refseq.limitForGenbankAccess", "7").intConfigValue(GSConfigKey.REQ_SEQ_LIMIT_FOR_GENBANK));
		assertSame(GSConfigKey.SVGIndentBasis.DISTANCE,
				project("svgNodeIndentBasis", "distance").configValue(GSConfigKey.SVG_NODE_INDENT_BASIS));
		assertTrue(0.25 == project("minPosCountFilter", "0.25").doubleConfigValue(GSConfigKey.MIN_POS_COUNT_FILTER));
	}
}
