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

import java.io.File;
import java.util.Collections;
import java.util.List;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader;
import org.metagene.genestrip.goals.GSFileDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;

/**
 * Downloads GenBank's assembly summary file into the project's common genbank directory. RefSeq's is
 * fetched per release by {@link org.metagene.genestrip.goals.refseq.RefSeqRNumDownloadGoal}, with the release number.
 *
 * @param <P> the project type
 */
public class AssemblyFileDownloadGoal<P extends GSProject> extends GSFileDownloadGoal<P> {
	/** Remote directory holding the GenBank assembly summary file. */
	public static final String FTP_DIR_GENBANK = "/genomes/genbank";
	/** Remote directory holding the RefSeq assembly summary file. */
	public static final String FTP_DIR_REFSEQ = "/genomes/refseq";

	private final List<File> files;

	/**
	 * Creates the goal that downloads the GenBank and RefSeq assembly summary files.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param deps additional goal dependencies
	 */
	@SafeVarargs
	public AssemblyFileDownloadGoal(P project, GoalKey key, Goal<P>... deps) {
		super(project, key, deps);
		// Genbank's summary only. RefSeq's is fetched with the release number by RefSeqRNumDownloadGoal,
		// which is the one place that knows where it lies.
		files = Collections.singletonList(
				new File(project.getCommon().getGenbankDir(), AssemblySummaryReader.ASSEMLY_SUM_GENBANK));
	}

	@Override
	public List<File> getFiles() {
		return files;
	}

	@Override
	protected String getFTPDir(File file) {
		return FTP_DIR_GENBANK;
	}
}
