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

import java.io.File;
import java.util.Arrays;
import java.util.List;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader;
import org.metagene.genestrip.goals.genbank.AssemblyFileDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;

/**
 * Download goal for the RefSeq {@code RELEASE_NUMBER} file, which identifies the installed RefSeq
 * release, and for RefSeq's assembly summary {@code assembly_summary_refseq.txt}, which goes with it.
 * <p>
 * NCBI keeps a single assembly summary, overwritten as assemblies are added, renamed and withdrawn; it
 * carries no release number and no older copies are kept. A summary fetched long before or after the
 * release a database is built from names directories that have moved since and assemblies that are
 * gone, whose reports then cannot be fetched. So it is fetched together with the release number and
 * cleaned together with it: a new release, which is a new {@code RELEASE_NUMBER}, comes with a new
 * summary. There is only ever one of each in the common RefSeq directory.
 *
 * @param <P> the project type
 */
public class RefSeqRNumDownloadGoal<P extends GSProject> extends RefSeqDownloadGoal<P> {
	/** The name of the RefSeq release-number file. */
	public static final String RELEASE_NUMBER_FILE_NAME = "RELEASE_NUMBER";

	private final File releaseNumberFile;
	private final File assemblySummaryFile;
	private final List<File> files;

	/**
	 * Creates the download goal for the RefSeq release-number file and the assembly summary.
	 *
	 * @param project the project this goal belongs to.
	 * @param key     the key under which this goal is registered
	 * @param deps the goals this goal depends on.
	 */
	@SafeVarargs
	public RefSeqRNumDownloadGoal(P project, GoalKey key, Goal<P>... deps) {
		super(project, key, deps);
		File dir = project.getCommon().getRefSeqDir();
		releaseNumberFile = new File(dir, RELEASE_NUMBER_FILE_NAME);
		assemblySummaryFile = new File(dir, AssemblySummaryReader.ASSEMLY_SUM_REFSEQ);
		files = Arrays.asList(releaseNumberFile, assemblySummaryFile);
	}

	/**
	 * Returns the release-number file, the goal's main output. The goal has a second file, the
	 * assembly summary, see {@link #getAssemblySummaryFile()}.
	 *
	 * @return the release-number file
	 */
	@Override
	public File getFile() {
		return releaseNumberFile;
	}

	/**
	 * Returns RefSeq's assembly summary that goes with the installed release. It is only there once the
	 * goal is made.
	 *
	 * @return the summary file
	 */
	public File getAssemblySummaryFile() {
		return assemblySummaryFile;
	}

	@Override
	protected String getFTPDir(File file) {
		// The summary is not in RefSeq's release folder but in the genomes folder of the same server.
		return assemblySummaryFile.equals(file) ? AssemblyFileDownloadGoal.FTP_DIR_REFSEQ : RELEASE_FOLDER;
	}

	@Override
	protected String buildHttpURL(File file) {
		// The RefSeq base URL ends in /refseq; the summary is reached from the server's root.
		if (assemblySummaryFile.equals(file)) {
			return stringConfigValue(GSConfigKey.HTTP_BASE_URL) + AssemblyFileDownloadGoal.FTP_DIR_REFSEQ + "/"
					+ file.getName();
		}
		return super.buildHttpURL(file);
	}

	@Override
	public List<File> getFiles() {
		return files;
	}
}
