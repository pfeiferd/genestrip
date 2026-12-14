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
import java.io.IOException;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader;
import org.metagene.genestrip.goals.GSFileDownloadGoal;
import org.metagene.genestrip.goals.genbank.AssemblyFileDownloadGoal;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;

/**
 * Downloads RefSeq's assembly summary for the installed release.
 * <p>
 * NCBI keeps a single {@code assembly_summary_refseq.txt}, overwritten as assemblies are added, renamed
 * and withdrawn; it carries no release number and no older copies are kept. A summary fetched long
 * before or after the release a database is built from names directories that have moved since and
 * assemblies that are gone, whose reports then cannot be fetched. So the summary is stored under the
 * release that was installed when it was fetched, {@code release<n>/assembly_summary_refseq.txt} in
 * the common RefSeq directory, the way the catalog carries the release in its name: a new release,
 * which is a new {@code RELEASE_NUMBER}, finds no summary under its number and fetches one.
 *
 * @param <P> the project type
 */
public class RefSeqAssemblySummaryGoal<P extends GSProject> extends GSFileDownloadGoal<P> {
	private final FileGoal<P> releaseNumberGoal;
	private List<File> files;

	/**
	 * Creates the goal.
	 *
	 * @param project           the project
	 * @param key               the key under which this goal is registered
	 * @param releaseNumberGoal the goal providing the file with the installed release number
	 * @param deps              further goals this goal depends on
	 */
	@SafeVarargs
	public RefSeqAssemblySummaryGoal(P project, GoalKey key, FileGoal<P> releaseNumberGoal, Goal<P>... deps) {
		super(project, key, Goal.append(deps, releaseNumberGoal));
		this.releaseNumberGoal = releaseNumberGoal;
	}

	/**
	 * Returns the summary file of the installed release. It is only there once the goal is made.
	 *
	 * @return the summary file
	 */
	public File getFile() {
		return getFiles().get(0);
	}

	@Override
	public List<File> getFiles() {
		if (files == null) {
			releaseNumberGoal.make();
			try {
				String release = new String(Files.readAllBytes(releaseNumberGoal.getFile().toPath())).trim();
				File dir = new File(getProject().getCommon().getRefSeqDir(), "release" + release);
				files = Collections.singletonList(new File(dir, AssemblySummaryReader.ASSEMLY_SUM_REFSEQ));
			} catch (IOException e) {
				throw new RuntimeException(e);
			}
		}
		return files;
	}

	@Override
	protected String getFTPDir(File file) {
		return AssemblyFileDownloadGoal.FTP_DIR_REFSEQ;
	}

	@Override
	protected void makeFile(File file) throws IOException {
		file.getParentFile().mkdirs();
		super.makeFile(file);
	}
}
