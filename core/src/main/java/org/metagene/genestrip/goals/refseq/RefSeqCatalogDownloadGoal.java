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
import java.text.MessageFormat;
import java.util.ArrayList;
import java.util.List;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;

/**
 * Download goal for the RefSeq release catalog ({@code .catalog.gz}) and the matching
 * {@code files.installed} listing, whose file names are derived from the current release number.
 *
 * @param <P> the project type
 */
public class RefSeqCatalogDownloadGoal<P extends GSProject> extends RefSeqDownloadGoal<P> {
	/** Remote folder holding the RefSeq release catalog files. */
	public static final String CATALOG_FOLDER = RELEASE_FOLDER + "/release-catalog";
	/** Name pattern for the release catalog file, parameterized by release number. */
	public static final String CATALOG_BASE_NAME = "RefSeq-release{0}.catalog.gz";
	/** Name pattern for the {@code files.installed} listing, parameterized by release number. */
	public static final String FILES_INSTALLED_NAME = "release{0}.files.installed";

	private final FileGoal<P> releaseNumberGoal;
	private List<File> files;

	/**
	 * Creates the goal, wiring the release-number goal that determines the catalog file names.
	 *
	 * @param project           the project this goal belongs to
	 * @param key               the key under which this goal is registered
	 * @param releaseNumberGoal the goal that determines the current RefSeq release number
	 * @param deps              the goals this goal depends on
	 */
	@SafeVarargs
	public RefSeqCatalogDownloadGoal(P project, GoalKey key, FileGoal<P> releaseNumberGoal,
			Goal<P>... deps) {
		super(project, key, Goal.append(deps, releaseNumberGoal));
		this.releaseNumberGoal = releaseNumberGoal;
	}

	/**
	 * The downloaded RefSeq release catalog file.
	 *
	 * @return the catalog file
	 */
	public File getCatalogFile() {
		return getFiles().get(0);
	}

	/**
	 * The downloaded {@code files.installed} listing that accompanies the catalog.
	 *
	 * @return the {@code files.installed} listing file
	 */
	public File getInstalledFilesFile() {
		return getFiles().get(1);
	}

	/**
	 * Resolves the catalog and {@code files.installed} file paths for the current RefSeq release,
	 * making the release-number goal first to learn the release number.
	 */
	@Override
	public List<File> getFiles() {
		if (files == null) {
			releaseNumberGoal.make();
			try {
				byte[] encoded = Files.readAllBytes(releaseNumberGoal.getFile().toPath());
				String releaseNumber = new String(encoded).trim();

				String catalog = MessageFormat.format(CATALOG_BASE_NAME, releaseNumber);
				String filesInstalled = MessageFormat.format(FILES_INSTALLED_NAME, releaseNumber);

				files = new ArrayList<File>();

				files.add(new File(getProject().getCommon().getRefSeqDir(), catalog));
				files.add(new File(getProject().getCommon().getRefSeqDir(), filesInstalled));
			} catch (IOException e) {
				throw new RuntimeException(e);
			}			
		}
		return files;
	}
	
	@Override
	protected String getFTPDir(File file) {
		return CATALOG_FOLDER;
	}
}
