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
package org.metagene.genestrip.goals;

import java.io.File;
import java.util.Collections;
import java.util.List;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.tax.NCBITaxTreeFormat;

/**
 * Downloads the NCBI taxonomy dump ({@code taxdmp.zip}) into the common directory. The tree is read
 * straight from the archive (see {@link NCBITaxTreeFormat}), so nothing is extracted.
 *
 * @param <P> the project type
 */
public class TaxIdFileDownloadGoal<P extends GSProject> extends GSFileDownloadGoal<P> {
	/** File name of the NCBI taxonomy dump archive. */
	public static final String TAX_DMP_ZIP = NCBITaxTreeFormat.TAX_DMP_ZIP;
	/** FTP directory on the NCBI server holding the taxonomy dump. */
	public static final String FTP_DIR = "/pub/taxonomy";

	private final List<File> files;

	/**
	 * Creates the goal that downloads the NCBI taxonomy dump.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param deps    the goals this goal depends on
	 */
	@SafeVarargs
	public TaxIdFileDownloadGoal(P project, GoalKey key, Goal<P>... deps) {
		super(project, key, deps);
		files = Collections.singletonList(new File(getProject().getCommon().getCommonDir(), TAX_DMP_ZIP));
	}

	@Override
	public List<File> getFiles() {
		return files;
	}

	@Override
	protected String getFTPDir(File file) {
		return FTP_DIR;
	}
}
