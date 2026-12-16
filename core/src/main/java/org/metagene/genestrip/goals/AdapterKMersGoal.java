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
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Reads the <i>k</i>-mers of the project's adapter fasta files, which the passes that build a database
 * leave out, as they leave out dusty ones. The files are those the result of {@link AdditionalFastasGoal}
 * maps to {@link AdditionalFastasGoal#ADAPTER_NODE}: the ones {@code adapterFastas} lists and the ones
 * {@code additional.txt} names with {@code adapter} in place of the tax id.
 * <p>
 * Without adapter files the value is an empty set, not {@code null}: an object goal whose value is
 * {@code null} counts as not made and would be made again on every request.
 *
 * @param <P> the project type
 */
public class AdapterKMersGoal<P extends GSProject> extends ObjectGoal<AdapterKMers, P> {
	private final AdditionalFastasGoal<P> additionalGoal;

	/**
	 * Creates the goal.
	 *
	 * @param project        the project
	 * @param key            the key under which this goal is registered
	 * @param additionalGoal the goal that names the adapter files
	 * @param deps           further goals this goal depends on
	 */
	@SafeVarargs
	public AdapterKMersGoal(P project, GoalKey key, AdditionalFastasGoal<P> additionalGoal, Goal<P>... deps) {
		super(project, key, Goal.append(deps, additionalGoal));
		this.additionalGoal = additionalGoal;
	}

	@Override
	protected void doMakeThis() {
		List<File> files = new ArrayList<>();
		for (Map.Entry<File, TaxIdNode> entry : additionalGoal.get().entrySet()) {
			if (AdditionalFastasGoal.isAdapterNode(entry.getValue())) {
				files.add(entry.getKey());
			}
		}
		// The map has no order; sorted, the log names the files alike from run to run.
		Collections.sort(files);
		try {
			AdapterKMers kmers = createAdapterKMers(files);
			if (!files.isEmpty() && getLogger().isInfoEnabled()) {
				getLogger().info("Adapter k-mers to leave out: " + kmers.size() + " from " + files);
			}
			if (!kmers.getUnmatchedExcludes().isEmpty() && getLogger().isWarnEnabled()) {
				getLogger().warn("No adapter entry has these names of " + GSConfigKey.ADAPTER_EXCLUDES.getName() + ": "
						+ kmers.getUnmatchedExcludes());
			}
			set(kmers);
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}

	/**
	 * Reads the <i>k</i>-mers of the adapter files, leaving out the entries {@code adapterExcludes}
	 * names.
	 *
	 * @param files the adapter files, possibly none
	 * @return the <i>k</i>-mers
	 * @throws IOException if a file cannot be read
	 */
	protected AdapterKMers createAdapterKMers(List<File> files) throws IOException {
		@SuppressWarnings("unchecked")
		List<String> excludes = (List<String>) configValue(GSConfigKey.ADAPTER_EXCLUDES);
		return new AdapterKMers(files, intConfigValue(GSConfigKey.KMER_SIZE),
				booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES),
				excludes == null ? Collections.emptyList() : excludes);
	}
}
