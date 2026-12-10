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

import java.io.*;

import me.tongfei.progressbar.ProgressBar;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResource;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.util.progressbar.GSProgressBarCreator;

/**
 * Loads the k-mer bloom-filter index ({@link ProbFilter}) from the stored database file, or reuses the
 * already-made in-memory index.
 *
 * @param <P> the project type
 */
public class LoadIndexGoal<P extends GSProject> extends ObjectGoal<ProbFilter, P> implements Goal.LogHeapInfo {
	private final ObjectGoal<ProbFilter, P> bloomIndex;
	private final File dbFile;

	/**
	 * Creates the goal, wiring the bloom-index and store-index goals it loads from.
	 *
	 * @param project        the project this goal belongs to
	 * @param key            the key under which this goal is registered
	 * @param bloomIndex     the goal supplying the in-memory bloom index, if already made
	 * @param storeIndexGoal the goal supplying the on-disk store index file
	 * @param dependencies   any further goals this goal depends on
	 */
	@SafeVarargs
	public LoadIndexGoal(P project, GoalKey key, ObjectGoal<ProbFilter, P> bloomIndex,
			FileGoal<P> storeIndexGoal, Goal<P>... dependencies) {
		super(project, key,
				project.getDBPath() == null ? append(dependencies, bloomIndex, storeIndexGoal) : dependencies);
		this.bloomIndex = bloomIndex;
		this.dbFile = getProject().getDBPath() == null ? storeIndexGoal.getFile() : new File(getProject().getDBPath());
	}

	@Override
	protected void doMakeThis() {
		try {
			if (booleanConfigValue(GSConfigKey.PROGRESS_BAR) && !bloomIndex.isMade()) {
				try (StreamingResource.StreamAccess sa = new StreamingFileResource(dbFile, false).openStream()) {
					try (ProgressBar pb = GSProgressBarCreator.newGSProgressBar(getKey().getName(), sa, null)) {
						doLoadIndex(sa.getInputStream());
					}
				}
			}
			else {
				doLoadIndex(StreamProvider.getInputStreamForFile(dbFile));
			}
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}

	/**
	 * Loads the index from the given stream, or reuses the in-memory bloom index when it is already made.
	 *
	 * @param stream the stream to load the index from
	 */
	protected void doLoadIndex(InputStream stream) {
		try {
			ProbFilter filter = bloomIndex.isMade() ? bloomIndex.get()
					: ProbFilter.load(stream);
			set(filter);
		} catch (ClassNotFoundException e) {
			throw new RuntimeException(e);
		} catch (InvalidClassException e) {
			throw new RuntimeException("Index file version does not match genestrip library version.", e);
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}
}
