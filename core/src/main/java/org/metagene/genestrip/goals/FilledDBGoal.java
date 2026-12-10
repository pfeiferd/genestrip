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

import java.io.IOException;
import java.io.InputStream;
import java.io.InvalidClassException;

import me.tongfei.progressbar.ProgressBar;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResource;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.InvalidDatabaseClassException;
import org.metagene.genestrip.util.progressbar.GSProgressBarCreator;

/**
 * Provides the filled database, either taken from the in-memory fill goal or loaded from the stored temporary
 * database file.
 *
 * @param <P> the project type
 */
public class FilledDBGoal<P extends GSProject> extends ObjectGoal<Database, P> {
	private final ObjectGoal<Database, P> fillDBGoal;
	private final FileGoal<P> filledStoreGoal;

	/**
	 * Creates the goal, wiring the in-memory fill goal and the stored temporary-database file goal.
	 *
	 * @param project         the project this goal belongs to
	 * @param key             the key under which this goal is registered
	 * @param fillDBGoal      the goal supplying the in-memory filled database
	 * @param filledStoreGoal the goal supplying the stored temporary database file
	 * @param dependencies    any further goals this goal depends on
	 */
	@SafeVarargs
	public FilledDBGoal(P project, GoalKey key, ObjectGoal<Database, P> fillDBGoal,
			FileGoal<P> filledStoreGoal, Goal<P>... dependencies) {
		super(project, key, append(dependencies, filledStoreGoal, fillDBGoal));
		this.fillDBGoal = fillDBGoal;
		this.filledStoreGoal = filledStoreGoal;
	}

	@Override
	protected void doMakeThis() {
		try {
			if (fillDBGoal.isMade()) {
				set(fillDBGoal.get());
			} else if (booleanConfigValue(GSConfigKey.PROGRESS_BAR)) {
				try (StreamingResource.StreamAccess sa = new StreamingFileResource(filledStoreGoal.getFile(), true).openStream()) {
					try (ProgressBar pb = GSProgressBarCreator.newGSProgressBar(getKey().getName(), sa, null)) {
						try (InputStream is = sa.getInputStream()) {
							set(Database.load(is, true));
						}
					}
				}
			} else {
				try (InputStream is = StreamProvider.getInputStreamForFile(filledStoreGoal.getFile(), true)) {
					set(Database.load(is, true));
				}
			}
		} catch (InvalidDatabaseClassException e) {
			throw e.toRuntimeException();
		} catch (IOException e) {
			throw new RuntimeException(e);
		} catch (ClassNotFoundException e) {
			throw new RuntimeException(e);
		}
	}
}
