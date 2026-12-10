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

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.fastq.AbstractLoggingFastqStreamer;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.util.ByteArrayUtil;

import java.io.*;
import java.util.Map;

/**
 * Streams the input FASTQ resources and extracts every read whose descriptor starts with the configured extract
 * key, writing the matching reads to per-key output files or to standard out. Produces no cached result.
 *
 * @param <P> the project type
 */
public class ExtractGoal<P extends GSProject> extends Goal<P> {
	private final ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal;
	private final ExecutionContext bundle;

	/**
	 * Creates the goal.
	 *
	 * @param project      the project this goal belongs to
	 * @param key          the key under which this goal is registered
	 * @param fastqMapGoal goal supplying the per-key map of fastq input resources to extract from
	 * @param bundle       the execution context driving the parallel processing
	 * @param deps         additional goals this goal depends on
	 */
	@SafeVarargs
	public ExtractGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
					   ExecutionContext bundle, Goal<P>... deps) {
		super(project, key, Goal.append(deps, fastqMapGoal));
		this.fastqMapGoal = fastqMapGoal;
		this.bundle = bundle;
	}

	@Override
	public boolean isMade() {
		return false;
	}

	@Override
	protected void doMakeThis() {
		AbstractLoggingFastqStreamer matcher = null;
		try {
			Map<String, StreamingResourceStream> map = fastqMapGoal.get();
			String filter = stringConfigValue(GSConfigKey.EXTRACT_KEY);
			if (filter == null || filter.isEmpty()) {
				if (getLogger().isDebugEnabled()) {
					getLogger().error("Missing extract key in config entry " + GSConfigKey.EXTRACT_KEY + ".");
				}
				return;
			}

			OutputStream[] psRef = new OutputStream[1];
			for (String key : map.keySet()) {
				StreamingResourceStream fastqs = map.get(key);
				if (matcher == null) {
					matcher = new AbstractLoggingFastqStreamer(intConfigValue(GSConfigKey.KMER_SIZE), intConfigValue(GSConfigKey.INITIAL_READ_SIZE_BYTES),
							intConfigValue(GSConfigKey.THREAD_QUEUE_SIZE), bundle, true) {
						@Override
						protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) throws IOException {
							if (ByteArrayUtil.startsWith(readStruct.readDescriptor, 1, filter)) {
								readStruct.write(psRef[0]);
							}
						}

						@Override
						protected boolean isProgressBar() {
							return booleanConfigValue(GSConfigKey.PROGRESS_BAR);
						}

						@Override
						protected String getProgressBarTaskName() {
							return getKey().getName();
						}
					};
				}
				if (booleanConfigValue(GSConfigKey.WRITE_FILTERED_FASTQ)) {
					File filteredFile = getProject().getOutputFile(getKey().getName(), key, null, GSFileType.FASTQ_RES,
							booleanConfigValue(GSConfigKey.GZIP_FASTQ_OUTPUT));
					try (FileOutputStream ps = new FileOutputStream(filteredFile)) {
						psRef[0] = ps;
						matcher.processFastqStreams(fastqs);
					}
				}
				else {
					psRef[0] = System.out;
					matcher.processFastqStreams(fastqs);
				}
			}
		} catch (IOException e) {
			throw new RuntimeException(e);
		} finally {
			if (matcher != null) {
				// dump() interrupts the calling thread along with the consumers. That interrupt is not
				// an abort and must not stay behind: it would break the caller's next interruptible
				// I/O, such as a FileChannel. An interrupt from outside is kept.
				boolean interrupted = Thread.currentThread().isInterrupted();
				matcher.dump();
				if (!interrupted) {
					Thread.interrupted();
				}
			}
		}
	}
}
