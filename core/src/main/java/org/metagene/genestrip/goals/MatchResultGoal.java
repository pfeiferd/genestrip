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
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.FastqKMerMatcher;
import org.metagene.genestrip.match.HitCountingFastqKMerMatcher;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.SharedFractionEstimator;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import java.io.File;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Runs the k-mer matcher over each input fastq stream against the database and produces the per-key
 * {@link MatchingResult}s, optionally also writing filtered and kraken-style output files.
 *
 * @param <P> the project type
 */
public class MatchResultGoal<P extends GSProject> extends ObjectGoal<Map<String, MatchingResult>, P> {
	private final ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal;
	private final ObjectGoal<Database, P> storeGoal;
	private final ExecutionContext bundle;
	private final boolean longReads;
	private AfterMatchCallback afterMatchCallback;

	/**
	 * Creates the goal wiring the fastq map and database goals that supply the matcher's inputs.
	 *
	 * @param project the project this goal belongs to
	 * @param key the goal key identifying this goal
	 * @param longReads whether this is the long-read variant, which matches without classifying reads
	 * @param fastqMapGoal the goal supplying the per-key fastq input streams
	 * @param storeGoal the goal supplying the database to match against
	 * @param bundle the execution context providing threads and progress reporting
	 * @param deps additional goals this goal depends on
	 */
	@SafeVarargs
	public MatchResultGoal(P project, GoalKey key, boolean longReads, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                           ObjectGoal<Database, P> storeGoal, ExecutionContext bundle, Goal<P>... deps) {
		super(project, key, Goal.append(deps, fastqMapGoal, storeGoal));
		this.fastqMapGoal = fastqMapGoal;
		this.storeGoal = storeGoal;
		this.bundle = bundle;
		this.longReads = longReads;
	}

	/**
	 * Returns the goal supplying the per-key fastq input streams.
	 *
	 * @return the fastq map goal
	 */
	public ObjectGoal<Map<String, StreamingResourceStream>, P> getFastqMapGoal() {
		return fastqMapGoal;
	}

	@Override
	protected void doMakeThis() {
		FastqKMerMatcher matcher = null;
		try {
			Map<String, MatchingResult> matchResults = new LinkedHashMap<>(); // To preserver order of keys.
			Map<String, StreamingResourceStream> map = fastqMapGoal.get();
			Database database = null;
			KMerStore<SmallTaxIdNode> store = null;

			for (String key : map.keySet()) {
				File filteredFile = null;
				File krakenOutStyleFile = null;
				StreamingResourceStream fastqs = map.get(key);

				if (booleanConfigValue(GSConfigKey.WRITE_FILTERED_FASTQ)) {
					filteredFile = getProject().getOutputFile(getKey().getName(), key, null, GSFileType.FASTQ_RES,
							booleanConfigValue(GSConfigKey.GZIP_FASTQ_OUTPUT));
				}
				if (booleanConfigValue(GSConfigKey.WRITE_KRAKEN_STYLE_OUT)) {
					krakenOutStyleFile = getProject().getOutputFile(getKey().getName(), key, null,
							GSFileType.KRAKEN_OUT_RES, false);
				}

				if (matcher == null) {
					database = storeGoal.get();
					SmallTaxTree taxTree = database.getTaxTree();
					store = database.convertKMerStore();

					store.setUseFilter(booleanConfigValue(GSConfigKey.USE_BLOOM_FILTER_FOR_MATCH));

					// The long-read variant matches without classifying reads; everything else classifies.
					matcher = createMatcher(store,
							longReads ? null : taxTree,
							bundle, booleanConfigValue(GSConfigKey.WITH_PROBS),
							database.getConfigInfo().getProperty(GSProject.DB_MD5));
					if (afterMatchCallback != null) {
						matcher.setAfterMatchCallback(new FastqKMerMatcher.AfterMatchCallback() {
							@Override
							public void afterMatch(FastqKMerMatcher.MatcherReadEntry entry, boolean found) {
								afterMatchCallback.afterMatch(entry, found);
							}
						});
					}
				}
				// Set anew for every key, on the matcher's own copy of the store: a key may filter otherwise.
				KMerStore.LookupFilter<SmallTaxIdNode> lookupFilter = createLookupFilter(database, key);
				if (!store.setLookupFilter(lookupFilter)) {
					throw new IllegalStateException("The store of the database cannot filter its lookups.");
				}
				MatchingResult res = matcher.runMatcher(fastqs, filteredFile, krakenOutStyleFile);
				final Database db = database;
				res.completeResults(database, taxid -> getDbKMers(db, key, taxid));
				res.estimateSharedFractions(database, new SharedFractionEstimator(res.getK(),
						doubleConfigValue(GSConfigKey.SHARED_FRACTION_CONFIDENCE)));
				matchResults.put(key, res);
				if (afterMatchCallback != null) {
					afterMatchCallback.afterKey(key, res);
				}
			}
			set(matchResults);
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

	/**
	 * Returns the k-mers the database holds at a tax id, as the result of a key reports them. By default
	 * those of the database; a subclass whose lookup filter matches as if the database held other k-mers
	 * (see {@link #createLookupFilter}) gives those.
	 *
	 * @param database the database matched against
	 * @param key      the key of the fastq files
	 * @param taxid    the tax id
	 * @return the k-mers stored at the tax id
	 */
	protected long getDbKMers(Database database, String key, String taxid) {
		return database.getStats().getLong(taxid);
	}

	/**
	 * Returns a filter the matcher's lookups apply to every k-mer they find, before it is marked, counted
	 * or classified (see {@link KMerStore#setLookupFilter}). Asked for every key before its fastq files
	 * are matched, and set on the matcher's own copy of the store only. None by default.
	 *
	 * @param database the database matched against
	 * @param key      the key whose fastq files are matched next
	 * @return the filter, or {@code null} for none
	 */
	protected KMerStore.LookupFilter<SmallTaxIdNode> createLookupFilter(Database database, String key) {
		return null;
	}

	/**
	 * Creates the {@link FastqKMerMatcher} for the given store and tax tree, configured from the goal's config
	 * values.
	 *
	 * @param store the k-mer store to match reads against
	 * @param taxTree the tax tree used for read classification, or {@code null} to disable classification
	 * @param bundle the execution context providing threads and progress reporting
	 * @param withProbs whether match probabilities are computed
	 * @param dbMD5 the MD5 checksum of the database used
	 * @return the configured matcher
	 */
	protected FastqKMerMatcher createMatcher(KMerStore<SmallTaxIdNode> store, SmallTaxTree taxTree,
			ExecutionContext bundle, boolean withProbs, String dbMD5) {
		int initialReadSize = intConfigValue(GSConfigKey.INITIAL_READ_SIZE_BYTES);
		int maxQueueSize = intConfigValue(GSConfigKey.THREAD_QUEUE_SIZE);
		int maxPaths = intConfigValue(GSConfigKey.MAX_CLASSIFICATION_PATHS);
		double maxReadTaxErrorCount = doubleConfigValue(GSConfigKey.MAX_READ_TAX_ERROR_COUNT);
		double maxReadClassErrorCount = doubleConfigValue(GSConfigKey.MAX_READ_CLASS_ERROR_COUNT);
		boolean writeAll = booleanConfigValue(GSConfigKey.WRITE_ALL);
		int threshold = intConfigValue(GSConfigKey.MIN_KMERS_FOR_CLASS);
		// The overrides below are the same for both matchers; anonymous classes cannot share them.
		if (intConfigValue(GSConfigKey.KMER_HIT_COUNTER_BITS) == 2) {
			return new HitCountingFastqKMerMatcher(store, initialReadSize, maxQueueSize, bundle, withProbs, taxTree,
					maxPaths, maxReadTaxErrorCount, maxReadClassErrorCount, writeAll, threshold, dbMD5) {
				@Override
				protected boolean isOwnUniqueKMerBits() {
					return booleanConfigValue(GSConfigKey.PARALLEL_DB_MATCHING);
				}

				@Override
				protected boolean isProgressBar() {
					return booleanConfigValue(GSConfigKey.PROGRESS_BAR);
				}

				@Override
				protected String getProgressBarTaskName() {
					return getKey().getName();
				}

				@Override
				protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
					return MatchResultGoal.this.createCountsPerTaxid(level, taxid, maxReadSizeBytes);
				}
			};
		}
		return new FastqKMerMatcher(store, initialReadSize, maxQueueSize, bundle, withProbs, taxTree, maxPaths,
				maxReadTaxErrorCount, maxReadClassErrorCount, writeAll, threshold, dbMD5) {
			@Override
			protected boolean isOwnUniqueKMerBits() {
				return booleanConfigValue(GSConfigKey.PARALLEL_DB_MATCHING);
			}

			@Override
			protected boolean isProgressBar() {
				return booleanConfigValue(GSConfigKey.PROGRESS_BAR);
			}

			@Override
			protected String getProgressBarTaskName() {
				return getKey().getName();
			}

			@Override
			protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
				return MatchResultGoal.this.createCountsPerTaxid(level, taxid, maxReadSizeBytes);
			}
		};
	}

	/**
	 * Creates the counts of a tax id; both matchers of {@link #createMatcher} create their counts here.
	 * A subclass can return a subclass of {@link CountsPerTaxid} that counts more.
	 *
	 * @param level            the depth of the tax id in the taxonomy tree
	 * @param taxid            the tax id
	 * @param maxReadSizeBytes the maximum read descriptor size in bytes
	 * @return the counts
	 */
	protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
		return new CountsPerTaxid(level, taxid, maxReadSizeBytes);
	}

	/**
	 * Sets the callback invoked during matching.
	 *
	 * @param afterMatchCallback the callback to invoke, or {@code null} to disable it
	 */
	public void setAfterMatchCallback(AfterMatchCallback afterMatchCallback) {
		this.afterMatchCallback = afterMatchCallback;
	}

	/**
	 * Callback invoked during matching: once per finished key and once per matched read.
	 */
	public interface AfterMatchCallback {
		/**
		 * Called once all reads for a map key have been matched.
		 *
		 * @param key the map key that was completed
		 * @param res the matching result for that key
		 */
		public void afterKey(String key, MatchingResult res);

		/**
		 * Called for each matched read.
		 *
		 * @param entry the read entry that was matched
		 * @param found whether the read matched the database
		 */
		public void afterMatch(FastqKMerMatcher.MatcherReadEntry entry, boolean found);
	}
}
