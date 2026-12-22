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
package org.metagene.genestrip.match;
import java.nio.charset.StandardCharsets;

import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;

/**
 * The result of matching FASTQ reads against the k-mer database: the per-tax-id
 * statistics ({@link CountsPerTaxid}) together with the global totals and the k-mer
 * length used.
 */
public class MatchingResult implements Serializable {
	private static final long serialVersionUID = 1L;
	
	/** The k-mer length used for matching. */
	private final int k;
	/** The per-tax-id statistics, keyed by tax id. */
	private final Map<String, CountsPerTaxid> taxid2Stats;
	/** The global totals across all tax ids. */
	private final CountsPerTaxid globalStats;
	/**
	 * Creates the entries {@link #completeResults(Database)} adds for missing parent nodes, so that they
	 * are of the same class as the matcher's own; {@code null} for plain {@link CountsPerTaxid}.
	 */
	private transient CountsFactory countsFactory;

	/** Creates the counts of a tax id. */
	public interface CountsFactory {
		/**
		 * Creates the counts of a tax id with no reads.
		 *
		 * @param level the depth of the tax id's node in the tree
		 * @param taxid the tax id
		 * @return the counts
		 */
		CountsPerTaxid create(int level, String taxid);
	}

	/**
	 * Creates a matching result from the per-tax-id statistics and the global totals.
	 *
	 * @param k              the k-mer length used for matching
	 * @param taxid2Stats    the per-tax-id statistics, keyed by tax id
	 * @param totalDesc      the descriptor of the overall best-matching contig, or {@code null}
	 * @param totalReads     the total number of reads
	 * @param totalKMers     the total number of k-mers
	 * @param totalBPs       the total number of base pairs
	 */
	public MatchingResult(int k, Map<String, CountsPerTaxid> taxid2Stats, String totalDesc, long totalReads, long totalKMers, long totalBPs) {
		this.k = k;
		globalStats =  new CountsPerTaxid(0, null, totalReads, totalKMers, totalBPs);
		if (totalDesc != null) {
			byte[] bytes = totalDesc.getBytes(StandardCharsets.UTF_8);
			System.arraycopy(bytes, 0, globalStats.maxContigDescriptor,0, Math.min(bytes.length, globalStats.maxContigDescriptor.length));
		}
		this.taxid2Stats = taxid2Stats;
	}

	/**
	 * Sets what creates the entries {@link #completeResults(Database)} adds for missing parent nodes.
	 *
	 * @param countsFactory the factory, or {@code null} for plain {@link CountsPerTaxid}
	 */
	public void setCountsFactory(CountsFactory countsFactory) {
		this.countsFactory = countsFactory;
	}


	/**
	 * Finalizes the result against the given database: adds any missing parent nodes,
	 * sorts the entries into taxonomy-tree order and computes each entry's position,
	 * db-normalized and accumulated (subtree) values.
	 *
	 * @param database the database to finalize the result against
	 */
	public void completeResults(Database database) {
		completeResults(database, database.getStats()::getLong);
	}

	/**
	 * Finalizes the result as {@link #completeResults(Database)} does, with the k-mers each tax id holds
	 * in the database given, for a database matched as if it held other k-mers (see
	 * {@link org.metagene.genestrip.store.KMerStore#setLookupFilter}).
	 *
	 * @param database the database to finalize the result against
	 * @param dbKMers  the k-mers stored per tax id
	 */
	public void completeResults(Database database, java.util.function.ToLongFunction<String> dbKMers) {
		taxid2Stats.put(globalStats.getTaxid(), globalStats);

		SmallTaxTree tree = database.getTaxTree();
		// Add potentially missing parent nodes for report.
		for (String key : new ArrayList<>(taxid2Stats.keySet())) {
			SmallTaxIdNode node = tree.getNodeByTaxId(key);
			if (node != null) {
				for (node = node.getParent(); node != null; node = node.getParent()) {
					if (!taxid2Stats.containsKey(node.getTaxId())) {
						taxid2Stats.put(node.getTaxId(), countsFactory != null
								? countsFactory.create(node.getLevel(), node.getTaxId())
								: new CountsPerTaxid(node.getLevel(), node.getTaxId(), 0));
					}
				}
			}
		}

		//globalStats.completeValues(pos++, database.getStats().getLong(null), tree.getNodeByTaxId("1"));
		List<String> keys = new ArrayList<String>(taxid2Stats.keySet());
		tree.sortTaxidsViaTree(keys);
		int pos = 0;
		for (String key : keys) {
			CountsPerTaxid stats = taxid2Stats.get(key);
			SmallTaxIdNode node = tree.getNodeByTaxId(key);
			stats.completeValues(pos++, dbKMers.applyAsLong(key), node);
			if (node != null) {
				for (node = node.getParent(); node != null; node = node.getParent()) {
					CountsPerTaxid stats2 = taxid2Stats.get(node.getTaxId());
					if (stats2 != null) {
						stats2.accumulateFrom(stats);
					}
				}
			}
		}
	}

	/**
	 * Estimates, for every tax id of rank species or below, the share of its stored k-mers that the
	 * sample contains, with a confidence interval and the evolutionary distance derived from it (see
	 * {@link SharedFractionEstimator}). A tax id without a determinate rank of its own, such as a strain
	 * of rank "no rank", counts as below species if its nearest ancestor with a determinate rank is
	 * species or below. Must run after {@link #completeResults(Database)}, which supplies the stored
	 * k-mer counts.
	 *
	 * @param database  the database the result was matched against
	 * @param estimator the estimator to use
	 */
	public void estimateSharedFractions(Database database, SharedFractionEstimator estimator) {
		SmallTaxTree tree = database.getTaxTree();
		for (CountsPerTaxid stats : taxid2Stats.values()) {
			SmallTaxIdNode node = tree.getNodeByTaxId(stats.getTaxid());
			if (isSpeciesOrBelow(node)) {
				estimator.estimate(stats);
			}
		}
	}

	private static boolean isSpeciesOrBelow(SmallTaxIdNode node) {
		for (; node != null; node = node.getParent()) {
			Rank rank = node.getRank();
			if (rank != null && !rank.isIndeterminate()) {
				return rank == Rank.SPECIES || rank.isBelow(Rank.SPECIES);
			}
		}
		return false;
	}

	/**
	 * Returns the k-mer length used for matching.
	 *
	 * @return the k-mer length
	 */
	public int getK() {
		return k;
	}

	/**
	 * Returns an unmodifiable view of the per-tax-id statistics, keyed by tax id.
	 *
	 * @return the per-tax-id statistics
	 */
	public Map<String, CountsPerTaxid> getTaxid2Stats() {
		return Collections.unmodifiableMap(taxid2Stats);
	}

	/**
	 * Returns the global totals across all tax ids.
	 *
	 * @return the global statistics
	 */
	public CountsPerTaxid getGlobalStats() {
		return globalStats;
	}
}