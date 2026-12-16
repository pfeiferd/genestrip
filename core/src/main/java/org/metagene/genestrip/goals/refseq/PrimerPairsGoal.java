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
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.DB2FastqGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.primer.PrimerPair;
import org.metagene.genestrip.primer.PrimerPairFinder;
import org.metagene.genestrip.primer.PrimerOffTargets;
import org.metagene.genestrip.primer.PrimerRating;
import org.metagene.genestrip.primer.PrimerSites;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AbstractStoreFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Finds PCR primer pairs for the tax ids that {@code taxids} names, from their genomes and the database.
 * Without tax ids, the pairs are for the project's taxa as a whole, under {@link DB2FastqGoal#TOTAL}.
 * <p>
 * The genomes of the project's taxa are read once more, contig by contig. Each <i>k</i>-mer of a contig
 * that belongs to one of the tax ids is looked up in the database; it is specific to the tax id if the
 * database files it there - or, for a tax id with the suffix {@code +}, there or below, as for
 * {@code db2fastq}. The specific <i>k</i>-mers go to a {@link PrimerPairFinder}, which forms the pairs.
 * The pairs of all contigs are merged, and of the best the {@code primerCount} ones per tax id are chosen
 * whose amplicons do not overlap. The result maps each tax id to its pairs, best first.
 * <p>
 * Before the choice, a second pass over the same genomes records where the candidates' primers occur, on
 * either strand, see {@link PrimerSites}. A pair whose primers would yield products of another length
 * than the amplicon - off target - gets ten points per such product, and half a point per site of a
 * primer beyond those of the target products, so that pairs with multiple sites fall behind.
 * <p>
 * The second pass reads every genome the database's update read, as that decides what is specific,
 * {@code updateScope} included. In the genomes of other taxa it looks for sites where a primer could bind
 * despite mismatches, see {@link PrimerOffTargets}: the database's check is exact, a polymerase is not.
 * Each product the two primers would yield there costs twenty points, as it is a false positive of the
 * pair, and each site one point, up to ten.
 * <p>
 * The database vouches for the specificity of each primer as a whole <i>k</i>-mer, with respect to the
 * genomes its lowest common ancestor update read. It knows nothing of other species or of other
 * individuals of the species.
 *
 * @param <P> the project type
 */
public class PrimerPairsGoal<P extends GSProject> extends FastaReaderGoal<Map<String, List<PrimerPair>>, P> {
	// How many more pairs than chosen are kept per tax id, for the choice of non-overlapping ones.
	private static final int CANDIDATE_FACTOR = 20;

	private final ObjectGoal<AccessionMap, P> accessionMapGoal;
	private final ObjectGoal<Database, P> dbGoal;
	private final List<MyFastaReader> readers;

	// Per requested tax id, the tax ids at which the database's k-mers count as specific to it.
	private Map<String, Set<String>> allowed;
	// Whether no tax ids were requested, so that the pairs are for the project's taxa as a whole.
	private boolean total;
	// Set for the second pass, which records the sites of the candidates' primers.
	private PrimerSites sites;
	// Per contig of the second pass, the requested tax ids it serves.
	private Map<String, Set<String>> contigTaxids;
	// Set for the second pass, which also searches the other genomes for sites despite mismatches.
	private PrimerOffTargets offTargets;
	// What the update read, for the second pass to read the same.
	private GSConfigKey.UpdateScope updateScope;
	private Set<TaxIdNode> selectedTaxNodes;
	private Set<TaxIdNode> excludedTaxNodes;
	private KMerStore<String> store;

	/**
	 * Creates the goal.
	 *
	 * @param project          the project
	 * @param key              the key under which this goal is registered
	 * @param bundle           the execution context supplying the worker threads
	 * @param categoriesGoal   the goal supplying the RefSeq categories to read
	 * @param taxNodesGoal     the goal supplying the project's taxa
	 * @param fnaFilesGoal     the goal supplying the downloaded RefSeq files
	 * @param additionalGoal   the goal supplying the project's own fasta files
	 * @param accessionMapGoal the goal supplying the accession map
	 * @param dbGoal           the goal supplying the database
	 * @param deps             further goals this goal depends on
	 */
	@SafeVarargs
	public PrimerPairsGoal(P project, GoalKey key, ExecutionContext bundle,
			ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal, ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
			RefSeqFnaFilesDownloadGoal fnaFilesGoal, ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal,
			ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> dbGoal, Goal<P>... deps) {
		// The release is always read, whatever the configuration says about filling the database from it:
		// the second pass searches the genomes the update read, as DBGoal does.
		super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, true,
				Goal.append(deps, accessionMapGoal, dbGoal));
		this.accessionMapGoal = accessionMapGoal;
		this.dbGoal = dbGoal;
		readers = Collections.synchronizedList(new ArrayList<>());
	}

	@Override
	protected void doMakeThis() {
		@SuppressWarnings("unchecked")
		List<String> taxids = (List<String>) configValue(GSConfigKey.TAX_IDS);
		Database database = dbGoal.get();
		store = database.getKmerStore();
		total = taxids == null || taxids.isEmpty();
		allowed = total ? totalTaxids(database.getTaxTree()) : allowedTaxids(database.getTaxTree(), taxids);
		try {
			// First pass: the candidate pairs.
			readFastas();
			Map<String, List<PrimerPair>> candidates = new LinkedHashMap<>();
			for (String taxid : allowed.keySet()) {
				List<PrimerPair> list = new ArrayList<>();
				for (MyFastaReader reader : readers) {
					PriorityQueue<PrimerPair> heap = reader.heaps.get(taxid);
					if (heap != null) {
						list.addAll(heap);
					}
				}
				candidates.put(taxid, list);
			}
			readers.clear();

			// Second pass: where the candidates' primers occur in the genomes, to count their copies and
			// the products they would yield.
			sites = createSites();
			offTargets = createOffTargets();
			for (List<PrimerPair> list : candidates.values()) {
				for (PrimerPair pair : list) {
					sites.watch(pair);
					offTargets.watch(pair);
				}
			}
			contigTaxids = new ConcurrentHashMap<>();
			updateScope = (GSConfigKey.UpdateScope) configValue(GSConfigKey.UPDATE_SCOPE);
			selectedTaxNodes = taxNodesGoal.get().getSelected();
			excludedTaxNodes = taxNodesGoal.get().getExcluded();
			readFastas();

			int count = intConfigValue(GSConfigKey.PRIMER_COUNT);
			Map<String, List<PrimerPair>> res = new LinkedHashMap<>();
			for (String taxid : candidates.keySet()) {
				List<PrimerPair> counted = new ArrayList<>();
				long otherSites = 0;
				for (PrimerPair pair : candidates.get(taxid)) {
					PrimerPair c = countOtherGenomes(countCopies(pair, taxid));
					otherSites += c.getOtherSites();
					counted.add(c);
				}
				if (getLogger().isInfoEnabled()) {
					getLogger().info("Sites in other genomes of the candidates' primers for " + taxid + ": " + otherSites);
				}
				counted.sort(PrimerPair.BEST_FIRST);
				res.put(taxid, choose(counted, count));
				if (getLogger().isInfoEnabled()) {
					getLogger().info("Primer pairs for " + taxid + ": " + res.get(taxid).size() + " of "
							+ counted.size() + " candidates.");
				}
			}
			set(res);
		} catch (IOException e) {
			throw new RuntimeException(e);
		} finally {
			readers.clear();
			store = null;
			sites = null;
			offTargets = null;
			contigTaxids = null;
			selectedTaxNodes = null;
			excludedTaxNodes = null;
		}
	}

	/**
	 * Creates the record of the primers' sites for the second pass.
	 *
	 * @return the record
	 */
	protected PrimerSites createSites() {
		return new PrimerSites(intConfigValue(GSConfigKey.KMER_SIZE), PrimerSites.DEFAULT_MAX_PRODUCT);
	}

	/**
	 * Creates the search for the primers' sites in other genomes for the second pass.
	 *
	 * @return the search
	 */
	protected PrimerOffTargets createOffTargets() {
		return new PrimerOffTargets(intConfigValue(GSConfigKey.KMER_SIZE),
				intConfigValue(GSConfigKey.PRIMER_THREE_PRIME_ANCHOR), intConfigValue(GSConfigKey.PRIMER_MAX_MISMATCHES),
				PrimerSites.DEFAULT_MAX_PRODUCT);
	}

	/**
	 * Returns the pair with its sites in the other genomes the update read and the products they would
	 * yield, and its penalty raised: by twenty per product, a false positive of the pair, and by one per
	 * site, up to ten.
	 *
	 * @param pair the pair
	 * @return the pair with the result
	 */
	protected PrimerPair countOtherGenomes(PrimerPair pair) {
		// A contig that serves the pair's own tax id is no other genome, if a target of another one.
		String taxid = pair.getTaxid();
		int[] c = offTargets.count(pair, contig -> {
			Set<String> taxids = contigTaxids.get(contig);
			return taxids == null || !taxids.contains(taxid);
		});
		int sites = c[0] + c[1];
		return pair.withOtherGenomes(sites, c[2], c[3], 20 * c[2] + Math.min(10, sites));
	}

	/**
	 * Returns the pair with the copies of its primers and the products they would yield in the genomes of
	 * the tax id, and its penalty raised: by ten per off-target product and by a half per site of a primer
	 * beyond those of the target products.
	 *
	 * @param pair  the pair
	 * @param taxid the requested tax id the pair is for
	 * @return the pair with its counts
	 */
	protected PrimerPair countCopies(PrimerPair pair, String taxid) {
		int[] c = sites.count(pair, contig -> {
			Set<String> taxids = contigTaxids.get(contig);
			return taxids != null && taxids.contains(taxid);
		});
		int onTarget = c[2] - c[3];
		double extra = 10 * c[3] + 0.5 * (Math.max(0, c[0] - onTarget) + Math.max(0, c[1] - onTarget));
		return pair.withCopies(c[0], c[1], c[2], c[3], extra);
	}

	/**
	 * Returns, per requested tax id, the tax ids at which the database's k-mers count as specific to it:
	 * the tax id itself and, with the suffix {@code +}, every one below it in the database's tree.
	 *
	 * @param tree   the database's tax tree
	 * @param taxids the requested tax ids, possibly with the suffix {@code +}
	 * @return the tax ids, per requested tax id without the suffix
	 */
	protected Map<String, Set<String>> allowedTaxids(SmallTaxTree tree, List<String> taxids) {
		Map<String, Set<String>> res = new LinkedHashMap<>();
		for (String t : taxids) {
			boolean withDesc = t.endsWith("+");
			String taxid = withDesc ? t.substring(0, t.length() - 1) : t;
			Set<String> set = new HashSet<>();
			set.add(taxid);
			SmallTaxIdNode node = tree.getNodeByTaxId(taxid);
			if (withDesc && node != null) {
				for (SmallTaxIdNode n : tree) {
					if (tree.isAncestorOf(n, node)) {
						set.add(n.getTaxId());
					}
				}
			}
			res.put(taxid, set);
		}
		return res;
	}

	/**
	 * Returns, for {@link DB2FastqGoal#TOTAL}, the tax ids at which the database's k-mers count as
	 * specific to the project's taxa as a whole: those of the requested nodes of the database and every one
	 * below them.
	 *
	 * @param tree the database's tax tree
	 * @return the tax ids, under {@link DB2FastqGoal#TOTAL}
	 */
	protected Map<String, Set<String>> totalTaxids(SmallTaxTree tree) {
		Set<String> set = new HashSet<>();
		for (SmallTaxIdNode n : tree) {
			for (SmallTaxIdNode a = n; a != null; a = a.getParent()) {
				if (a.isRequested()) {
					set.add(n.getTaxId());
					break;
				}
			}
		}
		Map<String, Set<String>> res = new LinkedHashMap<>();
		res.put(DB2FastqGoal.TOTAL, set);
		return res;
	}

	/**
	 * Chooses the pairs from the candidates, best first, passing over a pair whose amplicon overlaps that
	 * of an already chosen one, unless there are not enough others.
	 *
	 * @param sorted the candidates, best first
	 * @param count  the number of pairs wanted
	 * @return the chosen pairs, best first
	 */
	protected List<PrimerPair> choose(List<PrimerPair> sorted, int count) {
		List<PrimerPair> chosen = new ArrayList<>();
		List<PrimerPair> passed = new ArrayList<>();
		for (PrimerPair p : sorted) {
			if (chosen.size() == count) {
				break;
			}
			boolean overlaps = false;
			for (PrimerPair q : chosen) {
				if (p.overlaps(q)) {
					overlaps = true;
					break;
				}
			}
			(overlaps ? passed : chosen).add(p);
		}
		for (int i = 0; chosen.size() < count && i < passed.size(); i++) {
			chosen.add(passed.get(i));
		}
		chosen.sort(PrimerPair.BEST_FIRST);
		return chosen;
	}

	/**
	 * Creates the rating of primers.
	 *
	 * @return the rating
	 */
	protected PrimerRating createRating() {
		return new PrimerRating();
	}

	@Override
	protected AbstractRefSeqFastaReader createFastaReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
		MyFastaReader reader = new MyFastaReader(contigsPerTaxid);
		readers.add(reader);
		return reader;
	}

	/**
	 * Reads the contigs of the requested tax ids and hands their specific k-mers to a primer pair finder.
	 */
	protected class MyFastaReader extends AbstractStoreFastaReader {
		// One finder per requested tax id, as a contig may serve several: one of a strain serves the
		// strain and the species, if both are requested.
		private final Map<String, PrimerPairFinder> finders;
		private final Map<String, PriorityQueue<PrimerPair>> heaps;
		private final int keep;
		// The requested tax ids the current contig serves, and per each the tax ids specific to it.
		private final List<PrimerPairFinder> contigFinders;
		private final List<Set<String>> contigAllowed;

		/**
		 * Creates the reader.
		 *
		 * @param contigsPerTaxid the per-taxid contig trie
		 */
		public MyFastaReader(StringLong2DigitTrie contigsPerTaxid) {
			super(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES), taxNodesGoal.get().getSelected(),
					isIncludeRefSeqFna() ? accessionMapGoal.get() : null, intConfigValue(GSConfigKey.KMER_SIZE),
					// The second pass must see every window: a site may be dusty or not sampled.
					sites == null ? intConfigValue(GSConfigKey.MAX_DUST) : -1,
					sites == null ? intConfigValue(GSConfigKey.KMER_SAMPLING) : 1,
					booleanConfigValue(GSConfigKey.ASSEMBLY_ACCESSIONS_ONLY), contigsPerTaxid,
					booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES));
			heaps = new HashMap<>();
			keep = intConfigValue(GSConfigKey.PRIMER_COUNT) * CANDIDATE_FACTOR;
			finders = new HashMap<>();
			PrimerRating rating = createRating();
			for (String taxid : allowed.keySet()) {
				finders.put(taxid, new PrimerPairFinder(intConfigValue(GSConfigKey.KMER_SIZE),
						intConfigValue(GSConfigKey.PRIMER_MIN_AMPLICON), intConfigValue(GSConfigKey.PRIMER_MAX_AMPLICON),
						doubleConfigValue(GSConfigKey.PRIMER_MAX_PENALTY), rating, this::offer));
			}
			contigFinders = new ArrayList<>();
			contigAllowed = new ArrayList<>();
		}

		// Keeps the best pairs per tax id, worst on top.
		private void offer(PrimerPair pair) {
			PriorityQueue<PrimerPair> heap = heaps.computeIfAbsent(pair.getTaxid(),
					t -> new PriorityQueue<>(PrimerPair.BEST_FIRST.reversed()));
			heap.add(pair);
			if (heap.size() > keep) {
				heap.poll();
			}
		}

		// The current contig's name, in the second pass, and whether it is of a target, so that its
		// primers' copies are counted, or of another genome the update read, which is searched for sites
		// despite mismatches.
		private String contig;
		private boolean targetContig;

		@Override
		protected void infoLine() {
			contigFinders.clear();
			contigAllowed.clear();
			if (sites != null) {
				secondPassInfoLine();
				return;
			}
			super.infoLine();
			if (includeContig && total) {
				// Every contig the reader includes is of one of the project's taxa.
				PrimerPairFinder finder = finders.get(DB2FastqGoal.TOTAL);
				finder.startContig(contigName(), DB2FastqGoal.TOTAL);
				contigFinders.add(finder);
				contigAllowed.add(allowed.get(DB2FastqGoal.TOTAL));
			} else if (includeContig) {
				// The requested tax ids the contig's node is, or lies below.
				String name = null;
				for (TaxIdNode n = node; n != null; n = n.getParent()) {
					PrimerPairFinder finder = finders.get(n.getTaxId());
					if (finder != null) {
						name = name == null ? contigName() : name;
						finder.startContig(name, n.getTaxId());
						contigFinders.add(finder);
						contigAllowed.add(allowed.get(n.getTaxId()));
					}
				}
				includeContig = !contigFinders.isEmpty();
			}
		}

		// Decides for the second pass, which reads every contig the update read, as DBGoal does.
		private void secondPassInfoLine() {
			if (ignoreMap) {
				node = mappedNode;
			} else {
				updateNodeFromInfoLine();
			}
			Set<String> served = new HashSet<>();
			for (TaxIdNode n = node; n != null; n = n.getParent()) {
				if (total ? selectedTaxNodes.contains(n) : allowed.containsKey(n.getTaxId())) {
					served.add(total ? DB2FastqGoal.TOTAL : n.getTaxId());
				}
			}
			targetContig = !served.isEmpty();
			includeContig = targetContig
					|| DBGoal.isContigInScope(updateScope, selectedTaxNodes, excludedTaxNodes, node, isRefSeqReleaseContig());
			if (includeContig) {
				contig = contigName();
				if (targetContig) {
					contigTaxids.put(contig, served);
				}
			}
		}

		// The contig's name: the first word of its header.
		private String contigName() {
			int end = 1;
			while (end < size && target[end] != ' ' && target[end] != '\n' && target[end] != '\r') {
				end++;
			}
			return new String(target, 1, end - 1, StandardCharsets.US_ASCII);
		}

		@Override
		protected boolean handleStore(long kmer) {
			if (sites != null) {
				long pos = bpsInContig - byteRingBuffer.getSize();
				if (targetContig && sites.isWatched(kmer)) {
					sites.add(kmer, contig, pos, byteRingBuffer.getKMer());
				}
				// Every contig is searched: one that is a target of one requested tax id is another
				// genome for the others. Which contigs count is decided per pair, see countOtherGenomes.
				offTargets.scan(contig, pos, byteRingBuffer.getKMer());
				return false;
			}
			String stored = store.getLong(kmer, null);
			boolean specific = false;
			if (stored != null) {
				for (int i = 0; i < contigFinders.size(); i++) {
					if (contigAllowed.get(i).contains(stored)) {
						contigFinders.get(i).add(bpsInContig - byteRingBuffer.getSize(), byteRingBuffer.getKMer());
						specific = true;
					}
				}
			}
			return specific;
		}

		@Override
		protected void endContig() {
			for (PrimerPairFinder finder : contigFinders) {
				finder.endContig();
			}
			contigFinders.clear();
			contigAllowed.clear();
			super.endContig();
		}
	}
}
