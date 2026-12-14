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
import java.util.Collections;
import java.util.HashSet;
import java.util.IdentityHashMap;
import org.metagene.genestrip.refseq.ReferenceGenomes;
import java.util.List;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSConfigKey.SeqType;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResource;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionFileProcessor;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.AccessionMapTrieImpl;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.AccessionTrie;
import org.metagene.genestrip.refseq.AssemblyInfo;
import it.unimi.dsi.fastutil.ints.Int2IntMap;
import it.unimi.dsi.fastutil.ints.IntIterator;
import it.unimi.dsi.fastutil.ints.IntSet;
import it.unimi.dsi.fastutil.objects.Object2IntOpenHashMap;

import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.util.ByteArrayUtil;

/**
 * Goal that builds the {@link AccessionMap}: it scans the RefSeq release catalog and maps every
 * accession range to its taxonomy node, incrementing that node's RefSeq contig count. Depends on
 * the tax tree, the selected categories and the downloaded catalog.
 *
 * @param <P> the project type
 */
public class AccessionMapGoal<P extends GSProject> extends ObjectGoal<AccessionMap, P> implements Goal.LogHeapInfo {
	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	private final RefSeqCatalogDownloadGoal catalogGoal;
	private final AssemblyMetadataGoal<P> assemblyMetaGoal;
	private final ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal;
	private final ObjectGoal<TaxNodeSelection, P> taxNodesGoal;

	/**
	 * Creates the goal, wiring the tax tree, categories and catalog download goals it reads.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param categoriesGoal goal providing the selected RefSeq categories
	 * @param taxTreeGoal goal providing the taxonomy tree
	 * @param taxNodesGoal goal providing the requested tax nodes, whose genomes are the ones a limit counts
	 * @param catalogGoal goal providing the downloaded RefSeq catalog
	 * @param assemblyMetaGoal the goal providing, for every sequence of an admitted assembly, the key
	 *            of that assembly; consulted only where {@code refseq.genomesOnly} is not off.
	 * @param deps additional goal dependencies
	 */
	@SafeVarargs
	public AccessionMapGoal(P project, GoalKey key, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
			ObjectGoal<TaxTree, P> taxTreeGoal, ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
			RefSeqCatalogDownloadGoal catalogGoal, AssemblyMetadataGoal<P> assemblyMetaGoal, Goal<P>... deps) {
		super(project, key,
				Goal.append(deps, taxTreeGoal, taxNodesGoal, categoriesGoal, catalogGoal));
		this.categoriesGoal = categoriesGoal;
		this.taxTreeGoal = taxTreeGoal;
		this.taxNodesGoal = taxNodesGoal;
		this.catalogGoal = catalogGoal;
		this.assemblyMetaGoal = assemblyMetaGoal;
	}

	@Override
	protected void doMakeThis() {
		AccessionFileProcessor processor = new AccessionFileProcessor(categoriesGoal.get(),
				(SeqType) configValue(GSConfigKey.SEQ_TYPE), (List<GSConfigKey.RefSeqStatus>) configValue(GSConfigKey.RES_SEQ_STATUS)) {
			private TaxTree taxTree = taxTreeGoal.get();
			// The map grows as entries arrive, so the catalog is read once here instead of once to
			// count the entries and once more to fill them in.
			// The selection of genomes maxGenomesPerTaxid allows, made here because here it can be made
			// once and the same way every time: one pass, one thread, a fixed order. Null while the
			// limit is not set, and then nothing of this runs. Declared before the map, which carries it
			// from its construction on, so that the map is never seen without the selection it belongs to.
			private final int maxGenomes = intConfigValue(GSConfigKey.MAX_GENOMES_PER_TAXID);
			private final Rank limitRank = (Rank) configValue(GSConfigKey.MAX_PER_TAXID_RANK);
			private final boolean assemblyOnly = booleanConfigValue(GSConfigKey.ASSEMBLY_ACCESSIONS_ONLY);
			private final GSConfigKey.GenomesOnly genomesOnly =
					(GSConfigKey.GenomesOnly) configValue(GSConfigKey.GENOMES_ONLY);
			// The filter: which genomes may enter at all. `complete' and `chromosome' admit by level;
			// which levels count is decided where the index is built, so that whatever it holds is
			// something to keep. `refOnly' keeps the marked reference assemblies and nothing else, and
			// `completeOrRef' keeps what `complete' keeps and what `refOnly' keeps.
			private final boolean completeOnly = genomesOnly == GSConfigKey.GenomesOnly.COMPLETE
					|| genomesOnly == GSConfigKey.GenomesOnly.CHROMOSOME;
			private final boolean referenceOnly = genomesOnly == GSConfigKey.GenomesOnly.REF_ONLY;
			private final boolean completeOrReference = genomesOnly == GSConfigKey.GenomesOnly.COMPLETE_OR_REF;
			// The order: which of the admitted genomes a limit lets in first. Neither filters anything, so
			// both act only where a limit is set, and `refseq.preferComplete' has nothing to order where
			// `complete' admits complete genomes only.
			private final boolean limited = maxGenomes != Integer.MAX_VALUE;
			private final boolean preferReference = limited && booleanConfigValue(GSConfigKey.PREFER_REFERENCE);
			private final boolean preferComplete = limited && booleanConfigValue(GSConfigKey.PREFER_COMPLETE)
					&& genomesOnly != GSConfigKey.GenomesOnly.COMPLETE;
			// The assembly metadata answers three different questions and is read for all of them: which
			// sequences belong to a whole assembly, which assembly a species is represented by, and how
			// many complete genomes a taxon still has to come.
			private final boolean withAssemblyInfo = completeOnly || referenceOnly || completeOrReference
					|| preferReference || preferComplete;
			// Asked for only where it is needed, which is what keeps the metadata goal from being made -
			// and so the assembly summary from being read and the catalog from being walked a second
			// time - in a build that does not want it.
			private final AccessionTrie<AssemblyInfo> completeGenomes = withAssemblyInfo ? assemblyMetaGoal.get() : null;
			// The marked reference assemblies, read once here: which taxa have one, so that a place can
			// be kept, and the genome keys of the marked drafts, whose reports are not read.
			private final ReferenceGenomes references = preferReference || referenceOnly || completeOrReference
					? readReferences() : null;
			// The limit nodes whose marked assembly has arrived. Until it has, one of their places is
			// held back; afterwards they fill like any other.
			private final Set<TaxIdNode> referenceAdmitted = preferReference ? new HashSet<>() : null;
			private final GenomeKeyTrie admittedGenomes =
					maxGenomes == Integer.MAX_VALUE ? null : new GenomeKeyTrie();
			private final AccessionMap map = new AccessionMapTrieImpl(admittedGenomes);
			private final boolean withComplete = categoriesGoal.get().contains(RefSeqCategory.COMPLETE);
			// How many genomes each limit node has taken, kept only while the selection is being made.
			// Keyed by the node rather than by its tax id: the node is in hand, its identity hash is one
			// read, and a digit trie over tax id strings would buy nothing here - the key is not a byte
			// range in a buffer, which is the one thing such a trie is for. Both of these exist only
			// where a selection is being made; without a limit nothing of it is built or asked for.
			private final Object2IntOpenHashMap<TaxIdNode> genomesPerNode =
					admittedGenomes == null ? null : new Object2IntOpenHashMap<>();
			private final Set<TaxIdNode> requested =
					admittedGenomes == null ? null : taxNodesGoal.get().getSelected();
			// For the order, built on the first admission, when the selection of requested taxa is at
			// hand: how many complete genomes each limit node still has to come, the limit nodes whose
			// reference genome is one of them, and - for a filter by level - the limit nodes whose
			// reference the filter admits at all. The complete genomes already seen are kept by
			// identity: the metadata goal makes one record per assembly, shared by all of its sequences,
			// so a genome turned away is not counted down again by its next sequence.
			private Object2IntOpenHashMap<TaxIdNode> pendingComplete;
			private Set<TaxIdNode> completeReferencePending;
			private Set<TaxIdNode> referenceInIndex;
			private final Set<AssemblyInfo> completeSeen =
					preferComplete ? Collections.newSetFromMap(new IdentityHashMap<>()) : null;

			/**
			 * Reads the marked reference assemblies off the assembly summary, which is where the
			 * metadata goal takes its own index from. Read here rather than carried by that goal: it
			 * is one scan of a file already on disk, and the goal's result is an accession trie whose
			 * shape has nothing to say about which assembly a species is represented by.
			 */
			private ReferenceGenomes readReferences() {
				// The summary of the installed release, which the metadata goal has fetched: every
				// setting that reads the references reads the assembly metadata too.
				File summary = assemblyMetaGoal.getSummaryFile();
				try {
					ReferenceGenomes result = new ReferenceGenomes(summary);
					if (getLogger().isInfoEnabled()) {
						getLogger().info("Reference genomes: " + result.taxonCount() + " taxa marked, "
								+ result.draftCount() + " of them by a draft assembly.");
					}
					return result;
				} catch (IOException e) {
					throw new RuntimeException("Cannot read " + summary + ", which "
							+ GSConfigKey.GENOMES_ONLY.getName() + "=" + genomesOnly.getName() + " needs.", e);
				}
			}

			@Override
			public void processCatalog(StreamingResource catalogFile) {
				super.processCatalog(catalogFile);
				if (admittedGenomes != null) {
					// The selection is complete here and read from here on, by every pass and every
					// reader thread; closing it turns a later addition into a failure instead of a race.
					admittedGenomes.freeze();
				}
				map.optimize();
				set(map);
			}

			@Override
			protected void handleEntry(byte[] target, int taxIdEnd, int accessionStart, int accessionEnd) {
				// The sequences of a draft are kept out of the map rather than filtered at lookup, so that
				// the fill, the genome cap and the reported contig counts all speak about the same ones.
				// What counts as finished is not guessed from the accession: the metadata goal has matched
				// the catalog's sequences against NCBI's assembly summary and says which belong to an
				// assembly that summary calls complete. RNA accessions pass unchanged, as they do for
				// refseq.assemblyAccessionsOnly: the filter is about assemblies and must not be able to
				// empty a database of transcripts.
				if (completeOnly && isGenomicAccession(target, accessionStart)
						&& assemblyOf(target, accessionStart, accessionEnd) == null) {
					return;
				}
				if (referenceOnly && isGenomicAccession(target, accessionStart) && !isReference(target,
						accessionStart, accessionEnd, assemblyOf(target, accessionStart, accessionEnd))) {
					return;
				}
				if (completeOrReference && isGenomicAccession(target, accessionStart)) {
					AssemblyInfo info = assemblyOf(target, accessionStart, accessionEnd);
					if (!isCompleteOrReference(info,
							references.isReferenceDraft(target, accessionStart, accessionEnd))) {
						return;
					}
				}
				TaxIdNode node = taxTree.getNodeByTaxId(target, 0, taxIdEnd);
				if (node != null) {
					map.put(target, accessionStart, accessionEnd, node);
					node.incRefSeqContigs();
					// The release files of `complete' mix all categories, so whether a contig there has
					// one genome per taxon is read off the catalog: the directories column follows the
					// accession and names the category proper.
					if (withComplete && !node.isOneGenomePerTaxon()) {
						int dirsEnd = ByteArrayUtil.indexOf(target, accessionEnd + 1, target.length, '\t');
						if (RefSeqCategory.isOneGenomePerTaxonRow(target, accessionEnd + 1,
								dirsEnd < 0 ? target.length : dirsEnd)) {
							node.markOneGenomePerTaxon();
						}
					}
					if (admittedGenomes != null) {
						admit(target, accessionStart, accessionEnd, node);
					}
				}
			}

			/**
			 * Takes the genome of this accession into the selection if its taxon still has room.
			 * <p>
			 * A genome counts once however many accessions it arrives in, which is what the set is for -
			 * the contigs of one assembly need not be contiguous in the catalog for that to hold. Only
			 * the requested taxa are counted: a taxon whose contigs the fill never stores must not take
			 * places from one whose contigs it does. And the limit node is the ancestor at
			 * {@code maxPerTaxidRank}, or the node itself where the lineage has none.
			 * <p>
			 * Called only where a selection is being made; the caller checks.
			 */
			private void admit(byte[] target, int accessionStart, int accessionEnd, TaxIdNode node) {
				if (!countsAsGenome(target, accessionStart)
						|| !(requested.isEmpty() || requested.contains(node))
						|| isAlreadyAdmitted(target, accessionStart, accessionEnd)) {
					return;
				}
				TaxIdNode limitNode = limitNodeOf(node);
				// Counted by assembly where one is known. The genome key groups the contigs of a
				// shotgun project but leaves the chromosome and each plasmid of a finished genome
				// standing for themselves, so a limit counted on it would admit a quarter of what it
				// was asked for wherever finished genomes carry plasmids.
				AssemblyInfo info = withAssemblyInfo ? assemblyOf(target, accessionStart, accessionEnd) : null;
				if ((preferReference || preferComplete) && pendingComplete == null) {
					initOrder();
				}
				boolean marked = preferReference && isReference(target, accessionStart, accessionEnd, info);
				boolean complete = preferComplete && info != null && info.isComplete();
				if (complete && completeSeen.add(info)) {
					pendingComplete.addTo(limitNode, -1);
				}
				boolean referencePending = preferReference && !referenceAdmitted.contains(limitNode)
						&& hasAdmittedReference(limitNode);
				int room = roomFor(maxGenomes, marked, complete, referencePending,
						preferComplete && completeReferencePending.contains(limitNode),
						preferComplete ? pendingComplete.getInt(limitNode) : 0);
				if (genomesPerNode.getInt(limitNode) < room) {
					byte[] key = info == null ? null : info.getKey();
					if (key != null) {
						admittedGenomes.admitKey(key, 0, key.length);
					} else {
						admittedGenomes.admit(target, accessionStart, accessionEnd);
					}
					genomesPerNode.addTo(limitNode, 1);
					if (marked) {
						referenceAdmitted.add(limitNode);
					}
				}
			}

			/**
			 * Whether this limit node has a reference genome the filter admits, which is what a place is
			 * kept for. Under a filter by level only a reference at an admitted level qualifies, which is
			 * one the assembly metadata files; a place kept for any other would stay empty for good. Every
			 * other filter admits every reference.
			 */
			private boolean hasAdmittedReference(TaxIdNode limitNode) {
				return completeOnly ? referenceInIndex.contains(limitNode)
						: references.hasReference(limitNode.getTaxId());
			}

			/**
			 * Counts, per limit node, the complete genomes and the references the metadata goal has
			 * recognised, over the requested taxa only - the same taxa {@link #admit} counts genomes for.
			 */
			private void initOrder() {
				pendingComplete = new Object2IntOpenHashMap<>();
				completeReferencePending = new HashSet<>();
				referenceInIndex = new HashSet<>();
				IntSet completeReferences = assemblyMetaGoal.getTaxIdsWithCompleteReference();
				long total = 0;
				for (Int2IntMap.Entry e : assemblyMetaGoal.getCompleteAssembliesPerTaxId().int2IntEntrySet()) {
					TaxIdNode limitNode = requestedLimitNode(e.getIntKey());
					if (limitNode != null) {
						pendingComplete.addTo(limitNode, e.getIntValue());
						total += e.getIntValue();
						if (completeReferences.contains(e.getIntKey())) {
							completeReferencePending.add(limitNode);
						}
					}
				}
				for (IntIterator it = assemblyMetaGoal.getTaxIdsWithReference().iterator(); it.hasNext();) {
					TaxIdNode limitNode = requestedLimitNode(it.nextInt());
					if (limitNode != null) {
						referenceInIndex.add(limitNode);
					}
				}
				if (preferComplete && getLogger().isInfoEnabled()) {
					getLogger().info("Complete genomes given precedence: " + total + " in "
							+ pendingComplete.size() + " taxa.");
				}
			}

			/** The limit node of a catalog tax id, or null where the taxon is unknown or not requested. */
			private TaxIdNode requestedLimitNode(int taxId) {
				TaxIdNode node = taxTree.getNodeByTaxId(Integer.toString(taxId));
				return node != null && (requested.isEmpty() || requested.contains(node)) ? limitNodeOf(node) : null;
			}

			/**
			 * Whether this accession's genome is the assembly its taxon is represented by. A finished
			 * one is known from the assembly metadata, which its report has tied to its sequences; a draft
			 * is not filed there and is recognised by the WGS prefix its contigs carry.
			 */
			private boolean isReference(byte[] target, int accessionStart, int accessionEnd, AssemblyInfo info) {
				return (info != null && info.isReference())
						|| references.isReferenceDraft(target, accessionStart, accessionEnd);
			}

			/**
			 * Returns whether this accession is one of a genome, applying the same filter the map's
			 * lookups apply - a limit counted over accessions the fill never resolves would be counted
			 * against the wrong denominator.
			 */
			/**
			 * Whether this accession's genome - its assembly where one is known - is already in. Asked
			 * with the same key the admission uses, or a genome counted by assembly there and by
			 * accession here would be taken in once per replicon.
			 */
			private boolean isAlreadyAdmitted(byte[] target, int accessionStart, int accessionEnd) {
				AssemblyInfo info = withAssemblyInfo ? assemblyOf(target, accessionStart, accessionEnd) : null;
				byte[] key = info == null ? null : info.getKey();
				return key != null ? admittedGenomes.isAdmittedKey(key, 0, key.length)
						: admittedGenomes.isAdmitted(target, accessionStart, accessionEnd);
			}

			/**
			 * Returns the key of the assembly this accession belongs to, or null where it belongs to none
			 * the summary calls complete. Null is also the answer while the filter is off, which no caller
			 * asks for.
			 */
			private AssemblyInfo assemblyOf(byte[] target, int accessionStart, int accessionEnd) {
				int keyEnd = accessionStart
						+ GenomeKeyTrie.genomeKeyLength(target, accessionStart, accessionEnd);
				return completeGenomes.get(target, accessionStart, keyEnd);
			}

			/**
			 * Whether this accession is one a genome assembly is made of, which is what a limit over
			 * genomes counts. Only the assembly kinds do -- {@code AC_}, {@code NC_} and {@code NZ_} --
			 * and that does not depend on {@code refseq.assemblyAccessionsOnly}: that setting decides
			 * whether a region record enters the database at all, not whether it may take a genome's
			 * place. The two were tied together here, and an {@code NG_} region -- a capsule locus, a
			 * resistance gene, a few kilobases of a genome and never an assembly of one -- then used a
			 * place like a chromosome. It cost the pneumococcus of the paper's `strepto' twelve of its
			 * fifty, against 9,263 assemblies on offer.
			 * <p>
			 * The genome key of {@link GenomeKeyTrie} cannot tell them apart and is not meant to: it
			 * groups the contigs of one shotgun project, and a region record is no more a contig than
			 * a chromosome is.
			 */
			private boolean countsAsGenome(byte[] target, int accessionStart) {
				return isAssemblyAccession(target, accessionStart);
			}

			/** The node a limit is counted at: the ancestor at {@code maxPerTaxidRank}, or the node. */
			private TaxIdNode limitNodeOf(TaxIdNode node) {
				if (limitRank != null) {
					for (TaxIdNode n = node; n != null; n = n.getParent()) {
						if (limitRank.equals(n.getRank())) {
							return n;
						}
					}
				}
				return node;
			}

			@Override
			protected boolean isProgressBar() {
				return booleanConfigValue(GSConfigKey.PROGRESS_BAR);
			}

			protected String getProgressBarTaskName() {
				return getKey().getName();
			}
		};
		processor.processCatalog(new StreamingFileResource(catalogGoal.getCatalogFile()));
	}

	/**
	 * Whether {@code refseq.genomesOnly=completeOrRef} keeps a genomic sequence: where it belongs to a
	 * complete assembly, or to the assembly NCBI marks as a reference genome, whatever its level. The
	 * assembly metadata of that setting also files chromosome-level assemblies, so that a reference at
	 * that level is found; a chromosome-level assembly that is not the reference is told apart here by
	 * its level and stays out.
	 *
	 * @param info           the assembly the sequence belongs to according to the assembly metadata, or
	 *                       {@code null} where it belongs to none filed there
	 * @param referenceDraft whether the sequence belongs to a draft marked as reference genome, which
	 *                       the index cannot name
	 * @return whether the sequence is kept
	 */
	static boolean isCompleteOrReference(AssemblyInfo info, boolean referenceDraft) {
		return (info != null && (info.isComplete() || info.isReference())) || referenceDraft;
	}

	/**
	 * How many genomes a limit node may hold before the genome in hand is turned away, which is how
	 * {@code refseq.preferReference} and {@code refseq.preferComplete} order what
	 * {@code maxGenomesPerTaxid} lets in: first the reference genome, then the complete genomes, then
	 * the rest.
	 * <p>
	 * The reference genome is turned away only by a full limit. A complete genome leaves one place for
	 * a reference still to come. Any other genome leaves a place for each complete genome still to
	 * come, and one for a reference still to come unless that reference is one of those complete
	 * genomes already. A place is held for a genome that is expected and does not arrive after all,
	 * which leaves it empty: the price of holding the limit exactly rather than exceeding it.
	 *
	 * @param maxGenomes                 the limit
	 * @param marked                     whether the genome in hand is the reference genome, and its
	 *                                   place is kept
	 * @param complete                   whether the genome in hand is complete and complete genomes go
	 *                                   first
	 * @param referencePending           whether a place is kept for a reference genome that has not
	 *                                   arrived yet
	 * @param referencePendingIsComplete whether that reference is one of the complete genomes still
	 *                                   to come, so that its place is counted among theirs
	 * @param completePending            how many complete genomes are still to come, where they go
	 *                                   first, else 0
	 * @return how many genomes the limit node may hold
	 */
	static int roomFor(int maxGenomes, boolean marked, boolean complete, boolean referencePending,
			boolean referencePendingIsComplete, int completePending) {
		if (marked) {
			return maxGenomes;
		}
		if (complete) {
			return referencePending ? maxGenomes - 1 : maxGenomes;
		}
		int room = maxGenomes - completePending;
		if (referencePending && !referencePendingIsComplete) {
			room--;
		}
		return room;
	}
}
