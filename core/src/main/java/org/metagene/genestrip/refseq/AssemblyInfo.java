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
package org.metagene.genestrip.refseq;

import java.util.Collections;
import java.util.EnumSet;
import java.util.Set;

import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;

/**
 * What is known about the assembly a sequence belongs to.
 * <p>
 * Two things are kept and they answer different questions. The key is the one every sequence of an
 * assembly is filed under, so that a chromosome and its plasmids count as one genome rather than as
 * three. The level says how finished that assembly is, which decides whether the genome may carry a
 * topology: a tree inferred from genomes that are short by an unknown amount has the shortness in it,
 * whereas one inferred from complete genomes and then extended by placing the rest does not.
 * <p>
 * The level is carried here rather than consumed and discarded because filtering and annotating are
 * different uses. A build that restricts itself to finished genomes needs only to know whether an
 * assembly was admitted; a build that keeps everything and wants to know which of its genomes are
 * complete needs the answer itself, and the same pass produces both.
 */
public class AssemblyInfo {
	/**
	 * Complete and chromosome-level assemblies, the levels {@code genbank.fastaQualities} admits by
	 * default.
	 * <p>
	 * A complete assembly is gapless by definition - of the summary's seventy-three thousand of them,
	 * not one has a {@code genome_size} differing from its {@code genome_size_ungapped}. A
	 * chromosome-level assembly falls about one per cent short of the complete genomes of its own
	 * species, which is little enough to admit it. That one per cent is not what the two size columns
	 * say: their ratio counts only the gaps the assembler declared, a median of 0.02 per cent against
	 * the 1.18 per cent the same-species comparison implies, so the columns are not a completeness and
	 * are not used as one here. A scaffold or contig assembly does not represent what it is missing at
	 * all, which is why those are left out.
	 */
	public static final Set<AssemblyQuality> COMPLETE_OR_CHROMOSOME = Collections.unmodifiableSet(EnumSet.of(
			AssemblyQuality.COMPLETE_LATEST, AssemblyQuality.COMPLETE, AssemblyQuality.CHROMOSOME_LATEST,
			AssemblyQuality.CHROMOSOME));

	/** Complete assemblies only, which are gapless by definition. */
	public static final Set<AssemblyQuality> COMPLETE_ONLY = Collections
			.unmodifiableSet(EnumSet.of(AssemblyQuality.COMPLETE_LATEST, AssemblyQuality.COMPLETE));

	/** Chromosome-level assemblies, which usually carry gaps of about one per cent of the genome. */
	public static final Set<AssemblyQuality> CHROMOSOME_LEVEL = Collections
			.unmodifiableSet(EnumSet.of(AssemblyQuality.CHROMOSOME_LATEST, AssemblyQuality.CHROMOSOME));


	private final byte[] key;

	private final AssemblyQuality level;

	private final boolean reference;

	/**
	 * Creates the record.
	 *
	 * @param key the genome key every sequence of the assembly is filed under
	 * @param level the assembly level the summary records
	 * @param reference whether the summary marks the assembly as its species' reference genome
	 */
	public AssemblyInfo(byte[] key, AssemblyQuality level, boolean reference) {
		this.key = key;
		this.level = level;
		this.reference = reference;
	}

	/**
	 * Returns the genome key shared by every sequence of this assembly.
	 *
	 * @return the assembly's genome key
	 */
	public byte[] getKey() {
		return key;
	}

	/**
	 * Returns the assembly level as the summary records it.
	 *
	 * @return the assembly level
	 */
	public AssemblyQuality getLevel() {
		return level;
	}

	/**
	 * Returns whether the assembly is complete, i.e. every replicon closed end to end. This is the
	 * question a backbone asks: a complete assembly holds the whole of its organism's genome, so its
	 * distances are not inflated by anything missing and it may be used to infer a topology.
	 *
	 * @return whether the assembly is complete
	 */
	public boolean isComplete() {
		return COMPLETE_ONLY.contains(level);
	}

	/**
	 * Returns whether the assembly is chromosome-level rather than complete.
	 * <p>
	 * Such an assembly falls about one per cent short of the complete genomes of its own species. That
	 * per cent is not recorded anywhere: the summary's two size columns count only the gaps the
	 * assembler declared, whose median is a fiftieth of the shortfall a same-species comparison
	 * implies. So this is a category and not a measurement, and the shortfall it stands for should be
	 * displayed rather than corrected for.
	 *
	 * @return whether the assembly is chromosome-level
	 */
	public boolean isChromosome() {
		return CHROMOSOME_LEVEL.contains(level);
	}

	/**
	 * Returns whether the summary marks this assembly as its species' reference genome -- NCBI's own
	 * choice of the assembly to use for the species.
	 * <p>
	 * It is a curatorial mark and not a quality one, and the two should not be confused: fewer than
	 * three reference genomes in ten are complete, and a species may well have a complete assembly
	 * that is not the one marked. What it is good for is choosing among assemblies that have already
	 * passed a level test -- which is what {@code refseq.preferReference} does with it.
	 *
	 * @return whether the assembly is marked as a reference genome
	 */
	public boolean isReference() {
		return reference;
	}
}
