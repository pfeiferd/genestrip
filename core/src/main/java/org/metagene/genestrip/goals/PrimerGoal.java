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
import java.io.OutputStream;
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.fastqgen.FastQWriter;
import org.metagene.genestrip.fastqgen.KMerFastqGenerator;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.primer.PrimerPair;
import org.metagene.genestrip.primer.PrimerRating;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Writes PCR primer pairs: like {@link DB2FastqGoal}, with the same choice of tax ids and one fastq file
 * per tax id, but instead of all <i>k</i>-mers the {@code primerCount} best primer pairs that
 * {@link org.metagene.genestrip.goals.refseq.PrimerPairsGoal} found, each as two reads, forward and
 * reverse.
 *
 * @param <P> the project type
 */
public class PrimerGoal<P extends GSProject> extends DB2FastqGoal<P> {
	private final ObjectGoal<Map<String, List<PrimerPair>>, P> pairsGoal;

	/**
	 * Creates the goal.
	 *
	 * @param project      the project
	 * @param key          the key under which this goal is registered
	 * @param taxNodesGoal the goal supplying the set of taxonomy nodes
	 * @param storeGoal    the goal supplying the database
	 * @param pairsGoal    the goal supplying the primer pairs per tax id
	 * @param deps         further goals this goal depends on
	 */
	@SafeVarargs
	public PrimerGoal(P project, GoalKey key, ObjectGoal<Set<SmallTaxIdNode>, P> taxNodesGoal,
			ObjectGoal<Database, P> storeGoal, ObjectGoal<Map<String, List<PrimerPair>>, P> pairsGoal,
			Goal<P>... deps) {
		super(project, key, taxNodesGoal, storeGoal, Goal.append(deps, pairsGoal));
		this.pairsGoal = pairsGoal;
	}

	/**
	 * Returns the output file for the tax id, which is never compressed, whatever
	 * {@code gzipFastqOutput} says: it holds a few primers only, meant to be read.
	 *
	 * @param taxid the tax id the file is for
	 * @return the output file
	 */
	@Override
	protected File getOutputFile(String taxid) {
		return getProject().getOutputFile(getKey().getName(), taxid, null, GSFileType.FASTQ_RES, false);
	}

	@Override
	protected void makeFile(File file) throws IOException {
		List<PrimerPair> pairs = pairsGoal.get().get(getTaxid(file));
		try (OutputStream out = StreamProvider.getOutputStreamForFile(file)) {
			FastQWriter writer = new FastQWriter(KMerFastqGenerator.GENESTRIP_ID + ":" + getProject().getName() + ":",
					out);
			writer.start();
			PrimerRating rating = createRating();
			int no = 0;
			for (PrimerPair pair : pairs == null ? Collections.<PrimerPair>emptyList() : pairs) {
				no++;
				writer.addRead(pair.getTaxid(), pair.getForward(), describe(pair, no, true, rating));
				writer.addRead(pair.getTaxid(), pair.getReverse(), describe(pair, no, false, rating));
			}
			writer.done();
		}
	}

	/**
	 * Creates the rating used for the GC content written with each primer.
	 *
	 * @return the rating
	 */
	protected PrimerRating createRating() {
		return new PrimerRating();
	}

	/**
	 * Returns what is written after a primer's name.
	 *
	 * @param pair    the pair
	 * @param no      the pair's number in the file, from 1
	 * @param forward whether the forward primer is described, else the reverse one
	 * @param rating  the rating
	 * @return the description
	 */
	protected String describe(PrimerPair pair, int no, boolean forward, PrimerRating rating) {
		return String.format(Locale.ROOT,
				"pair=%d primer=%s pairpenalty=%.2f penalty=%.2f gc=%.1f tm=%.1f amplicon=%d contig=%s pos=%d copies=%d products=%d offtarget=%d othersites=%d otherproducts=%d othermismatches=%d",
				no,
				forward ? "forward" : "reverse", pair.getPenalty(),
				forward ? pair.getForwardPenalty() : pair.getReversePenalty(),
				100 * rating.gcContent(forward ? pair.getForward() : pair.getReverse()),
				forward ? pair.getForwardTm() : pair.getReverseTm(), pair.getAmplicon(), pair.getContig(),
				forward ? pair.getForwardPos() : pair.getReversePos(),
				forward ? pair.getForwardCopies() : pair.getReverseCopies(), pair.getProducts(),
				pair.getOffTargetProducts(), pair.getOtherSites(), pair.getOtherProducts(),
				pair.getOtherMinMismatches());
	}
}
