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

import java.io.File;

/**
 * Decides which <i>k</i>-mers a reader that builds a database leaves out, beside the dusty ones and
 * those of adapters. Each reader gets an instance of its own, so an implementation may keep state per
 * file without synchronizing; see {@code AdditionalFastasGoal#createStoreKMerFilter()}.
 */
public interface StoreKMerFilter {
	/**
	 * Called at the start of every file the reader reads.
	 *
	 * @param file  the file, or {@code null} if the reader was handed a stream rather than a file
	 * @param fastq whether the file is FASTQ rather than FASTA
	 */
	void startFile(File file, boolean fastq);

	/**
	 * Returns whether the reader leaves the given <i>k</i>-mer out. Asked for every <i>k</i>-mer that is
	 * sampled and neither dusty nor one of an adapter, in the order of the file.
	 *
	 * @param kmer the canonical <i>k</i>-mer
	 * @return whether it is left out
	 */
	boolean exclude(long kmer);
}
