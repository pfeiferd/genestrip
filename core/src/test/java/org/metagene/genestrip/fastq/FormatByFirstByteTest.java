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
package org.metagene.genestrip.fastq;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.DefaultExecutionContext;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResourceListStream;

/**
 * Checks that the streamer of the matcher tells FASTA from FASTQ by the first byte, not by the name.
 */
public class FormatByFirstByteTest {
	@Test
	public void testWrongSuffixes() throws IOException {
		File dir = Files.createTempDirectory("format").toFile();
		// Named as fastq, but fasta; named as fasta, but fastq.
		File fastaAsFastq = new File(dir, "a.fastq");
		Files.write(fastaAsFastq.toPath(), ">c1\nACGT\nAC\n>c2\nGG\n".getBytes(StandardCharsets.US_ASCII));
		File fastqAsFasta = new File(dir, "b.fasta");
		Files.write(fastqAsFasta.toPath(), "@r1\nACGTA\n+\nIIIII\n@r2\nTT\n+\nII\n".getBytes(StandardCharsets.US_ASCII));

		assertEquals(List.of("ACGTAC", "GG"), reads(fastaAsFastq));
		assertEquals(List.of("ACGTA", "TT"), reads(fastqAsFasta));

		assertEquals(true, fastaAsFastq.delete() && fastqAsFasta.delete() && dir.delete());
	}

	private static List<String> reads(File file) throws IOException {
		List<String> result = new ArrayList<>();
		AbstractLoggingFastqStreamer streamer = new AbstractLoggingFastqStreamer(3, 1024, 0,
				new DefaultExecutionContext(null, 0, 1000), false) {
			@Override
			protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) {
				result.add(new String(readStruct.read, 0, readStruct.readSize, StandardCharsets.US_ASCII));
			}

			@Override
			protected boolean isProgressBar() {
				return false;
			}
		};
		streamer.processFastqStreams(new StreamingResourceListStream(new StreamingFileResource(file)));
		return result;
	}
}
