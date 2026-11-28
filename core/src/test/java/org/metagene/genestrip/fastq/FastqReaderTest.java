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
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;
import org.metagene.genestrip.DefaultExecutionContext;
import org.metagene.genestrip.util.ByteArrayUtil;

public class FastqReaderTest {
	@Test
	public void testSingleThreadFastqReader() throws IOException {
		testSingleThreadFastqReaderProbs(true);
		testSingleThreadFastqReaderProbs(false);
	}

	protected void testSingleThreadFastqReaderProbs(boolean withProbs) throws IOException {
		int[] calls = new int[1];
		AbstractFastqReader fastqReader = new AbstractFastqReader(2, 3, 0, new DefaultExecutionContext(null, 0, 1),
				withProbs) {
			@Override
			protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) throws IOException {
				calls[0]++;
				if (calls[0] == 1) {
					assertEquals("@S", ByteArrayUtil.toString(readStruct.readDescriptor));
					String s = "GATTTGGGGTTCAAAGCAGTATCGATCAAATAGTAAATCCATTTGTTCAACTCACAGTTT";
					assertEquals(s, ByteArrayUtil.toString(readStruct.read));
					assertEquals(s.length(), readStruct.readSize);
					if (withProbs) {
						assertEquals("!''*((((***+))%%%++)(%%%%).1***-+*''))**55CCF>>>>>>CCCCCCC65",
								ByteArrayUtil.toString(readStruct.readProbs));
					} else {
						assertNull(readStruct.readProbs);
					}
					assertEquals(s.length(), readStruct.readProbsSize);
				} else if (calls[0] == 2) {
					assertEquals("@T", ByteArrayUtil.toString(readStruct.readDescriptor));
					String s = "CGAT";
					assertEquals(s, ByteArrayUtil.toString(readStruct.read));
					assertEquals(s.length(), readStruct.readSize);
					if (withProbs) {
						assertEquals("!**>", ByteArrayUtil.toString(readStruct.readProbs));
					} else {
						assertNull(readStruct.readProbs);
					}
					assertEquals(s.length(), readStruct.readProbsSize);
				}
			}
		};
		ClassLoader classLoader = getClass().getClassLoader();
		fastqReader.readFastq(classLoader.getResourceAsStream("fastq/SimpleTest.fastq"), false);
		assertEquals(2, calls[0]);
	}

	// A mapping file read as fastq (-f instead of -m) has no '+' lines: the reader must say so instead of
	// failing with an index out of bounds.
	@Test
	public void testNotAFastqFile() {
		for (boolean withProbs : new boolean[] { true, false }) {
			String text = "# comment\nzecken_barcode01 Zecken/barcode01/*.fastq.gz\nzecken_barcode02 Zecken/barcode02/*.fastq.gz\n";
			for (String input : new String[] { text, "@S\nCGAT\n" }) {
				AbstractFastqReader fastqReader = new AbstractFastqReader(2, 4096, 0,
						new DefaultExecutionContext(null, 0, 1), withProbs) {
					@Override
					protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) {
					}
				};
				IOException e = assertThrows(IOException.class, () -> fastqReader
						.readFastq(new ByteArrayInputStream(input.getBytes(StandardCharsets.UTF_8)), false));
				assertTrue(e.getMessage(), e.getMessage().contains("'+' line"));
			}
		}
	}

	// Files with Windows line ends (CRLF) must give the same reads as with LF: no '\r' in headers,
	// reads or qualities, and the same read lengths.
	@Test
	public void testCRLF() throws IOException {
		ClassLoader classLoader = getClass().getClassLoader();
		String fastq = new String(classLoader.getResourceAsStream("fastq/SimpleTest.fastq").readAllBytes(),
				StandardCharsets.UTF_8);
		String fasta = ">a\nCGAT\nTTGG\n>b\nAAC\n>c\nGGGTTTCCCAAA\n";
		for (int bufferSize : new int[] { 4, 4096 }) {
			for (boolean withProbs : new boolean[] { true, false }) {
				List<String> lf = readAll(fastq, bufferSize, withProbs, false);
				assertEquals(2, lf.size());
				assertEquals(lf, readAll(fastq.replace("\n", "\r\n"), bufferSize, withProbs, false));
			}
			List<String> lf = readAll(fasta, bufferSize, false, true);
			assertEquals(3, lf.size());
			assertEquals(lf, readAll(fasta.replace("\n", "\r\n"), bufferSize, false, true));
		}
	}

	// Without a final line end, the last line keeps all its bytes; blank lines after the last record are
	// not reads.
	@Test
	public void testInputEnd() throws IOException {
		ClassLoader classLoader = getClass().getClassLoader();
		String fastq = new String(classLoader.getResourceAsStream("fastq/SimpleTest.fastq").readAllBytes(),
				StandardCharsets.UTF_8);
		assertTrue(fastq.endsWith("\n"));
		String fasta = ">a\nCGAT\nTTGG\n>b\nAAC\n>c\nGGGTTTCCCAAA\n";
		for (String lineEnd : new String[] { "\n", "\r\n" }) {
			String fq = fastq.replace("\n", lineEnd);
			String fa = fasta.replace("\n", lineEnd);
			for (int bufferSize : new int[] { 4, 4096 }) {
				for (boolean withProbs : new boolean[] { true, false }) {
					List<String> expected = readAll(fq, bufferSize, withProbs, false);
					String cut = fq.substring(0, fq.length() - lineEnd.length());
					assertEquals(expected, readAll(cut, bufferSize, withProbs, false));
					assertEquals(expected, readAll(fq + lineEnd + lineEnd, bufferSize, withProbs, false));
				}
				List<String> expected = readAll(fa, bufferSize, false, true);
				assertEquals(expected, readAll(fa.substring(0, fa.length() - lineEnd.length()), bufferSize, false, true));
			}
		}
		// The last read fills the buffer exactly and the input ends right after it.
		assertEquals(Arrays.asList("@S|CGATCGAT|8||8"), readAll("@S\nCGATCGAT\n+\nIIIIIIII", 8, false, false));
		assertEquals(Arrays.asList("@a|CGATCGAT|8||-1"), readAll(">a\nCGATCGAT", 8, false, true));
	}

	private List<String> readAll(String input, int bufferSize, boolean withProbs, boolean fasta)
			throws IOException {
		List<String> entries = new ArrayList<>();
		AbstractFastqReader fastqReader = new AbstractFastqReader(2, bufferSize, 0,
				new DefaultExecutionContext(null, 0, 1), withProbs) {
			@Override
			protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) {
				entries.add(ByteArrayUtil.toString(readStruct.readDescriptor) + "|"
						+ ByteArrayUtil.toString(readStruct.read) + "|" + readStruct.readSize + "|"
						+ (readStruct.readProbs == null ? "" : ByteArrayUtil.toString(readStruct.readProbs)) + "|"
						+ readStruct.readProbsSize);
			}
		};
		fastqReader.readFastq(new ByteArrayInputStream(input.getBytes(StandardCharsets.UTF_8)), fasta);
		for (String entry : entries) {
			assertFalse(entry, entry.contains("\r"));
		}
		return entries;
	}

	protected String probs(String s, boolean withProbs) {
		if (withProbs) {
			return s;
		}
		StringBuilder b = new StringBuilder();
		for (int i = 0; i < s.length(); i++) {
			b.append('~');
		}
		return b.toString();
	}
}
