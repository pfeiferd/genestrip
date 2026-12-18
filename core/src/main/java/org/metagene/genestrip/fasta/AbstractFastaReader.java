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
package org.metagene.genestrip.fasta;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.PushbackInputStream;

import org.apache.commons.logging.Log;
import org.metagene.genestrip.DefaultExecutionContext;
import org.metagene.genestrip.fastq.AbstractFastqReader;
import org.metagene.genestrip.io.BufferedLineReader;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.util.GSLogFactory;

/**
 * Abstract line-based FASTA reader that reads a stream line by line and dispatches header ('&gt;')
 * lines and data (sequence) lines to overridable template methods.
 */
public abstract class AbstractFastaReader {
	private final Log logger = GSLogFactory.getLog("fastareader");
	
	private final BufferedLineReader bufferedLineReader;
	/** Buffer holding the bytes of the line currently being processed. */
	protected final byte[] target;
	/** Number of valid bytes of the current line held in {@link #target}. */
	protected int size;

	/** Number of data (sequence) lines read so far from the current input. */
	protected long dataLines;
	// Whether the current input is FASTQ.
	private boolean fastq;
	
	/**
	 * Creates a reader using a line buffer of the given size in bytes.
	 *
	 * @param bufferSize the size in bytes of the line buffer used to hold each line.
	 */
	public AbstractFastaReader(int bufferSize) {
		this.bufferedLineReader = new BufferedLineReader();
		target = new byte[bufferSize];
	}

	/**
	 * Reads the given FASTA file (transparently decompressing it as needed).
	 *
	 * @param file the FASTA file to read.
	 * @throws IOException if the file cannot be opened or read.
	 */
	public void readFasta(File file) throws IOException {
		if (logger.isDebugEnabled()) {
			logger.debug("Reading fasta file " + file);
		}
		try (InputStream inputStream = StreamProvider.getInputStreamForFile(file)) {
			readFasta(inputStream);
		}
		if (logger.isDebugEnabled()) {
			logger.debug("Closed fasta file " + file);
		}
	}
	
	/**
	 * Returns the logger used by this reader.
	 *
	 * @return the logger of this reader.
	 */
	protected Log getLogger() {
		return logger;
	}

	/**
	 * Reads FASTA or FASTQ content from the given (non-{@code null}) stream, dispatching header and
	 * data lines to the overridable template methods.
	 * <p>
	 * The content is FASTQ if it starts with {@code '@'}, which no FASTA file does. It is then parsed
	 * by an {@link AbstractFastqReader}, see {@link #createFastqReader()}, and read as one contig:
	 * {@link #startContig()} and {@link #infoLine()} come once, for the header of its first read, the
	 * sequence of every read goes to {@link #dataLine()}, in pieces that fit {@link #target}, and
	 * {@link #startRead()} comes before each read but the first, with its header, so that no k-mer spans
	 * two reads. Each header and piece ends with {@code '\n'}, as a line of a FASTA file does.
	 *
	 * @param inputStream the stream to read FASTA or FASTQ content from; must not be {@code null}.
	 * @throws IOException if the stream cannot be read.
	 */
	// value must not be null...
	public void readFasta(InputStream inputStream) throws IOException {
		dataLines = 0;
		PushbackInputStream in = new PushbackInputStream(inputStream, 1);
		int first = in.read();
		if (first >= 0) {
			in.unread(first);
		}

		fastq = first == '@';
		start();
		if (fastq) {
			createFastqReader().read(in);
		} else {
			readFastaLines(in);
		}
		done();
		if (logger.isDebugEnabled()) {
			logger.debug("Total number of data lines: " + dataLines);
		}
	}

	private void readFastaLines(InputStream inputStream) throws IOException {
		bufferedLineReader.setInputStream(inputStream);
		boolean first = true;
		for (size = bufferedLineReader.nextLine(target); size > 0; size = bufferedLineReader.nextLine(target)) {
			if (size >= target.length - 1) {
				throw new IllegalStateException("buffer is too small for data line in fasta file");
			}
			else {
				target[size] = 0;
			}
			if (target[0] == '>') {
				if (!first) {
					endContig();
				}
				first = false;
				startContig();
				infoLine();
			}
			else {
				dataLines++;
				dataLine();
			}
		}
		if (!first) {
			endContig();
		}
	}

	/**
	 * Creates the reader a FASTQ input is parsed with. It reads in the calling thread and hands its
	 * reads to this reader.
	 *
	 * @return the FASTQ reader
	 */
	protected FastqDelegate createFastqReader() {
		return new FastqDelegate();
	}

	/**
	 * Parses a FASTQ input for the enclosing reader, read by read in the calling thread, and passes the
	 * reads on as {@link AbstractFastaReader#readFasta(InputStream)} describes.
	 */
	protected class FastqDelegate extends AbstractFastqReader {
		private boolean firstRead;

		/**
		 * Creates the reader, with read buffers of the size of {@link AbstractFastaReader#target}, which
		 * grow for longer reads.
		 */
		public FastqDelegate() {
			super(1, target.length, 0, new DefaultExecutionContext(null, 0, Long.MAX_VALUE), false);
		}

		/**
		 * Reads the FASTQ input as one contig.
		 *
		 * @param inputStream the FASTQ input
		 * @throws IOException if the input cannot be read
		 */
		public void read(InputStream inputStream) throws IOException {
			firstRead = true;
			readFastq(inputStream, false);
			if (!firstRead) {
				endContig();
			}
		}

		@Override
		protected void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) throws IOException {
			setLine(readStruct.readDescriptor, 0, readStruct.readDescriptorSize);
			if (firstRead) {
				firstRead = false;
				startContig();
				infoLine();
			} else {
				startRead();
			}
			int piece = target.length - 2;
			for (int start = 0; start < readStruct.readSize; start += piece) {
				setLine(readStruct.read, start, Math.min(readStruct.readSize, start + piece));
				dataLine();
			}
			dataLines++;
		}

		// Puts array[start, end) into target as a line: with '\n' and a terminating 0, as far as it fits.
		private void setLine(byte[] array, int start, int end) {
			int len = Math.min(end - start, target.length - 2);
			System.arraycopy(array, start, target, 0, len);
			target[len] = '\n';
			size = len + 1;
			target[size] = 0;
		}
	}

	/**
	 * Returns whether the input being read is FASTQ rather than FASTA. Known from {@link #start()} on.
	 *
	 * @return whether the current input is FASTQ
	 */
	protected final boolean isFastq() {
		return fastq;
	}

	/**
	 * Called in a FASTQ file before every read but the first, with the read's header line in
	 * {@code target[0, size)}. The read belongs to the same contig as the reads before it but is a
	 * sequence of its own: no k-mer may span two reads. Does nothing by default.
	 */
	protected void startRead() {
	}

	/**
	 * Called when a new contig begins (i.e. a '&gt;' header line is encountered).
	 */
	protected void startContig() {
	}

	/**
	 * Called when the current contig ends (before the next contig or at end of input).
	 */
	protected void endContig() {
	}
	
	/**
	 * Called for a header ('&gt;') line; the line's bytes are held in {@code target[0, size)}.
	 */
	protected void infoLine() {
	}
	
	/**
	 * Handles a data (sequence) line, whose bytes are held in {@code target[0, size)}.
	 */
	protected abstract void dataLine();
	
	/**
	 * Called once after all lines of the input have been processed.
	 */
	protected void done() {};

	/**
	 * Called once before reading of the input begins.
	 */
	protected void start() {};
}