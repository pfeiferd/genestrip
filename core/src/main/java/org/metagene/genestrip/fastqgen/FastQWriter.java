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
package org.metagene.genestrip.fastqgen;

import java.io.IOException;
import java.io.OutputStream;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;

import org.apache.commons.logging.Log;
import org.metagene.genestrip.util.GSLogFactory;

/**
 * Writes reads to an output stream in FASTQ format, generating a descriptor line (with an id and
 * optional tax id) and a placeholder quality line ('~') for each read.
 * <p>
 * The reads are assembled as bytes in a buffer of the writer's own, which goes to the stream in large
 * blocks. Printing them character by character through a {@link java.io.PrintStream}, as was done
 * before, cost a lock and a charset encoding per character, which dominated the writing of databases
 * with billions of <i>k</i>-mers. {@link #done()} must be called to write out what is left in the
 * buffer.
 */
public class FastQWriter {
	private static final int BUFFER_SIZE = 1 << 16;

	private final Log logger = GSLogFactory.getLog("fastqwriter");

	private final byte[] id;
	private final OutputStream out;
	private byte[] buffer;
	private int pos;
	private long added;

	// The last tax id seen and its bytes, as consecutive reads mostly share the tax id.
	private String lastTaxid;
	private byte[] lastTaxidBytes;

	/**
	 * Creates a writer that emits reads with the given id prefix to the given output stream.
	 *
	 * @param id  the id prefix used in each read's descriptor line
	 * @param out the output stream to write the FASTQ data to
	 */
	public FastQWriter(String id, OutputStream out) {
		this.id = id.getBytes(StandardCharsets.UTF_8);
		this.out = out;
		buffer = new byte[BUFFER_SIZE];
	}

	/**
	 * Returns the number of reads added so far.
	 *
	 * @return the number of reads added
	 */
	public long getAdded() {
		return added;
	}

	/**
	 * Returns the logger used by this writer.
	 *
	 * @return the logger
	 */
	protected Log getLogger() {
		return logger;
	}

	/**
	 * Writes one read consisting of the given base bytes, tagged with the given (optional) tax id.
	 *
	 * @param taxid the tax id to tag the read with, or {@code null} for none
	 * @param data  the read's base bytes
	 * @throws UncheckedIOException if writing to the stream fails
	 */
	public void addRead(String taxid, byte[] data) {
		addRead(taxid, data, null);
	}

	/**
	 * Writes one read consisting of the given base bytes, tagged with the given (optional) tax id, with a
	 * description after the read's name.
	 *
	 * @param taxid       the tax id to tag the read with, or {@code null} for none
	 * @param data        the read's base bytes
	 * @param description what follows the read's name after a blank, or {@code null} for nothing
	 * @throws UncheckedIOException if writing to the stream fails
	 */
	public void addRead(String taxid, byte[] data, String description) {
		added++;
		printBeforeRead(taxid, description);
		ensure(data.length + 1);
		System.arraycopy(data, 0, buffer, pos, data.length);
		pos += data.length;
		buffer[pos++] = '\n';
		printAfterRead(data.length);
	}

	/**
	 * Finishes writing: writes out what is left in the buffer, flushes the stream and logs the total
	 * number of reads added. The stream is not closed.
	 *
	 * @throws IOException if writing to the stream fails
	 */
	public void done() throws IOException {
		out.write(buffer, 0, pos);
		pos = 0;
		out.flush();
		if (getLogger().isDebugEnabled()) {
			logger.debug("Total added reads: " + added);
		}
	}

	/**
	 * Resets the added-read counter to begin a new run.
	 */
	public void start() {
		added = 0;
	}

	/**
	 * Writes a read's descriptor line: the id, the optional tax id and the running read number.
	 *
	 * @param taxid the tax id to include, or {@code null} to omit it
	 */
	protected void printBeforeRead(String taxid) {
		printBeforeRead(taxid, null);
	}

	/**
	 * Writes a read's descriptor line: the id, the optional tax id, the running read number and, after a
	 * blank, the optional description.
	 *
	 * @param taxid       the tax id to include, or {@code null} to omit it
	 * @param description the description, or {@code null} to omit it
	 */
	protected void printBeforeRead(String taxid, String description) {
		byte[] taxidBytes = null;
		if (taxid != null) {
			if (!taxid.equals(lastTaxid)) {
				lastTaxid = taxid;
				lastTaxidBytes = taxid.getBytes(StandardCharsets.UTF_8);
			}
			taxidBytes = lastTaxidBytes;
		}
		// id, ':' taxid, ':' and at most 20 characters of the read number, '\n'.
		ensure(id.length + (taxidBytes == null ? 0 : taxidBytes.length + 1) + 22);
		System.arraycopy(id, 0, buffer, pos, id.length);
		pos += id.length;
		if (taxidBytes != null) {
			buffer[pos++] = ':';
			System.arraycopy(taxidBytes, 0, buffer, pos, taxidBytes.length);
			pos += taxidBytes.length;
		}
		buffer[pos++] = ':';
		putLong(added);
		if (description != null) {
			byte[] descriptionBytes = description.getBytes(StandardCharsets.UTF_8);
			ensure(descriptionBytes.length + 2);
			buffer[pos++] = ' ';
			System.arraycopy(descriptionBytes, 0, buffer, pos, descriptionBytes.length);
			pos += descriptionBytes.length;
		}
		buffer[pos++] = '\n';
	}

	/**
	 * Writes a read's separator ('+') line and a placeholder quality line of '~' of the given length.
	 *
	 * @param readLength the length of the read (number of quality characters to write)
	 */
	protected void printAfterRead(int readLength) {
		ensure(readLength + 3);
		buffer[pos++] = '+';
		buffer[pos++] = '\n';
		for (int i = 0; i < readLength; i++) {
			buffer[pos++] = '~';
		}
		buffer[pos++] = '\n';
	}

	// Writes the decimal digits of a non-negative number; the caller has ensured room for 20.
	private void putLong(long value) {
		if (value == 0) {
			buffer[pos++] = '0';
			return;
		}
		int start = pos;
		while (value > 0) {
			buffer[pos++] = (byte) ('0' + (int) (value % 10));
			value /= 10;
		}
		for (int i = start, j = pos - 1; i < j; i++, j--) {
			byte b = buffer[i];
			buffer[i] = buffer[j];
			buffer[j] = b;
		}
	}

	// Makes room for n more bytes: writes the buffer out if they do not fit, or grows it for a read
	// longer than the buffer.
	private void ensure(int n) {
		if (pos + n > buffer.length) {
			try {
				out.write(buffer, 0, pos);
			} catch (IOException e) {
				throw new UncheckedIOException(e);
			}
			pos = 0;
			if (n > buffer.length) {
				buffer = new byte[n];
			}
		}
	}
}
