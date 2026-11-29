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
package org.metagene.genestrip.gdist.store;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.io.OutputStream;
import java.net.URI;
import java.nio.file.FileSystem;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/**
 * Reads and writes the positions of gdist as the entry {@link #ENTRY} of a database file. The other
 * entries stay as they are, so the database keeps its MD5 and loads as before; Genestrip skips entries
 * it does not know.
 * <p>
 * A database file is large, its entry {@code db.ser} tens of gigabytes for big databases. Reading goes
 * through {@link ZipFile}, which finds an entry by the zip's central directory instead of inflating
 * every entry before it. Writing goes through the zip file system of the JDK, which copies the entries
 * it leaves alone as they are, compressed, instead of inflating and deflating them again, and keeps the
 * new entry in a temporary file rather than in memory.
 */
public final class GDistDBFile {
    /** The name of the entry holding the positions. */
    public static final String ENTRY = "gdist.ser";

    private GDistDBFile() {
    }

    /**
     * Returns whether the database file holds positions.
     *
     * @param dbFile the database file
     * @return whether it has the entry {@link #ENTRY}
     * @throws IOException if the file cannot be read
     */
    public static boolean hasPositions(File dbFile) throws IOException {
        if (!dbFile.exists()) {
            return false;
        }
        try (ZipFile zip = new ZipFile(dbFile)) {
            return zip.getEntry(ENTRY) != null;
        }
    }

    /**
     * Reads the positions from the database file.
     *
     * @param dbFile the database file
     * @return the positions, or {@code null} if the file holds none
     * @throws IOException if the file cannot be read
     */
    public static GDistPositions read(File dbFile) throws IOException {
        try (ZipFile zip = new ZipFile(dbFile)) {
            ZipEntry entry = zip.getEntry(ENTRY);
            if (entry == null) {
                return null;
            }
            try (InputStream in = new BufferedInputStream(zip.getInputStream(entry), 1 << 16)) {
                return (GDistPositions) new ObjectInputStream(in).readObject();
            } catch (ClassNotFoundException e) {
                throw new IOException(e);
            }
        }
    }

    /**
     * Writes the positions into the database file, replacing earlier ones. The zip file system writes
     * the new file next to the old one and only then moves it over it, so a failure leaves the old file
     * intact.
     *
     * @param dbFile    the database file
     * @param positions the positions, or {@code null} to remove them
     * @throws IOException if the file cannot be read or written
     */
    public static void write(File dbFile, GDistPositions positions) throws IOException {
        Map<String, Object> env = new HashMap<>();
        // The positions take a byte per stored k-mer: not to be held in memory a second time.
        env.put("useTempFile", Boolean.TRUE);
        URI uri = URI.create("jar:" + dbFile.toURI());
        try (FileSystem zip = FileSystems.newFileSystem(uri, env)) {
            Path entry = zip.getPath(ENTRY);
            Files.deleteIfExists(entry);
            if (positions != null) {
                try (OutputStream out = new BufferedOutputStream(Files.newOutputStream(entry), 1 << 16);
                     ObjectOutputStream oos = new ObjectOutputStream(out)) {
                    oos.writeObject(positions);
                }
            }
        }
    }
}
