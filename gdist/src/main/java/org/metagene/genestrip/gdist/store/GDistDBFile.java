/*
 * Software: genestrip, module gdist
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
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
 * Reads and writes what gdist adds to a database file: the positions as the entry {@link #ENTRY}, the
 * k-mers per part of every node the distribution is measured at as {@link #PARTS_ENTRY}, the node each
 * of those took its genome from as {@link #SOURCES_ENTRY}, and the rows of the topic model as
 * {@link #ROWS_ENTRY}. The other entries stay as they are, so the database keeps its MD5 and loads as
 * before; Genestrip skips entries it does not know.
 * <p>
 * A database file is large, its entry {@code db.ser} tens of gigabytes for big databases. Reading goes
 * through {@link ZipFile}, which finds an entry by the zip's central directory instead of inflating
 * every entry before it. Writing goes through the zip file system of the JDK, which copies the entries
 * it leaves alone as they are, compressed, instead of inflating and deflating them again, and keeps the
 * new entries in a temporary file rather than in memory.
 */
public final class GDistDBFile {
    /** The name of the entry holding the positions. */
    public static final String ENTRY = "gdist.ser";
    /** The name of the entry holding the k-mers per part of every node the distribution is measured at. */
    public static final String PARTS_ENTRY = "gdist-parts.ser";
    /** The name of the entry holding, per node the distribution is measured at, the node its genome is from. */
    public static final String SOURCES_ENTRY = "gdist-sources.ser";
    /** The name of the entry holding the rows of the topic model. */
    public static final String ROWS_ENTRY = "gdist-rows.ser";
    /**
     * The name of the entry holding, for the rows read from FASTQ files, the distinct k-mers on their path,
     * aligned with the rows of their node; there only if there are such rows.
     */
    public static final String DISTINCT_ENTRY = "gdist-distinct.ser";
    /** The entry of the exact Jaccard indices of the isolates, see {@link GDistIsolateJaccard}. */
    public static final String ISOLATE_JACCARD_ENTRY = "gdist-isolatejaccard.ser";
    /** The entry of the Jaccard field. */
    public static final String JACCARD_ENTRY = "gdist-jaccard.ser";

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
        return has(dbFile, ENTRY);
    }

    /**
     * Returns whether the database file has the given entry.
     *
     * @param dbFile the database file
     * @param entry  the name of the entry
     * @return whether it has the entry; {@code false} if the file does not exist
     * @throws IOException if the file cannot be read
     */
    public static boolean has(File dbFile, String entry) throws IOException {
        if (!dbFile.exists()) {
            return false;
        }
        try (ZipFile zip = new ZipFile(dbFile)) {
            return zip.getEntry(entry) != null;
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
        return (GDistPositions) readEntry(dbFile, ENTRY);
    }

    /**
     * Reads what the database file holds of gdist.
     *
     * @param dbFile    the database file
     * @param positions whether to read the positions and the k-mers per part
     * @param rows      whether to read the rows of the topic model
     * @return the data, with {@code null} for what was not asked for or is not in the file
     * @throws IOException if the file cannot be read
     */
    @SuppressWarnings("unchecked")
    public static GDistData readData(File dbFile, boolean positions, boolean rows) throws IOException {
        return new GDistData(positions ? (GDistPositions) readEntry(dbFile, ENTRY) : null,
                positions ? (Map<String, String>) readEntry(dbFile, SOURCES_ENTRY) : null,
                positions ? (Map<String, long[]>) readEntry(dbFile, PARTS_ENTRY) : null,
                rows ? (Map<String, long[][]>) readEntry(dbFile, ROWS_ENTRY) : null,
                rows ? (Map<String, long[]>) readEntry(dbFile, DISTINCT_ENTRY) : null);
    }

    /**
     * Reads an entry of the database file as a serialized object.
     *
     * @param dbFile the database file
     * @param name   the name of the entry
     * @return the object, or {@code null} if the file has no such entry
     * @throws IOException if the file cannot be read
     */
    public static Object readEntry(File dbFile, String name) throws IOException {
        try (ZipFile zip = new ZipFile(dbFile)) {
            ZipEntry entry = zip.getEntry(name);
            if (entry == null) {
                return null;
            }
            try (InputStream in = new BufferedInputStream(zip.getInputStream(entry), 1 << 16)) {
                return new ObjectInputStream(in).readObject();
            } catch (ClassNotFoundException e) {
                throw new IOException(e);
            }
        }
    }

    /**
     * Writes the positions into the database file, replacing earlier ones.
     *
     * @param dbFile    the database file
     * @param positions the positions, or {@code null} to remove them
     * @throws IOException if the file cannot be read or written
     */
    public static void write(File dbFile, GDistPositions positions) throws IOException {
        Map<String, Object> entries = new HashMap<>();
        entries.put(ENTRY, positions);
        writeEntries(dbFile, entries);
    }

    /**
     * Writes entries into the database file, replacing earlier ones of the same names. The zip file
     * system writes the new file next to the old one and only then moves it over it, so a failure leaves
     * the old file intact.
     *
     * @param dbFile  the database file
     * @param entries the objects to write by entry name; a {@code null} object removes its entry
     * @throws IOException if the file cannot be read or written
     */
    public static void writeEntries(File dbFile, Map<String, Object> entries) throws IOException {
        Map<String, Object> env = new HashMap<>();
        // The positions take a byte per stored k-mer: not to be held in memory a second time.
        env.put("useTempFile", Boolean.TRUE);
        URI uri = URI.create("jar:" + dbFile.toURI());
        try (FileSystem zip = FileSystems.newFileSystem(uri, env)) {
            for (Map.Entry<String, Object> e : entries.entrySet()) {
                Path entry = zip.getPath(e.getKey());
                Files.deleteIfExists(entry);
                if (e.getValue() != null) {
                    try (OutputStream out = new BufferedOutputStream(Files.newOutputStream(entry), 1 << 16);
                         ObjectOutputStream oos = new ObjectOutputStream(out)) {
                        oos.writeObject(e.getValue());
                    }
                }
            }
        }
    }
}
