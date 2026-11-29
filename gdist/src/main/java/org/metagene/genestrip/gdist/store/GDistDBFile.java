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
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;
import java.util.zip.ZipOutputStream;

/**
 * Reads and writes the positions of gdist as the entry {@link #ENTRY} of a database file. The other
 * entries are copied unchanged, so the database keeps its MD5 and loads as before; Genestrip skips
 * entries it does not know.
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
        try (ZipInputStream zis = new ZipInputStream(new BufferedInputStream(new FileInputStream(dbFile)))) {
            for (ZipEntry e = zis.getNextEntry(); e != null; e = zis.getNextEntry()) {
                if (ENTRY.equals(e.getName())) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Reads the positions from the database file.
     *
     * @param dbFile the database file
     * @return the positions, or {@code null} if the file holds none
     * @throws IOException if the file cannot be read
     */
    public static GDistPositions read(File dbFile) throws IOException {
        try (ZipInputStream zis = new ZipInputStream(new BufferedInputStream(new FileInputStream(dbFile)))) {
            for (ZipEntry e = zis.getNextEntry(); e != null; e = zis.getNextEntry()) {
                if (ENTRY.equals(e.getName())) {
                    try {
                        return (GDistPositions) new ObjectInputStream(zis).readObject();
                    } catch (ClassNotFoundException ex) {
                        throw new IOException(ex);
                    }
                }
            }
        }
        return null;
    }

    /**
     * Writes the positions into the database file, replacing earlier ones. The file is written anew
     * next to the old one and only then moved over it, so a failure leaves the old file intact.
     *
     * @param dbFile    the database file
     * @param positions the positions, or {@code null} to remove them
     * @throws IOException if the file cannot be read or written
     */
    public static void write(File dbFile, GDistPositions positions) throws IOException {
        File tmp = new File(dbFile.getParentFile(), dbFile.getName() + ".gdist.tmp");
        try (ZipInputStream zis = new ZipInputStream(new BufferedInputStream(new FileInputStream(dbFile)));
             ZipOutputStream zos = new ZipOutputStream(new BufferedOutputStream(new FileOutputStream(tmp)))) {
            byte[] buffer = new byte[1 << 16];
            for (ZipEntry e = zis.getNextEntry(); e != null; e = zis.getNextEntry()) {
                if (ENTRY.equals(e.getName())) {
                    continue;
                }
                zos.putNextEntry(new ZipEntry(e.getName()));
                copy(zis, zos, buffer);
                zos.closeEntry();
            }
            if (positions != null) {
                zos.putNextEntry(new ZipEntry(ENTRY));
                ObjectOutputStream oos = new ObjectOutputStream(zos);
                oos.writeObject(positions);
                oos.flush();
                zos.closeEntry();
            }
        } catch (IOException | RuntimeException e) {
            tmp.delete();
            throw e;
        }
        Files.move(tmp.toPath(), dbFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
    }

    private static void copy(InputStream in, ZipOutputStream out, byte[] buffer) throws IOException {
        for (int n = in.read(buffer); n >= 0; n = in.read(buffer)) {
            out.write(buffer, 0, n);
        }
    }
}
