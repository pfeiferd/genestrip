/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu.sim;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.List;

import org.metagene.genestrip.fasta.AbstractFastaReader;

/**
 * Reads the contigs of a genome from a FASTA file, as core reads FASTA, and keeps their bases in upper
 * case; what is not a letter is left out.
 */
public class GenomeFastaReader extends AbstractFastaReader {
    private final List<byte[]> contigs;
    private ByteArrayOutputStream current;

    /**
     * Creates the reader.
     *
     * @param bufferSize the largest line it reads, in bytes
     */
    public GenomeFastaReader(int bufferSize) {
        super(bufferSize);
        contigs = new ArrayList<>();
    }

    /**
     * Reads the contigs of a genome.
     *
     * @param in the FASTA input
     * @return the contigs, in the order of the input
     * @throws IOException if reading fails
     */
    public List<byte[]> readContigs(InputStream in) throws IOException {
        contigs.clear();
        current = null;
        readFasta(in);
        keep();
        return new ArrayList<>(contigs);
    }

    @Override
    protected void startContig() {
        keep();
        current = new ByteArrayOutputStream();
    }

    @Override
    protected void endContig() {
        keep();
    }

    @Override
    protected void dataLine() {
        if (current == null) {
            current = new ByteArrayOutputStream();
        }
        for (int i = 0; i < size; i++) {
            byte c = target[i];
            if (c >= 'a' && c <= 'z') {
                current.write(c - 32);
            } else if (c >= 'A' && c <= 'Z') {
                current.write(c);
            }
        }
    }

    private void keep() {
        if (current != null && current.size() > 0) {
            contigs.add(current.toByteArray());
        }
        current = null;
    }
}
