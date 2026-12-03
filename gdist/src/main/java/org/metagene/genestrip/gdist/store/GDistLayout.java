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

import org.metagene.genestrip.refseq.AccessionTrie;

import java.util.Map;

/**
 * Where the contigs of the genomes that define positions start: per contig, by its accession, the
 * node its genome is measured at (see {@link GDistPositions#anchor}), its offset in its genome and the
 * genome's length, both counted in bases. One genome is laid out per such node.
 * The contigs of a genome follow each other in the order of their accessions, so the layout does not
 * depend on the order in which the fasta files were read. A contig that is not in it does not define
 * positions.
 */
public class GDistLayout {
    /**
     * Where one contig lies in its genome. A place is made when the contig is counted and filled in
     * when its genome is laid out; one never laid out stays empty and defines no positions.
     */
    public static class Place {
        private int nodePos = -1;
        private long offset;
        private long length;

        /**
         * Fills in the place of a contig.
         *
         * @param nodePos the position in the database's tree of the node the genome is measured at
         * @param offset  the offset of the contig's first base in its genome
         * @param length  the number of bases of the genome
         */
        protected void place(int nodePos, long offset, long length) {
            this.nodePos = nodePos;
            this.offset = offset;
            this.length = length;
        }

        /**
         * Returns whether the contig was laid out.
         *
         * @return whether it defines positions
         */
        public boolean isPlaced() {
            return nodePos >= 0;
        }

        /**
         * Returns the position in the database's tree of the node the contig's genome is measured at.
         *
         * @return the position, {@code -1} if not laid out
         */
        public int getNodePos() {
            return nodePos;
        }

        /**
         * Returns the offset of the contig's first base in its genome.
         *
         * @return the offset
         */
        public long getOffset() {
            return offset;
        }

        /**
         * Returns the number of bases of the genome.
         *
         * @return the length
         */
        public long getLength() {
            return length;
        }
    }

    private final AccessionTrie<Place> places;
    private final int contigs;
    private final int genomes;
    private final Map<Integer, Integer> sources;

    /**
     * Creates a layout.
     *
     * @param places  the places of the contigs counted, by accession; only those laid out are found
     * @param contigs the number of contigs laid out
     * @param genomes the number of genomes laid out
     * @param sources per position of a node the distribution is measured at, the position of the node
     *                the genome laid out for it sits at
     */
    public GDistLayout(AccessionTrie<Place> places, int contigs, int genomes, Map<Integer, Integer> sources) {
        this.places = places;
        this.contigs = contigs;
        this.genomes = genomes;
        this.sources = sources;
    }

    /**
     * Returns, per position of a node the distribution is measured at, the position of the node the
     * genome laid out for it sits at: its genome node, or its data node.
     *
     * @return the positions, by the position of the measured node
     */
    public Map<Integer, Integer> getSources() {
        return sources;
    }

    /**
     * Returns where the contig with the accession at {@code seq[start, end)} lies, or {@code null} if it
     * defines no positions. Makes no string of the accession.
     *
     * @param seq   the bytes holding the accession, e.g. a header line
     * @param start the start of the accession
     * @param end   the end of the accession, exclusive
     * @return the place of the contig, or {@code null}
     */
    public Place get(byte[] seq, int start, int end) {
        Place place = places.get(seq, start, end);
        return place != null && place.isPlaced() ? place : null;
    }

    /**
     * Returns the number of contigs laid out.
     *
     * @return the number of contigs
     */
    public int getContigs() {
        return contigs;
    }

    /**
     * Returns the number of genomes laid out.
     *
     * @return the number of genomes
     */
    public int getGenomes() {
        return genomes;
    }

    @Override
    public String toString() {
        return "GDistLayout of " + genomes + " genomes with " + contigs + " contigs";
    }
}
