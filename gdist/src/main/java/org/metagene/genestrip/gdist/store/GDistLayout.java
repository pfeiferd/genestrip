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

import java.util.Map;

/**
 * Where the contigs of the genomes that define positions start: per contig, by its accession, the
 * node its k-mers belong to, its offset in its genome and the genome's length, both counted in k-mers.
 * The contigs of a genome follow each other in the order of their accessions, so the layout does not
 * depend on the order in which the fasta files were read. A contig that is not in it does not define
 * positions.
 */
public class GDistLayout {
    /** Where one contig lies in its genome. */
    public static final class Place {
        /** The position of the data or genome node of the contig in the database's tree. */
        public final int leafPos;
        /** The offset of the contig's first k-mer in its genome. */
        public final long offset;
        /** The number of k-mers of the genome. */
        public final long length;

        /**
         * Creates the place of a contig.
         *
         * @param leafPos the position of the contig's node in the database's tree
         * @param offset  the offset of the contig's first k-mer in its genome
         * @param length  the number of k-mers of the genome
         */
        public Place(int leafPos, long offset, long length) {
            this.leafPos = leafPos;
            this.offset = offset;
            this.length = length;
        }
    }

    private final Map<String, Place> places;
    private final int genomes;

    /**
     * Creates a layout.
     *
     * @param places  the places of the contigs, by accession
     * @param genomes the number of genomes laid out
     */
    public GDistLayout(Map<String, Place> places, int genomes) {
        this.places = places;
        this.genomes = genomes;
    }

    /**
     * Returns where the contig with the given accession lies, or {@code null} if it defines no positions.
     *
     * @param accession the accession of the contig
     * @return the place of the contig, or {@code null}
     */
    public Place get(String accession) {
        return places.get(accession);
    }

    /**
     * Returns the number of contigs laid out.
     *
     * @return the number of contigs
     */
    public int getContigs() {
        return places.size();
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
        return "GDistLayout of " + genomes + " genomes with " + places.size() + " contigs";
    }
}
