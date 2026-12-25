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

import java.io.Serializable;
import java.util.HashMap;
import java.util.Map;

/**
 * The Jaccard field of a database: for every pair of genomes the rows of the topic model were computed
 * for, the Jaccard index of their k-mer sets as far as the database holds them, and how the k-mers the
 * pair shares at the node where the two meet were arrived at.
 * <p>
 * A genome is named as the rows name it: by the tax id of the node it sits at and its index among the
 * genomes there. The pairs are kept as the upper triangle of a symmetric matrix, in single precision.
 */
public class GDistJaccard implements Serializable {
    private static final long serialVersionUID = 1L;

    /** The shared k-mers at the meeting node were counted: each of the two child subtrees holds one genome. */
    public static final byte COUNTED = 0;
    /**
     * The shared k-mers at the meeting node are the counted ones of the two child subtrees, scaled by the
     * share each genome has of its subtree: a subtree holds several genomes, or both genomes sit at the node.
     */
    public static final byte SCALED = 1;
    /** No count at the meeting node: the shared k-mers there are estimated as at the nodes above it. */
    public static final byte ESTIMATED = 2;
    /** Computed exactly from the genomes' k-mers: an isolate and a genome below its hook, see {@link GDistIsolateJaccard}. */
    public static final byte EXACT = 3;

    private static final String[] KIND_NAMES = { "counted", "scaled", "estimated", "exact" };

    /** Per genome, the tax id of the node it sits at. */
    private final String[] nodeTaxIds;
    /** Per genome, its index among the genomes at its node. */
    private final int[] indexAtNode;
    /** The Jaccard indices of the pairs, as the upper triangle of the matrix. */
    private final float[] values;
    /** Per pair, how the shared k-mers at the meeting node were arrived at. */
    private final byte[] kinds;
    private transient Map<String, Integer> firstByTaxId;

    /**
     * Creates an empty field for the given genomes.
     *
     * @param nodeTaxIds  per genome, the tax id of the node it sits at
     * @param indexAtNode per genome, its index among the genomes at that node
     */
    public GDistJaccard(String[] nodeTaxIds, int[] indexAtNode) {
        this.nodeTaxIds = nodeTaxIds;
        this.indexAtNode = indexAtNode;
        long pairs = pairs(nodeTaxIds.length);
        if (pairs > Integer.MAX_VALUE - 8) {
            throw new IllegalArgumentException("Too many genomes for a Jaccard field: " + nodeTaxIds.length);
        }
        values = new float[(int) pairs];
        kinds = new byte[(int) pairs];
    }

    /**
     * Returns the number of pairs of the given number of genomes.
     *
     * @param genomes the number of genomes
     * @return the number of pairs of different genomes
     */
    public static long pairs(long genomes) {
        return genomes * (genomes - 1) / 2;
    }

    /**
     * Returns the number of genomes.
     *
     * @return the number of genomes
     */
    public int getGenomes() {
        return nodeTaxIds.length;
    }

    /**
     * Returns the tax id of the node a genome sits at.
     *
     * @param genome the genome
     * @return the tax id
     */
    public String getNodeTaxId(int genome) {
        return nodeTaxIds[genome];
    }

    /**
     * Returns the index of a genome among the genomes at its node, as in the rows of the topic model.
     *
     * @param genome the genome
     * @return the index
     */
    public int getIndexAtNode(int genome) {
        return indexAtNode[genome];
    }

    /**
     * Returns the genome with the given index at the node with the given tax id.
     *
     * @param nodeTaxId   the tax id of the node
     * @param indexAtNode the index among the genomes there
     * @return the genome, or -1 if there is none
     */
    public int getGenome(String nodeTaxId, int indexAtNode) {
        if (firstByTaxId == null) {
            Map<String, Integer> map = new HashMap<>();
            for (int i = nodeTaxIds.length - 1; i >= 0; i--) {
                map.put(nodeTaxIds[i], i);
            }
            firstByTaxId = map;
        }
        Integer first = firstByTaxId.get(nodeTaxId);
        if (first == null) {
            return -1;
        }
        // The genomes of a node follow one another in the order of their indices.
        int genome = first + indexAtNode;
        return indexAtNode >= 0 && genome < nodeTaxIds.length && nodeTaxIds[genome].equals(nodeTaxId) ? genome : -1;
    }

    /**
     * Returns the Jaccard index of two genomes.
     *
     * @param genome1 the one genome
     * @param genome2 the other genome
     * @return the Jaccard index, 1 for a genome and itself
     */
    public double get(int genome1, int genome2) {
        return genome1 == genome2 ? 1 : values[index(genome1, genome2)];
    }

    /**
     * Returns how the shared k-mers at the meeting node of two different genomes were arrived at.
     *
     * @param genome1 the one genome
     * @param genome2 the other genome
     * @return {@link #COUNTED}, {@link #SCALED} or {@link #ESTIMATED}
     */
    public byte getKind(int genome1, int genome2) {
        return kinds[index(genome1, genome2)];
    }

    /**
     * Returns the name of a kind for output.
     *
     * @param kind {@link #COUNTED}, {@link #SCALED} or {@link #ESTIMATED}
     * @return its name
     */
    public static String kindName(byte kind) {
        return KIND_NAMES[kind];
    }

    /**
     * Sets the Jaccard index of two different genomes.
     *
     * @param genome1 the one genome
     * @param genome2 the other genome
     * @param value   the Jaccard index
     * @param kind    how the shared k-mers at the meeting node were arrived at
     */
    public void set(int genome1, int genome2, double value, byte kind) {
        int index = index(genome1, genome2);
        values[index] = (float) value;
        kinds[index] = kind;
    }

    private int index(int genome1, int genome2) {
        if (genome1 == genome2) {
            throw new IllegalArgumentException("No pair: " + genome1);
        }
        int i = Math.min(genome1, genome2);
        int j = Math.max(genome1, genome2);
        return (int) ((long) j * (j - 1) / 2) + i;
    }
}
