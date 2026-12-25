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
 * What the pass of gdist over the genomes yields, and what a database file holds of gdist: the
 * positions with the k-mers per part of every data and genome node, and the rows of the topic model.
 * Each is {@code null} where it was not asked for.
 * <p>
 * The rows of the topic model are, for every genome the update of the database considered, how many of
 * its k-mers the database holds at each node of its path. They are kept by the tax id of the node the
 * genome sits at --- its data or genome node where the database stored it, otherwise the lowest node of
 * the database's tree its taxon falls under --- with one row per genome sitting there. A row has one
 * count per node of the path from that node to the root, the node itself first, so which nodes these
 * are follows from the tree. A row counts occurrences, not distinct k-mers; the k-mers the database
 * does not hold are not counted, nor those it holds off the genome's path, which only a taxon outside
 * the update's scope can leave there. Keyed by tax id rather than by node, the rows serialize on their
 * own, without the tree.
 * <p>
 * The genomes at a node are not told apart by name, and a sample's counts are never attributed to one.
 * They are kept apart all the same, as the topic model's divisor needs the sum of the squares of what
 * each genome holds from a topic's node upwards, which their sum no longer gives.
 */
public class GDistData implements Serializable {
    private static final long serialVersionUID = 1L;

    /** The positions, or {@code null} if they were not computed. */
    private final GDistPositions positions;
    // Always HashMaps, made by the constructor, so that the whole serializes.
    /** Per tax id of a data or genome node, its k-mers per part of the genome. */
    private final Map<String, long[]> kmersPerPart;
    /** Per tax id measured at, the tax id of the node the genome laid out for it is from. */
    private final Map<String, String> sources;
    /** Per genome the update considered, its k-mers per node of the database: the rows of the topic model. */
    private final Map<String, long[][]> topicRows;
    /** For the rows read from FASTQ files, the distinct k-mers on their path, aligned with the rows. */
    private final Map<String, long[]> distinct;

    /**
     * Creates the data.
     *
     * @param positions    the positions, or {@code null}
     * @param sources      per tax id of a node the distribution is measured at, the tax id of the node
     *                     the genome laid out for it sits at, or {@code null}
     * @param kmersPerPart per tax id of a node the distribution is measured at, its k-mers per part, or
     *                     {@code null}
     * @param topicRows    the rows of the topic model by the tax id of the node their genome sits at,
     *                     or {@code null}
     */
    public GDistData(GDistPositions positions, Map<String, String> sources, Map<String, long[]> kmersPerPart,
                     Map<String, long[][]> topicRows) {
        this(positions, sources, kmersPerPart, topicRows, null);
    }

    /**
     * Creates the data with the distinct k-mers of the rows read from FASTQ files.
     *
     * @param positions    the positions, or {@code null}
     * @param sources      as for the other constructor
     * @param kmersPerPart as for the other constructor
     * @param topicRows    as for the other constructor
     * @param distinct     per tax id of a node with rows read from FASTQ files, the distinct k-mers on the
     *                     path of each of its rows, nought for a row of a FASTA genome; or {@code null}
     */
    public GDistData(GDistPositions positions, Map<String, String> sources, Map<String, long[]> kmersPerPart,
                     Map<String, long[][]> topicRows, Map<String, long[]> distinct) {
        this.distinct = distinct == null ? null : new HashMap<>(distinct);
        this.positions = positions;
        this.sources = sources == null ? null : new HashMap<>(sources);
        this.kmersPerPart = kmersPerPart == null ? null : new HashMap<>(kmersPerPart);
        this.topicRows = topicRows == null ? null : new HashMap<>(topicRows);
    }

    /**
     * Returns the positions.
     *
     * @return the positions, or {@code null}
     */
    public GDistPositions getPositions() {
        return positions;
    }

    /**
     * Returns, per tax id of a node the genome distribution is measured at (a species, or a data or
     * genome node without one), the tax id of the node the genome laid out for it sits at: its genome
     * node, or the data node of its taxon, the most specific node the database has for it. The taxon
     * is that node's parent.
     *
     * @return the tax ids, or {@code null}
     */
    public Map<String, String> getSources() {
        return sources;
    }

    /**
     * Returns, per tax id of a node the genome distribution is measured at, the k-mers the database
     * holds at it or below per part of its genome.
     *
     * @return the k-mers per part, or {@code null}
     */
    public Map<String, long[]> getKMersPerPart() {
        return kmersPerPart;
    }

    /**
     * Returns the rows of the topic model: per tax id of a node, one row per genome sitting there, each
     * the k-mers held at the nodes of the path from that node to the root, the node itself first.
     *
     * @return the rows, or {@code null}
     */
    public Map<String, long[][]> getTopicRows() {
        return topicRows;
    }

    /**
     * Returns, per tax id of a node with rows read from FASTQ files, the distinct k-mers on the path of each
     * of its rows, aligned with the rows; nought for a row of a FASTA genome, whose row sum is that number
     * but for the repeats. A row counts every occurrence of a k-mer, and reads count it about as often as
     * they cover it.
     *
     * @return the distinct k-mers, or {@code null} if no row was read from FASTQ files
     */
    public Map<String, long[]> getDistinct() {
        return distinct;
    }
}
