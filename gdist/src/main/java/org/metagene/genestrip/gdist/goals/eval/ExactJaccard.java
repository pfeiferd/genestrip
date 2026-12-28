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
package org.metagene.genestrip.gdist.goals.eval;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * The exact Jaccard index of every pair of genomes of a database, with the counts it is made of: the
 * distinct k-mers of each genome and the k-mers each pair shares, counted by reading every genome against
 * every other rather than estimated from what a database already holds. What {@code gdjaccard} is measured
 * against, and a source of distances in its own right --- the same tree fitted to the exact distances and
 * to the estimated ones says how much of what is left over belongs to the estimate.
 * <p>
 * For evaluation and not for use: the counts come of work the estimate exists to avoid.
 */
public class ExactJaccard {
    private final List<String> genomes = new ArrayList<>();
    private final Map<String, Long> sizes = new HashMap<>();
    private final Map<String, Long> shared = new HashMap<>();

    /**
     * Records a genome and its distinct k-mers.
     *
     * @param taxId the tax id of the node the genome sits at
     * @param size  its distinct k-mers
     */
    public void addGenome(String taxId, long size) {
        genomes.add(taxId);
        sizes.put(taxId, size);
    }

    /**
     * Records how many k-mers two genomes share.
     *
     * @param taxId1 the tax id of the one genome
     * @param taxId2 the tax id of the other
     * @param count  the k-mers they share
     */
    public void setShared(String taxId1, String taxId2, long count) {
        shared.put(key(taxId1, taxId2), count);
    }

    /**
     * Returns the genomes, in the order they were recorded.
     *
     * @return their tax ids
     */
    public List<String> getGenomes() {
        return genomes;
    }

    /**
     * Returns the distinct k-mers of a genome.
     *
     * @param taxId the tax id of the node it sits at
     * @return its k-mers, or nought where it is not among the genomes
     */
    public long getSize(String taxId) {
        return sizes.getOrDefault(taxId, 0L);
    }

    /**
     * Returns how many k-mers two genomes share.
     *
     * @param taxId1 the tax id of the one genome
     * @param taxId2 the tax id of the other
     * @return the k-mers they share, or -1 where the pair is not among them
     */
    public long getShared(String taxId1, String taxId2) {
        return shared.getOrDefault(key(taxId1, taxId2), -1L);
    }

    /**
     * Returns the exact Jaccard index of two genomes, the k-mers they share over the k-mers they hold
     * between them.
     *
     * @param taxId1 the tax id of the one genome
     * @param taxId2 the tax id of the other
     * @return the index, or {@code null} where the pair is not among them
     */
    public Double get(String taxId1, String taxId2) {
        Long both = shared.get(key(taxId1, taxId2));
        if (both == null) {
            return null;
        }
        long union = getSize(taxId1) + getSize(taxId2) - both;
        return union == 0 ? Double.valueOf(0) : Double.valueOf((double) both / union);
    }

    /**
     * Returns how many pairs are recorded.
     *
     * @return the number of pairs
     */
    public int getPairs() {
        return shared.size();
    }

    private String key(String taxId1, String taxId2) {
        return taxId1.compareTo(taxId2) <= 0 ? taxId1 + ' ' + taxId2 : taxId2 + ' ' + taxId1;
    }
}
