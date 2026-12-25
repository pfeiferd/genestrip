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
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * The exact Jaccard indices of the isolates {@code additional.txt} hooks in: of each isolate with each genome
 * below its hook outside the node of the isolates, and of the isolates with each other where there are not
 * too many of them. A pair is given by the tax ids of the two genome nodes, the distinct k-mers of each and
 * those they share.
 */
public class GDistIsolateJaccard implements Serializable {
    private static final long serialVersionUID = 1L;

    private final List<String> taxIds1 = new ArrayList<>();
    private final List<String> taxIds2 = new ArrayList<>();
    private final List<long[]> counts = new ArrayList<>();

    /**
     * Adds a pair.
     *
     * @param taxId1 the tax id of the isolate's genome node
     * @param taxId2 the tax id of the other genome node
     * @param kmers1 the distinct k-mers of the isolate
     * @param kmers2 the distinct k-mers of the other genome
     * @param shared the k-mers they share
     */
    public void add(String taxId1, String taxId2, long kmers1, long kmers2, long shared) {
        taxIds1.add(taxId1);
        taxIds2.add(taxId2);
        counts.add(new long[] { kmers1, kmers2, shared });
    }

    /** @return the number of pairs */
    public int size() {
        return counts.size();
    }

    /** @param i the pair @return the tax id of the isolate */
    public String getTaxId1(int i) {
        return taxIds1.get(i);
    }

    /** @param i the pair @return the tax id of the other genome */
    public String getTaxId2(int i) {
        return taxIds2.get(i);
    }

    /** @param i the pair @return the distinct k-mers of the isolate */
    public long getKMers1(int i) {
        return counts.get(i)[0];
    }

    /** @param i the pair @return the distinct k-mers of the other genome */
    public long getKMers2(int i) {
        return counts.get(i)[1];
    }

    /** @param i the pair @return the k-mers the two share */
    public long getShared(int i) {
        return counts.get(i)[2];
    }

    /**
     * Returns, per isolate, the pair with the genome it is nearest to among those that are no isolates.
     *
     * @return the index of the pair per tax id of an isolate
     */
    public Map<String, Integer> getNearest() {
        Set<String> isolates = new HashSet<>(taxIds1);
        Map<String, Integer> res = new HashMap<>();
        for (int i = 0; i < size(); i++) {
            if (isolates.contains(taxIds2.get(i))) {
                continue;
            }
            Integer best = res.get(taxIds1.get(i));
            if (best == null || getJaccard(i) > getJaccard(best)) {
                res.put(taxIds1.get(i), i);
            }
        }
        return res;
    }

    /**
     * Returns the Jaccard index of a pair.
     *
     * @param i the pair
     * @return the shared k-mers over those of either, nought for two empty sets
     */
    public double getJaccard(int i) {
        long[] c = counts.get(i);
        long union = c[0] + c[1] - c[2];
        return union > 0 ? (double) c[2] / union : 0;
    }
}
