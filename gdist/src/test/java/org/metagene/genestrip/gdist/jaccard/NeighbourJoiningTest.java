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
package org.metagene.genestrip.gdist.jaccard;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.HashSet;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.cluster.Similarity;

public class NeighbourJoiningTest {
    // The example of Saitou and Nei as Wikipedia gives it, taxa a to e; the clusterer is given the
    // distances themselves, scaled below 1.
    // Its tree is the unrooted one with the cherries (a, b) and (d, e) and c between them, so the splits
    // asked for below are {a, b} and {a, b, c} - the latter being the (d, e) cherry seen from the root the
    // dendrogram is given. Neighbour joining has no root of its own, and the example has ties in Q, so
    // which of the splits appears as a cluster of the dendrogram and which as its complement is arbitrary.
    private static final double[][] D = {
            { 0, 5, 9, 9, 8 },
            { 5, 0, 10, 10, 9 },
            { 9, 10, 0, 8, 7 },
            { 9, 10, 8, 0, 3 },
            { 8, 9, 7, 3, 0 } };

    @Test
    public void testWikipediaExample() {
        Similarity similarity = new Similarity() {
            @Override
            public int values() {
                return D.length;
            }

            @Override
            public double getSimilarity(int i, int j) {
                return D[i][j] / 100;
            }
        };
        DendrogramNode root = new NeighbourJoining().cluster(similarity);
        Set<Integer> all = Set.of(0, 1, 2, 3, 4);
        assertEquals(all, members(root));
        Set<Set<Integer>> clusters = new HashSet<>();
        collect(root, clusters);
        assertTrue(hasSplit(clusters, all, Set.of(0, 1)));
        assertTrue(hasSplit(clusters, all, Set.of(3, 4)));
    }

    @Test
    public void testOneValue() {
        DendrogramNode root = new NeighbourJoining().cluster(new Similarity() {
            @Override
            public int values() {
                return 1;
            }

            @Override
            public double getSimilarity(int i, int j) {
                return 0;
            }
        });
        assertEquals(0, root.getValueIndex());
    }

    // Whether the dendrogram has a split of the taxa into a set and its complement: a cluster is one side
    // of a split, and which side it is depends on where the tree is rooted.
    private boolean hasSplit(Set<Set<Integer>> clusters, Set<Integer> all, Set<Integer> side) {
        Set<Integer> other = new HashSet<>(all);
        other.removeAll(side);
        return clusters.contains(side) || clusters.contains(other);
    }

    private Set<Integer> collect(DendrogramNode node, Set<Set<Integer>> clusters) {
        Set<Integer> res = members(node);
        if (node.getChild1() != null) {
            clusters.add(res);
            collect(node.getChild1(), clusters);
            collect(node.getChild2(), clusters);
        }
        return res;
    }

    private Set<Integer> members(DendrogramNode node) {
        Set<Integer> res = new HashSet<>();
        if (node.getChild1() == null) {
            res.add(node.getValueIndex());
        } else {
            res.addAll(members(node.getChild1()));
            res.addAll(members(node.getChild2()));
        }
        return res;
    }
}
