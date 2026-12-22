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

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.util.CGAT;

public class SubstitutionVariantsTest {
    @Test
    public void testAgainstBases() {
        // The variants of the encodings are those of the bases, changed and encoded anew.
        byte[] bases = { 'C', 'G', 'A', 'T' };
        Random random = new Random(7);
        for (int k : new int[] { 5, 31, 32 }) {
            SubstitutionVariants variants = new SubstitutionVariants(k);
            for (int run = 0; run < 50; run++) {
                byte[] kmer = new byte[k];
                for (int i = 0; i < k; i++) {
                    kmer[i] = bases[random.nextInt(4)];
                }
                List<Long> expected = new ArrayList<>();
                for (int p = 0; p < k; p++) {
                    for (byte b : bases) {
                        if (b != kmer[p]) {
                            byte[] changed = kmer.clone();
                            changed[p] = b;
                            expected.add(CGAT.kMerToLong(changed, 0, k, null));
                        }
                    }
                }
                List<Long> got = new ArrayList<>();
                variants.forEach(CGAT.kMerToLongStraight(kmer, 0, k, null), CGAT.kMerToLongReverse(kmer, 0, k, null),
                        got::add);
                assertEquals(expected, got);
                assertEquals(variants.count(), got.size());
            }
        }
    }
}
