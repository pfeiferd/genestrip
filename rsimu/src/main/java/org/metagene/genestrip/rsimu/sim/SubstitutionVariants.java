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

import java.util.function.LongConsumer;

import org.metagene.genestrip.util.CGAT;

/**
 * The k-mers a single substitution makes of a k-mer: every position changed to each of the three other
 * bases, as canonical k-mers. Works on the encodings of {@link CGAT}: in the straight one the base at
 * position {@code p} has the bits at {@code 2 (k - 1 - p)}, in the reverse one its complement has the
 * bits at {@code 2 p}, and the code of a complement is the code of the base with its lowest bit flipped.
 */
public class SubstitutionVariants {
    private final int k;

    /**
     * Creates the variants for k-mers of a length.
     *
     * @param k the k-mer length
     */
    public SubstitutionVariants(int k) {
        this.k = k;
    }

    /**
     * Returns the number of variants of a k-mer.
     *
     * @return {@code 3 k}
     */
    public int count() {
        return 3 * k;
    }

    /**
     * Hands every variant of a k-mer to a consumer, as a canonical k-mer.
     *
     * @param straight the straight encoding of the k-mer
     * @param reverse  the reverse encoding of the k-mer
     * @param consumer the consumer of the variants
     */
    public void forEach(long straight, long reverse, LongConsumer consumer) {
        for (int p = 0; p < k; p++) {
            int shiftS = 2 * (k - 1 - p);
            int shiftR = 2 * p;
            long base = (straight >>> shiftS) & 3;
            long clearS = straight & ~(3L << shiftS);
            long clearR = reverse & ~(3L << shiftR);
            for (long c = 0; c < 4; c++) {
                if (c != base) {
                    consumer.accept(CGAT.standardKMer(clearS | (c << shiftS), clearR | ((c ^ 1) << shiftR)));
                }
            }
        }
    }
}
