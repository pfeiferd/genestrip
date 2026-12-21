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

import java.util.Random;

/**
 * The lengths of the reads: normal around a mean, cut off below at a least length. With a deviation of
 * zero all reads have the mean length.
 */
public class ReadLengthModel {
    private final double mean;
    private final double deviation;
    private final int min;

    /**
     * Creates the model.
     *
     * @param mean      the mean length of a read
     * @param deviation the standard deviation of the length, zero for reads of one length
     * @param min       the least length of a read
     */
    public ReadLengthModel(double mean, double deviation, int min) {
        if (min < 1 || mean < min || deviation < 0) {
            throw new IllegalArgumentException("Bad read lengths: mean " + mean + ", deviation " + deviation
                    + ", least " + min);
        }
        this.mean = mean;
        this.deviation = deviation;
        this.min = min;
    }

    /**
     * Returns the mean length of a read before the cut at the least length.
     *
     * @return the mean
     */
    public double getMean() {
        return mean;
    }

    /**
     * Draws the length of a read.
     *
     * @param random the source of chance
     * @return the length, at least the least length
     */
    public int next(Random random) {
        if (deviation == 0) {
            return (int) Math.round(mean);
        }
        return Math.max(min, (int) Math.round(mean + deviation * random.nextGaussian()));
    }
}
