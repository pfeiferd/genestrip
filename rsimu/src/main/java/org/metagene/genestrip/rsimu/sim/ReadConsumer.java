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

/**
 * Takes the reads a {@link ReadSimulator} draws.
 */
public interface ReadConsumer {
    /**
     * Called for every read. The read is reused for the next one, so what is kept must be copied.
     *
     * @param read     the read
     * @param contig   the index of the contig it was read from
     * @param position the first base of the contig the read covers on the forward strand
     * @param reverse  whether it was read from the reverse strand
     */
    void read(SimulatedRead read, int contig, int position, boolean reverse);
}
