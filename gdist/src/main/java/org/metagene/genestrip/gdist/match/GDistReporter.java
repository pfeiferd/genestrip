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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.ResultReporter;

import java.io.PrintStream;

/**
 * Writes the CSV file of {@code match} with one more column at the end of each row, {@value #COLUMN}:
 * for a data or genome node with reads, its histogram (see {@link GDistCountsPerTaxid#getHistogram()})
 * as {@code [c1,c2,...]}, empty for all other tax ids.
 */
public class GDistReporter extends ResultReporter {
    /** The name of the column holding the histograms. */
    public static final String COLUMN = "genome distribution";

    @Override
    protected void printHeaderEnd(PrintStream out) {
        out.print(COLUMN);
        out.print(';');
    }

    @Override
    protected void printRowEnd(CountsPerTaxid counts, PrintStream out) {
        long[] histogram = counts instanceof GDistCountsPerTaxid ? ((GDistCountsPerTaxid) counts).getHistogram() : null;
        if (histogram != null) {
            out.print('[');
            for (int i = 0; i < histogram.length; i++) {
                if (i > 0) {
                    out.print(',');
                }
                out.print(histogram[i]);
            }
            out.print(']');
        }
        out.print(';');
    }
}
