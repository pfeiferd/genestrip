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
import org.metagene.genestrip.tax.SmallTaxTree;

import org.metagene.genestrip.gdist.store.GDistPositions;

import java.io.PrintStream;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Locale;
import java.util.Map;

/**
 * Writes the CSV file of {@code match} with more columns at the end of each row. For a node the genome
 * distribution is measured at (see {@link GDistPositions#anchor}): {@value #COLUMN}, its histogram (see
 * {@link GDistCountsPerTaxid#getHistogram()}) as {@code [c1,c2,...]}; {@value #ENTROPY_RATIO_COLUMN}, its
 * entropy ratio; {@value #P_VALUE_COLUMN}, the p-value of its G-test against the node's k-mers per part;
 * {@value #RHO_COLUMN}, its {@code rho} on the coarse parts (these three see {@link GDistEntropy});
 * {@value #SOURCE_COLUMN}, the tax id of the node the genome measured on is from, its genome node or the
 * data node of its taxon; and {@value #SPECIES_DISTANCE_COLUMN} with its bounds, the evolutionary
 * distance of the sample from that genome (see {@link GDistCounter}). All are empty for other tax ids.
 * <p>
 * For the database information the reporter adds {@value #SOURCE_COLUMN} as the last column.
 */
public class GDistReporter extends ResultReporter {
    /** The name of the column holding the histograms. */
    public static final String COLUMN = "genome distribution";
    /** The name of the column holding the entropy ratios. */
    public static final String ENTROPY_RATIO_COLUMN = "genome distribution entropy ratio";
    /** The name of the column holding the p-values of the G-tests. */
    public static final String P_VALUE_COLUMN = "genome distribution p-value";
    /** The name of the column holding rho. */
    public static final String RHO_COLUMN = "genome distribution rho";
    /** The name of the column holding the node the genome measured on is from. */
    public static final String SOURCE_COLUMN = "species genome";
    /** The name of the column holding the evolutionary distance from the genome measured on. */
    public static final String SPECIES_DISTANCE_COLUMN = "species evo distance";

    private static final DecimalFormat DF = new DecimalFormat("0.########", new DecimalFormatSymbols(Locale.US));

    private final int rhoParts;
    private Map<String, String> sources;

    /**
     * Creates the reporter.
     *
     * @param rhoParts the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                 are taken as its number of parts
     */
    public GDistReporter(int rhoParts) {
        this.rhoParts = rhoParts;
    }

    /**
     * Sets, for the database information, per tax id of a node measured at the tax id of the node its
     * genome is from.
     *
     * @param sources the tax ids, or {@code null} for none
     */
    public void setSources(Map<String, String> sources) {
        this.sources = sources;
    }

    @Override
    protected void printStoreHeaderEnd(PrintStream out) {
        out.print(SOURCE_COLUMN);
        out.print(';');
    }

    @Override
    protected void printStoreRowEnd(SmallTaxTree.SmallTaxIdNode node, PrintStream out) {
        String source = node == null || sources == null ? null : sources.get(node.getTaxId());
        if (source != null) {
            out.print(source);
        }
        out.print(';');
    }

    @Override
    protected void printHeaderEnd(PrintStream out) {
        out.print(COLUMN);
        out.print(';');
        out.print(ENTROPY_RATIO_COLUMN);
        out.print(';');
        out.print(P_VALUE_COLUMN);
        out.print(';');
        out.print(RHO_COLUMN);
        out.print(';');
        out.print(SOURCE_COLUMN);
        out.print(';');
        out.print(SPECIES_DISTANCE_COLUMN);
        out.print(';');
        out.print(SPECIES_DISTANCE_COLUMN + " low");
        out.print(';');
        out.print(SPECIES_DISTANCE_COLUMN + " high");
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
        long[] expected = histogram == null ? null : ((GDistCountsPerTaxid) counts).getExpected();
        GDistEntropy entropy = expected == null ? null : new GDistEntropy(histogram, expected);
        if (entropy != null) {
            printDouble(entropy.getEntropyRatio(), out);
        }
        out.print(';');
        if (entropy != null) {
            printDouble(entropy.getGTestPValue(), out);
        }
        out.print(';');
        if (entropy != null) {
            printDouble(entropy.getRho(rhoParts), out);
        }
        out.print(';');
        GDistCountsPerTaxid gd = counts instanceof GDistCountsPerTaxid ? (GDistCountsPerTaxid) counts : null;
        if (gd != null && gd.getSource() != null) {
            out.print(gd.getSource());
        }
        out.print(';');
        double[] distance = gd == null ? new double[] { Double.NaN, Double.NaN, Double.NaN } : gd.getSpeciesEvoDistance();
        for (double d : distance) {
            printDouble(d, out);
            out.print(';');
        }
    }

    private static void printDouble(double value, PrintStream out) {
        if (!Double.isNaN(value)) {
            out.print(DF.format(value));
        }
    }
}
