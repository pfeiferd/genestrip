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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.gdist.topic.ChannelTopicFit;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.io.PrintStream;
import java.util.Map;

/**
 * Writes the CSV file of {@code match} with the columns gdist adds: the annotated getters of
 * {@link GDistCountsPerTaxid}, whose values it computes and sets before the result is printed
 * ({@link #setColumns}). They are the genome distribution of a node and its measures (see
 * {@link GDistEntropy}), the split of the node's hits (see {@link NodeSplit}) with the shared fraction and
 * the evolutionary distance of the larger part, and the fit of the topic model.
 * <p>
 * For the database information the reporter adds {@value #SOURCE_COLUMN} as the last column.
 */
public class GDistReporter extends ResultReporter {
    /** The name of the column holding the node the genome measured on is from. */
    public static final String SOURCE_COLUMN = "species genome";


    private final int rhoParts;
    private final NodeSplit nodeSplit;
    private Map<String, String> sources;
    private Map<String, Double> genomeKMers;
    // The k of the result at hand.
    private int k;
    // The fit of the topic model to the result printed, or null without one.
    private final ChannelTopicFit.Result fit;

    /**
     * Creates the reporter.
     *
     * @param rhoParts   the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                   are taken as its number of parts
     * @param nodeSplit  the split of the hits of a node, for its columns
     */
    public GDistReporter(int rhoParts, NodeSplit nodeSplit) {
        this(rhoParts, nodeSplit, null);
    }

    /**
     * Creates the reporter for one result with the fit of the topic model to it, which fills the columns
     * of the topics.
     *
     * @param rhoParts  the number of coarse parts {@code rho} is computed on; more than a histogram has
     *                  are taken as its number of parts
     * @param nodeSplit the split of the hits of a node, for its columns
     * @param fit       the fit, or {@code null} to leave the columns of the topic model empty
     */
    public GDistReporter(int rhoParts, NodeSplit nodeSplit, ChannelTopicFit.Result fit) {
        this.rhoParts = rhoParts;
        this.nodeSplit = nodeSplit;
        this.fit = fit;
    }

    /**
     * Sets, per tax id, the mean number of the node's k-mers that a genome at or below it carries, from
     * the rows of the topic model. Divided by the node's k-mers it gives the column {@code genome share},
     * which the split of a node needs where a node holds more k-mers than one genome carries.
     *
     * @param genomeKMers the mean k-mers, or {@code null} to take every node as carried in full by one
     *                    genome
     */
    public void setGenomeKMers(Map<String, Double> genomeKMers) {
        this.genomeKMers = genomeKMers;
    }

    /**
     * Returns the share of a node's k-mers one genome of its taxon carries, see {@link #setGenomeKMers}.
     *
     * @param counts the node's counts
     * @return the share, or {@code NaN} if unknown
     */
    protected double genomeShare(CountsPerTaxid counts) {
        Double kmers = genomeKMers == null ? null : genomeKMers.get(counts.getTaxid());
        long n = counts.getDbKMers();
        return kmers == null || n <= 0 ? Double.NaN : Math.min(1, kmers / n);
    }

    @Override
    public void printMatchResult(MatchingResult res, PrintStream out) {
        k = res.getK();
        for (CountsPerTaxid counts : res.getTaxid2Stats().values()) {
            if (counts instanceof GDistCountsPerTaxid) {
                setColumns((GDistCountsPerTaxid) counts);
            }
        }
        super.printMatchResult(res, out);
    }

    // The columns gdist adds are the annotated getters of GDistCountsPerTaxid.
    @Override
    protected Class<? extends CountsPerTaxid> getCountsClass() {
        return GDistCountsPerTaxid.class;
    }

    /**
     * Sets on the counts of a node what the columns gdist adds are computed from: the measures of its
     * genome distribution, the larger part of the split of its hits and the fit of the topic model.
     *
     * @param counts the counts
     */
    protected void setColumns(GDistCountsPerTaxid counts) {
        long[] histogram = counts.getHistogram();
        long[] expected = histogram == null ? null : counts.getExpected();
        GDistEntropy entropy = expected == null ? null : new GDistEntropy(histogram, expected);
        double share = genomeShare(counts);
        NodeSplit.Split split = counts.getPos() == 0 ? null : nodeSplit.split(counts, share);
        counts.setReport(new GDistNodeReport(entropy, rhoParts, split == null ? null : split.getLarger(), share, k,
                fit));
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
}
