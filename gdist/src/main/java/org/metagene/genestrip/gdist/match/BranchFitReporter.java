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

import java.io.PrintStream;
import java.util.Locale;

import org.metagene.genestrip.gdist.fit.BranchFit;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Writes the report of {@code dbinfo} with the fitted branch lengths beside the stored k-mers: the same
 * columns in the same order, so that the file reads as a database report does, and five more for what the
 * fit of the distances says about each branch. The two belong side by side --- many k-mers and a short
 * branch mean something other than few k-mers and a long one.
 * <p>
 * A node the fit does not reach, having no genome below it, keeps the columns empty rather than being
 * left out: what the fit cannot speak about is then visible instead of missing.
 */
public class BranchFitReporter extends ResultReporter {
    private final BranchFit fit;

    /**
     * Creates the reporter.
     *
     * @param fit the fit, its lengths and residuals computed
     */
    public BranchFitReporter(BranchFit fit) {
        this.fit = fit;
    }

    @Override
    protected void printStoreHeaderEnd(PrintStream out) {
        out.print("chain;branch length;depth;pairs;rms residual;");
    }

    @Override
    protected void printStoreRowEnd(SmallTaxIdNode node, PrintStream out) {
        if (node == null) {
            // The total row: what the fit as a whole came to.
            out.print(fit.getUnknowns());
            out.print(";;;");
            out.print(fit.getPairs());
            out.print(';');
            out.print(String.format(Locale.US, "%.6g", fit.getResidual()));
            out.print(';');
            return;
        }
        long pairs = fit.getPairs(node);
        if (node == fit.getRoot() || (pairs == 0 && fit.getChainLength(node) == 0)) {
            out.print(";;;;;");
            return;
        }
        out.print(fit.getChainLength(node));
        out.print(';');
        // The length belongs to the chain of edges the distances cannot tell apart, so it is written at
        // one edge of the chain only.
        if (fit.isChainRepresentative(node)) {
            out.print(String.format(Locale.US, "%.6g", fit.getLength(node)));
        }
        out.print(';');
        if (fit.isDepthDetermined(node)) {
            out.print(String.format(Locale.US, "%.6g", fit.getDepth(node)));
        }
        out.print(';');
        out.print(pairs);
        out.print(';');
        if (pairs > 0) {
            out.print(String.format(Locale.US, "%.6g", fit.getResidual(node)));
        }
        out.print(';');
    }
}
