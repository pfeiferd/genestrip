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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.match.GDistCountsPerTaxid;
import org.metagene.genestrip.gdist.match.GDistReporter;
import org.metagene.genestrip.gdist.match.ReadErrorModel;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.goals.MatchGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.io.IOException;
import java.util.HashMap;
import java.util.Map;

/**
 * Writes, per fastq key, the CSV file of {@code match} through a {@link GDistReporter}, that is with the
 * histograms of the {@link GDistCountsPerTaxid} in one more column.
 *
 * @param <P> the project type
 */
public class GDistMatchGoal<P extends GSProject> extends MatchGoal<P> {
    private final ObjectGoal<Map<String, MatchingResult>, P> matchResGoal;
    private final StoreGDistGoal<P> storeGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final GDistReporter reporter;
    private boolean genomeKMersSet;

    /**
     * Creates the goal; see {@link MatchGoal#MatchGoal}.
     *
     * @param project      the project
     * @param key          the key of the goal
     * @param fastqMapGoal the goal of the fastq map
     * @param matchResGoal the goal of the match results
     * @param storeGoal    the goal of the database file with the rows of the topic model
     * @param dbGoal       the goal loading the database, for its tax tree
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public GDistMatchGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                          ObjectGoal<Map<String, MatchingResult>, P> matchResGoal, StoreGDistGoal<P> storeGoal,
                          ObjectGoal<Database, P> dbGoal, Goal<P>... deps) {
        super(project, key, fastqMapGoal, matchResGoal, Goal.append(deps, storeGoal, dbGoal));
        this.matchResGoal = matchResGoal;
        this.storeGoal = storeGoal;
        this.dbGoal = dbGoal;
        reporter = new GDistReporter(project.intConfigValue(GDistConfigKey.GD_RHO_PARTS),
                new ReadErrorModel(project.doubleConfigValue(GDistConfigKey.GD_CONSISTENCY_MIN),
                        project.doubleConfigValue(GDistConfigKey.GD_RHO_MIN),
                        project.doubleConfigValue(GDistConfigKey.GD_CONSISTENCY_CONFIDENCE)));
    }

    /**
     * Computes, per tax id, the mean number of the node's k-mers that a genome at or below it carries,
     * from the rows of the topic model in the database file (see {@code gd.topicRows}). Each row holds a
     * genome's k-mers at the nodes of its path, from its node to the root.
     *
     * @return the mean k-mers, or {@code null} if the file has no rows
     */
    @SuppressWarnings("unchecked")
    protected Map<String, Double> computeGenomeKMers() {
        Map<String, long[][]> rows;
        try {
            rows = (Map<String, long[][]>) GDistDBFile.readEntry(storeGoal.getFile(), GDistDBFile.ROWS_ENTRY);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        if (rows == null) {
            if (getLogger().isInfoEnabled()) {
                getLogger().info("No rows of the topic model in " + storeGoal.getFile()
                        + ": the error model takes every node as carried in full by one genome.");
            }
            return null;
        }
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        Map<String, double[]> sums = new HashMap<>();
        for (Map.Entry<String, long[][]> e : rows.entrySet()) {
            SmallTaxTree.SmallTaxIdNode node = tree.getNodeByTaxId(e.getKey());
            if (node == null) {
                continue;
            }
            for (long[] row : e.getValue()) {
                SmallTaxTree.SmallTaxIdNode at = node;
                for (int d = 0; d < row.length && at != null; d++, at = at.getParent()) {
                    double[] sum = sums.computeIfAbsent(at.getTaxId(), t -> new double[2]);
                    sum[0] += row[d];
                    sum[1]++;
                }
            }
        }
        Map<String, Double> res = new HashMap<>();
        for (Map.Entry<String, double[]> e : sums.entrySet()) {
            res.put(e.getKey(), e.getValue()[0] / e.getValue()[1]);
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Genome shares for the error model from the rows of " + rows.size() + " nodes, for "
                    + res.size() + " nodes on their paths.");
        }
        return res;
    }

    @Override
    protected ResultReporter getReporter(String key) {
        if (!genomeKMersSet) {
            reporter.setGenomeKMers(computeGenomeKMers());
            genomeKMersSet = true;
        }
        if (getLogger().isInfoEnabled()) {
            long inParts = 0;
            long withoutPosition = 0;
            long ambiguous = 0;
            for (CountsPerTaxid counts : matchResGoal.get().get(key).getTaxid2Stats().values()) {
                if (counts instanceof GDistCountsPerTaxid) {
                    GDistCountsPerTaxid c = (GDistCountsPerTaxid) counts;
                    long[] histogram = c.getHistogram();
                    if (histogram != null) {
                        for (long reads : histogram) {
                            inParts += reads;
                        }
                    }
                    withoutPosition += c.getWithoutPosition();
                    ambiguous += c.getAmbiguous();
                }
            }
            getLogger().info("Reads in the genome distributions for " + key + ": " + inParts + " in the histograms, "
                    + withoutPosition + " without a position, " + ambiguous + " with an ambiguous one");
        }
        return reporter;
    }
}
