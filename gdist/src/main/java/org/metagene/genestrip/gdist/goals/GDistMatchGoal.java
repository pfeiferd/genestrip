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
import org.metagene.genestrip.goals.MatchGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;

import java.util.Map;

/**
 * Writes, per fastq key, the CSV file of {@code match} through a {@link GDistReporter}, that is with the
 * histograms of the {@link GDistCountsPerTaxid} in one more column.
 *
 * @param <P> the project type
 */
public class GDistMatchGoal<P extends GSProject> extends MatchGoal<P> {
    private final ObjectGoal<Map<String, MatchingResult>, P> matchResGoal;
    private final GDistReporter reporter;

    /**
     * Creates the goal; see {@link MatchGoal#MatchGoal}.
     *
     * @param project      the project
     * @param key          the key of the goal
     * @param fastqMapGoal the goal of the fastq map
     * @param matchResGoal the goal of the match results
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public GDistMatchGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                          ObjectGoal<Map<String, MatchingResult>, P> matchResGoal, Goal<P>... deps) {
        super(project, key, fastqMapGoal, matchResGoal, deps);
        this.matchResGoal = matchResGoal;
        reporter = new GDistReporter(project.intConfigValue(GDistConfigKey.GD_RHO_PARTS));
    }

    @Override
    protected ResultReporter getReporter(String key) {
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
