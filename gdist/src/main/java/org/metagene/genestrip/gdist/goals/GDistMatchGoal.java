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
