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
package org.metagene.genestrip.goals;
import java.nio.charset.StandardCharsets;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.match.ResultReporter;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Writes the k-mer matching result for each fastq map key as a CSV file (via {@link ResultReporter}).
 *
 * @param <P> the project type
 */
public class MatchGoal<P extends GSProject> extends FileListGoal<P> {
    private final ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal;
    private final ObjectGoal<Map<String, MatchingResult>, P> matchResGoal;
    private final Map<File, String> fileToKeyMap;
    private ResultReporter reporter;

    /**
     * Creates the goal, wiring the fastq map and matching-result goals it reports on.
     *
     * @param project the project this goal belongs to
     * @param key the goal key identifying this goal
     * @param fastqMapGoal the goal supplying the fastq resources to match
     * @param matchResGoal the goal supplying the matching results to report
     * @param deps additional goals this goal depends on
     */
    @SafeVarargs
    public MatchGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal, ObjectGoal<Map<String, MatchingResult>, P> matchResGoal, Goal<P>... deps) {
        super(project, key, (List<File>) null, Goal.append(deps, fastqMapGoal, matchResGoal));
        this.fastqMapGoal = fastqMapGoal;
        this.matchResGoal = matchResGoal;
        fileToKeyMap = new HashMap<>();
    }

    @Override
    protected void provideFiles() {
        for (String key : fastqMapGoal.get().keySet()) {
            File matchFile = getProject().getOutputFile(getKey().getName(), key, null, GSFileType.CSV, false);
            addFile(matchFile);
            fileToKeyMap.put(matchFile, key);
        }
    }

    @Override
    protected void makeFile(File file) throws IOException {
        String key = fileToKeyMap.get(file);
        MatchingResult result = matchResGoal.get().get(key);
        try (PrintStream out = new PrintStream(StreamProvider.getOutputStreamForFile(file), false, StandardCharsets.UTF_8)) {
            getReporter(key).printMatchResult(result, out);
        }
    }

    /**
     * Returns the reporter that writes the CSV file of a fastq key. A subclass can return one that adds
     * columns (see {@link ResultReporter#printRowEnd}).
     *
     * @param key the fastq key
     * @return the reporter
     */
    protected ResultReporter getReporter(String key) {
        if (reporter == null) {
            reporter = new ResultReporter();
        }
        return reporter;
    }
}
