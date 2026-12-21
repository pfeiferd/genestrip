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
package org.metagene.genestrip.rsimu.goals;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.sim.SamplePlan;

/**
 * Reads the sample plan of {@link RSimuConfigKey#RS_PLAN}, for the goals of rsimu that work on it.
 *
 * @param <P> the project type
 */
public class RSimuPlanGoal<P extends GSProject> extends ObjectGoal<SamplePlan, P> {
    /**
     * Creates the goal.
     *
     * @param project the project
     * @param key     the goal key
     * @param deps    further goals this goal depends on
     */
    @SafeVarargs
    public RSimuPlanGoal(P project, GoalKey key, Goal<P>... deps) {
        super(project, key, deps);
    }

    @Override
    protected void doMakeThis() {
        try {
            set(readPlan(getPlanFile()));
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * Returns the plan file: {@link RSimuConfigKey#RS_PLAN}, relative to the project directory unless
     * absolute.
     *
     * @return the file
     */
    public File getPlanFile() {
        File f = new File(stringConfigValue(RSimuConfigKey.RS_PLAN));
        return f.isAbsolute() ? f : new File(getProject().getProjectDir(), f.getPath());
    }

    /**
     * Reads a plan file: lines {@code sample;taxon;depth;holdOut} (see {@link SamplePlan}).
     *
     * @param file the file, gzipped or not
     * @return the plan
     * @throws IOException if reading fails
     */
    protected SamplePlan readPlan(File file) throws IOException {
        Map<String, List<SamplePlan.Line>> res = new LinkedHashMap<>();
        try (BufferedReader reader = new BufferedReader(
                new InputStreamReader(StreamProvider.getInputStreamForFile(file), StandardCharsets.UTF_8))) {
            String text;
            int no = 0;
            while ((text = reader.readLine()) != null) {
                no++;
                text = text.trim();
                if (text.isEmpty() || text.startsWith("#")) {
                    continue;
                }
                String[] parts = text.split(";", -1);
                if (parts.length < 3) {
                    throw new IllegalArgumentException(
                            "Line " + no + " of " + file + " has not sample, taxon and depth: " + text);
                }
                boolean holdOut = true;
                if (parts.length > 3 && !parts[3].trim().isEmpty()) {
                    String h = parts[3].trim().toLowerCase();
                    if (h.equals("no") || h.equals("false")) {
                        holdOut = false;
                    } else if (!h.equals("yes") && !h.equals("true")) {
                        throw new IllegalArgumentException(
                                "Line " + no + " of " + file + " has neither yes nor no for holding out: " + text);
                    }
                }
                res.computeIfAbsent(parts[0].trim(), s -> new ArrayList<>())
                        .add(new SamplePlan.Line(parts[1].trim(), Double.parseDouble(parts[2].trim()), holdOut));
            }
        }
        return new SamplePlan(res);
    }
}
