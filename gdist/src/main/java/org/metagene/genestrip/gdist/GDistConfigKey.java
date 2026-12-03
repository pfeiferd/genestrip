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
package org.metagene.genestrip.gdist;

import java.io.PrintStream;
import java.lang.annotation.Annotation;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.make.ConfigKey;
import org.metagene.genestrip.make.ConfigParamInfo;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The configuration keys of the genome distribution extension (gdist).
 */
public enum GDistConfigKey implements ConfigKey {
    /** The rank at which the genome distribution is measured. */
    @MDDescription("The rank at which the genome distribution is measured, `SPECIES` by default. One genome is laid out per node of that rank: its reference genome according to RefSeq's assembly summary among the genomes at or below the node, otherwise the longest of them. Every *k*-mer of that genome the database holds at the node or below gets a part, and a read counts in the node's histogram. Near-identical genomes leave little or nothing at their own data or genome nodes, as the update moves what they share up; at the species it is there to be measured. A data or genome node without a node of that rank above it is measured on its own. Changing it needs `gddb` to run again.")
    GD_RANK("gd.rank", new GSConfigKey.RankConfigParamInfo(Rank.SPECIES),
            GDistGoalKey.GD_LAYOUT, GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE,
            GDistGoalKey.GDFT_DB, GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH),
    /** The number of equal parts a genome is divided into. */
    @MDDescription("The number of equal parts a genome is divided into for the histograms of `gdmatch`. A *k*-mer's part is stored in one byte per stored *k*-mer, which holds up to 254 parts. The default 240 is close to that and divides into 120, 80, 60, 48, 40, 30, 24, 20, 16, 15, 12, 10, 8, 6, 5, 4, 3 or 2 parts, so the histograms can be coarsened evenly. Changing it needs `gddb` to run again.")
    GD_BINS("gd.bins", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 240),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** Whether the positions are computed and stored. */
    @MDDescription("Whether `gddb` and `gdftdb` compute and store the positions and the *k*-mers per part, which `gdmatch` and `gdftmatch` need.")
    GD_POSITIONS("gd.positions", new ConfigParamInfo.BooleanConfigParamInfo(true),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** Whether the rows of the topic model are computed and stored. */
    @MDDescription("Whether `gddb` and `gdftdb` compute and store the rows of the topic model: per genome the update considered, its *k*-mers per node of the database. It makes the pass of `gdcompute` read every genome in the update's scope and look up all its *k*-mers, as the update does; turned off, the pass forms *k*-mers only for the genomes laid out for the positions.")
    GD_TOPIC_ROWS("gd.topicRows", new ConfigParamInfo.BooleanConfigParamInfo(true),
            GDistGoalKey.GD_COMPUTE, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_COMPUTE, GDistGoalKey.GDFT_DB),
    /** The number of coarse parts the column rho of gdmatch is computed on. */
    @MDDescription("The number of parts the histogram of a data or genome node is coarsened to for the column `genome distribution rho` of `gdmatch`: `exp(H - H(pi))`, with `H` the entropy of the coarsened histogram and `H(pi)` that of the node's *k*-mers over the same parts. Part `b` of `gd.bins` falls into part `b * gd.rhoParts / gd.bins`, so the parts stay equal where `gd.rhoParts` divides `gd.bins`. A few reads cannot cover more parts than they are, so the number of parts sets how many reads a genome needs to reach a given `rho`: about `rho` times the parts its *k*-mers cover. Values above `gd.bins` are taken as `gd.bins`.")
    GD_RHO_PARTS("gd.rhoParts", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 24),
            GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH);

    private final String name;
    private final ConfigParamInfo<?> param;
    private final GoalKey[] forGoals;

    GDistConfigKey(String name, ConfigParamInfo<?> param, GoalKey... forGoals) {
        this.name = name;
        this.param = param;
        this.forGoals = forGoals;
    }

    @Override
    public String getName() {
        return name;
    }

    @Override
    public ConfigParamInfo<?> getInfo() {
        return param;
    }

    @Override
    public boolean isForGoal(GoalKey forGoal) {
        if (forGoal == null) {
            return true;
        }
        for (GoalKey key : forGoals) {
            if (forGoal.equals(key)) {
                return true;
            }
        }
        return false;
    }

    @Override
    public String toString() {
        return name;
    }

    /**
     * Prints a Markdown table describing the gdist configuration keys that apply to the given goal (or
     * all of them if {@code filterGoalKey} is {@code null}).
     *
     * @param ps            the stream the Markdown table is written to
     * @param filterGoalKey the goal to filter keys by, or {@code null} to include all keys
     */
    public static void printMDConfigParamInfo(PrintStream ps, GoalKey filterGoalKey) {
        ps.println("|Name|Type|Value Range|Default|Description|For Goals|");
        ps.println("|-|-|-|-|-|-|");
        for (GDistConfigKey configKey : GDistConfigKey.values()) {
            if (configKey.isForGoal(filterGoalKey)) {
                ps.print("|`");
                ps.print(configKey.getName());
                ps.print("`|");
                ps.print(configKey.getInfo().getTypeDescriptor());
                ps.print('|');
                ps.print(configKey.getInfo().getMDRangeDescriptor());
                ps.print("|`");
                ps.print(configKey.getInfo().getMDDefaultValue());
                ps.print("`|");
                ps.print(description(configKey));
                ps.print('|');
                if (configKey.forGoals.length == 0) {
                    ps.print("all");
                } else {
                    for (int i = 0; i < configKey.forGoals.length; i++) {
                        ps.print(i > 0 ? ", `" : "`");
                        ps.print(configKey.forGoals[i].getName());
                        ps.print('`');
                    }
                }
                ps.println('|');
            }
        }
    }

    private static String description(GDistConfigKey configKey) {
        try {
            for (Annotation annotation : GDistConfigKey.class.getField(configKey.name()).getAnnotations()) {
                if (annotation instanceof MDDescription) {
                    return ((MDDescription) annotation).value();
                }
            }
        } catch (NoSuchFieldException e) {
            throw new RuntimeException(e);
        }
        return "";
    }
}
