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

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.make.ConfigKey;
import org.metagene.genestrip.make.ConfigParamInfo;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The configuration keys of the genome distribution extension (gdist).
 */
public enum GDistConfigKey implements ConfigKey {
    /** The number of equal parts a genome is divided into. */
    @MDDescription("The number of equal parts a genome is divided into for the histograms of `gdmatch`. A *k*-mer's part is stored in one byte per stored *k*-mer, which holds up to 254 parts. The default 240 is close to that and divides into 120, 80, 60, 48, 40, 30, 24, 20, 16, 15, 12, 10, 8, 6, 5, 4, 3 or 2 parts, so the histograms can be coarsened evenly. Changing it needs `gddb` to run again.")
    GD_BINS("gd.bins", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 240),
            GDistGoalKey.GD_POSITIONS, GDistGoalKey.GD_DB, GDistGoalKey.GDFT_TAKEOVER, GDistGoalKey.GDFT_DB);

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
