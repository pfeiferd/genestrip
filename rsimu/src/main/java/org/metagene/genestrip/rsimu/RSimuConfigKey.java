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
package org.metagene.genestrip.rsimu;

import java.io.PrintStream;
import java.lang.annotation.Annotation;

import org.metagene.genestrip.make.ConfigKey;
import org.metagene.genestrip.make.ConfigParamInfo;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The configuration keys of the read simulation (rsimu).
 */
public enum RSimuConfigKey implements ConfigKey {
    /** The plan of the samples. */
    @MDDescription("The plan file of `rssamples`, relative to the project directory unless absolute. One line per entry of a sample: `sample;taxon;depth;holdOut`, separated by semicolons. `taxon` is a node of the database: a genome node for its genome, any other node for all genome nodes below it, in the same sample; this needs `genomeNodes=true`. `depth` is the depth of each genome. `holdOut` is `yes` (the default) or `no`: whether the genomes are matched as if the database had been built without them. Several lines with the same sample give a sample of several genomes. Empty lines and lines starting with `#` are skipped.")
    RS_PLAN("plan", new ConfigParamInfo.StringConfigParamInfo("rsimu.txt"), RSimuGoalKey.RS_PLAN, RSimuGoalKey.RS_SAMPLES),
    /** The chance of an error at a base. */
    @MDDescription("The chance of a sequencing error at a base of a read.")
    RS_ERROR_RATE("errorRate", new ConfigParamInfo.DoubleConfigParamInfo(0, 0.5, 0), RSimuGoalKey.RS_SAMPLES),
    /** The share of the errors that replace a base. */
    @MDDescription("The share of the errors that replace a base by one of the three others. `rs.substitution`, `rs.deletion` and `rs.insertion` must sum to one.")
    RS_SUBSTITUTION("substitution", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 1), RSimuGoalKey.RS_SAMPLES),
    /** The share of the errors that leave a base out. */
    @MDDescription("The share of the errors that leave a base of the genome out of the read.")
    RS_DELETION("deletion", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0), RSimuGoalKey.RS_SAMPLES),
    /** The share of the errors that insert a base. */
    @MDDescription("The share of the errors that insert a base, drawn evenly, into the read.")
    RS_INSERTION("insertion", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0), RSimuGoalKey.RS_SAMPLES),
    /** The mean length of a read. */
    @MDDescription("The mean length of a read. A read near the end of a contig is shorter, and one shorter than a *k*-mer is drawn anew.")
    RS_READ_LENGTH("readLength", new ConfigParamInfo.IntConfigParamInfo(31, 10000000, 150), RSimuGoalKey.RS_SAMPLES),
    /** The standard deviation of the length of a read. */
    @MDDescription("The standard deviation of the length of a read, normal around `rs.readLength` and cut off below at `kMerSize`; zero for reads of one length.")
    RS_READ_LENGTH_DEV("readLengthDev", new ConfigParamInfo.DoubleConfigParamInfo(0, 10000000, 0), RSimuGoalKey.RS_SAMPLES),
    /** How held-out genomes are taken out when the samples are matched. */
    @MDDescription("How `rsmatch` takes the genomes a sample holds out of the database. `true`: exactly, as a database built without them would hold their *k*-mers; `rscarriers` reads the files the database was built from once for the carriers of their *k*-mers. `false`: from the *k*-mer index of FT (`kmerindexbloom`) alone, which drops what only they bring in and moves a *k*-mer to the one remaining child of its node that carries it, but cannot see further down; quicker where the index is there.")
    RS_HOLD_OUT_EXACT("holdOutExact", new ConfigParamInfo.BooleanConfigParamInfo(true), RSimuGoalKey.RS_MATCHRES, RSimuGoalKey.RS_MATCH),
    /** The step between the k-mers of a genome that rssigma changes. */
    @MDDescription("`rssigma` changes every *k*-mer of a genome whose start is a multiple of this step; `1` takes all.")
    RS_SIGMA_STEP("sigmaStep", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 1), RSimuGoalKey.RS_SIGMA),
    /** The seed of the random numbers. */
    @MDDescription("The seed of the random numbers. Each sample draws from a seed of its own, made from this one and its name, so a sample is the same whatever other samples the plan has.")
    RS_SEED("seed", new ConfigParamInfo.LongConfigParamInfo(Long.MIN_VALUE, Long.MAX_VALUE, 42), RSimuGoalKey.RS_SAMPLES);

    private final String name;
    private final ConfigParamInfo<?> param;
    private final GoalKey[] forGoals;

    /** The namespace of the keys, which their names are qualified with. */
    public static final String RS = "rs";

    RSimuConfigKey(String name, ConfigParamInfo<?> param, GoalKey... forGoals) {
        this(RS, name, param, forGoals);
    }

    /**
     * Creates a key in a namespace other than {@link #RS}, whose name becomes {@code prefix + "." + name},
     * or a key that carries no namespace at all.
     *
     * @param prefix   the namespace the name is qualified with, or {@code null} for a name that is taken
     *                 as it stands
     * @param name     the name within that namespace
     * @param param    the parameter descriptor
     * @param forGoals the goals the key applies to
     */
    RSimuConfigKey(String prefix, String name, ConfigParamInfo<?> param, GoalKey... forGoals) {
        this.name = prefix == null ? name : prefix + "." + name;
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
        if (forGoal == null || forGoals.length == 0) {
            return true;
        }
        for (GoalKey key : forGoals) {
            if (key.equals(forGoal)) {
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
     * Prints a Markdown table describing the rsimu configuration keys that apply to the given goal (or
     * all of them if {@code filterGoalKey} is {@code null}).
     *
     * @param ps            the stream the Markdown table is written to
     * @param filterGoalKey the goal to filter keys by, or {@code null} to include all keys
     */
    public static void printMDConfigParamInfo(PrintStream ps, GoalKey filterGoalKey) {
        ps.println("|Name|Type|Value Range|Default|Description|For Goals|");
        ps.println("|-|-|-|-|-|-|");
        for (RSimuConfigKey configKey : RSimuConfigKey.values()) {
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
                for (int i = 0; i < configKey.forGoals.length; i++) {
                    ps.print(i > 0 ? ", `" : "`");
                    ps.print(configKey.forGoals[i].getName());
                    ps.print('`');
                }
                ps.println('|');
            }
        }
    }

    private static String description(RSimuConfigKey configKey) {
        try {
            for (Annotation annotation : RSimuConfigKey.class.getField(configKey.name()).getAnnotations()) {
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
