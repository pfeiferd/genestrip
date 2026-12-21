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
    @MDDescription("The number of parts the histogram of a data or genome node is coarsened to for the column `genome distribution rho` of `gdmatch`: `1 / sum_j (p_j^2 / pi_j)`, with `p_j` the share of the reads in part `j` of the coarsened histogram and `pi_j` the share of the node's *k*-mers there. Part `b` of `gd.bins` falls into part `b * gd.rhoParts / gd.bins`, so the parts stay equal where `gd.rhoParts` divides `gd.bins`. A few reads cannot cover more parts than they are, so the number of parts sets how many reads a genome needs to reach a given `rho`: about `rho` times the parts its *k*-mers cover. Values above `gd.bins` are taken as `gd.bins`.")
    GD_RHO_PARTS("gd.rhoParts", new ConfigParamInfo.IntConfigParamInfo(1, GDistPositions.MAX_BINS, 24),
            GDistGoalKey.GD_MATCH, GDistGoalKey.GDFT_MATCH),
    /** The genomes matched as if they had not been entered. */
    @MDDescription("The tax ids of genome or data nodes that `gdmatch` matches as if the database had been built without them, separated by commas; none by default. As the update reads every genome of the RefSeq category, entered or not, a genome that is not entered leaves the *k*-mers it shares where they are. What it alone brought in is left out: every hit at its own node, and a hit at its parent where the *k*-mer index of FT (`kmerindexbloom`, on the database of Genestrip) has no child but held-out ones carrying the *k*-mer. Genomes that are not entered may carry it as well. Higher up the hits are kept. The index is built for this if it is not there; its nodes are those of `refinementPositions`. Only `gdmatch` supports it. As `gdmatch` matches only the keys whose CSV file is missing, a changed list needs other keys or the old files removed.")
    GD_HOLD_OUT("gd.holdOut", new ConfigParamInfo.StringConfigParamInfo(""), GDistGoalKey.GD_MATCHRES, GDistGoalKey.GD_MATCH),
    /** The most genomes gdjaccard computes a field for. */
    @MDDescription("The most genomes `gdjaccard` computes a Jaccard field for. The field holds five bytes per pair of genomes, about 250 MB for 10000 genomes; with more genomes than this the goal fails instead.")
    GD_JACCARD_MAX_GENOMES("gd.jaccardMaxGenomes", new ConfigParamInfo.IntConfigParamInfo(2, 60000, 10000),
            GDistGoalKey.GD_JACCARD),
    /** The least Jaccard index of a pair gdjaccardcsv writes. */
    @MDDescription("The least Jaccard index of a pair of genomes that `gdjaccardcsv` writes.")
    GD_JACCARD_CSV_MIN("gd.jaccardCSVMin", new ConfigParamInfo.DoubleConfigParamInfo(0, 1, 0),
            GDistGoalKey.GD_JACCARD_CSV),

    /** The number of primer pairs the goal primer writes per tax id. */
    @MDDescription("The number of primer pairs the goal `primer` writes per tax id: the best rated ones whose amplicons do not overlap.")
    PRIMER_COUNT("primerCount", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 10), GDistGoalKey.PRIMER),
    /** The minimum amplicon length of a primer pair. */
    @MDDescription("The minimum length of the amplicon of a primer pair found by the goal `primer`, primers included.")
    PRIMER_MIN_AMPLICON("primerMinAmplicon", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 80), GDistGoalKey.PRIMER),
    /** The maximum amplicon length of a primer pair. */
    @MDDescription("The maximum length of the amplicon of a primer pair found by the goal `primer`, primers included. "
            + "The genome is searched in one pass with a window of this length.")
    PRIMER_MAX_AMPLICON("primerMaxAmplicon", new ConfigParamInfo.IntConfigParamInfo(1, Integer.MAX_VALUE, 300), GDistGoalKey.PRIMER),
    /** The largest penalty a single primer may have. */
    @MDDescription("The largest penalty a single primer may have to be considered by the goal `primer`. A penalty of 0 "
            + "meets every rule; see the goal for the rules and their penalties. A higher value finds pairs in more places "
            + "at the price of worse primers and a longer search.")
    PRIMER_MAX_PENALTY("primerMaxPenalty", new ConfigParamInfo.DoubleConfigParamInfo(0, Double.MAX_VALUE, 1), GDistGoalKey.PRIMER),
    /** The number of bases at a primer's 3' end that must match for a site in another genome. */
    @MDDescription("The number of bases at a primer's 3' end that must match exactly for the goal `primer` to count a site in another "
            + "genome where the primer could bind. Mismatches at the 3' end prevent the extension best, so the check starts there.")
    PRIMER_THREE_PRIME_ANCHOR("primerThreePrimeAnchor", new ConfigParamInfo.IntConfigParamInfo(1, 31, 12), GDistGoalKey.PRIMER),
    /** The most mismatches of a whole primer at a site in another genome. */
    @MDDescription("The most mismatches of a whole primer, its 3' anchor included, for the goal `primer` to count a site in another "
            + "genome where the primer could bind.")
    PRIMER_MAX_MISMATCHES("primerMaxMismatches", new ConfigParamInfo.IntConfigParamInfo(0, 31, 6), GDistGoalKey.PRIMER);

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
