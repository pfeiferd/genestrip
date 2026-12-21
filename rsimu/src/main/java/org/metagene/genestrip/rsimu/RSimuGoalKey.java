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

import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The goals of the read simulation (rsimu): samples of simulated reads of known content.
 */
public enum RSimuGoalKey implements GoalKey {
    /** Draws the reads of the samples of the plan. */
    /** Writes the genomes of the plan to files. */
    @MDDescription("Write the genomes of the sample plan `rs.plan` to FASTA files in the project's directory `rsimu`, one per genome node, out of the files the database was built from: the RefSeq release and the additional fasta files. One pass reads them all, and only if a file is missing.")
    RS_GENOMES("rsgenomes", false),
    @MDDescription("Draw the reads of the samples of the plan file `rs.plan` and write one FASTQ file per sample to the project's `fastq` directory and, per sample, a CSV file of what was drawn from each genome to `csv`. A line of the plan is `sample;taxon;depth;holdOut`. The taxon is a node of the database: a genome node stands for its genome, any other node for every genome node below it, all in the same sample. The depth is that of each genome; `holdOut` is `yes`, the default, or `no`. Lines with the same sample add to it. The genomes come from `rsgenomes`. A read starts at a base drawn evenly over the contigs of its genome, on either strand alike, and carries the tax id of its genome node. Its length is drawn by `rs.readLength` and `rs.readLengthDev`, its errors by `rs.errorRate`: at every base an error with that chance, which is a substitution, a deletion or an insertion by the shares `rs.substitution`, `rs.deletion` and `rs.insertion`. A sample is drawn the same way for the same `rs.seed`.")
    RS_SAMPLES("rssamples", true),
    /** The fastq map of the samples. */
    @MDDescription("Map every sample of the plan to its FASTQ file of `rssamples`, for matching.")
    RS_FASTQMAP("rsfastqmap", false),
    /** Matches the samples with what their plan holds out. */
    @MDDescription("Match the samples of `rssamples` as `gdmatchres` does, each with the genomes its plan marks `holdOut=yes` taken out of the database, as `gd.holdOut` takes them out.")
    RS_MATCHRES("rsmatchres", false),
    /** Writes the match results of the samples. */
    @MDDescription("Write the CSV files of the samples' matches, with the columns of `gdmatch`, one per sample.")
    RS_MATCH("rsmatch", true);

    private final String name;
    private final boolean forUser;

    RSimuGoalKey(String name, boolean forUser) {
        this.name = name;
        this.forUser = forUser;
    }

    @Override
    public String getName() {
        return name;
    }

    @Override
    public boolean isTransClean() {
        return true;
    }

    /**
     * Returns whether the goal is meant to be invoked directly by users.
     *
     * @return whether the goal is meant to be invoked directly by users
     */
    public boolean isForUser() {
        return forUser;
    }

    @Override
    public String toString() {
        return name;
    }

    /**
     * Prints a Markdown table listing the rsimu goals with their user flag and descriptions.
     *
     * @param ps the stream the Markdown table is written to
     */
    public static void printGoalInfo(PrintStream ps) {
        ps.println("|Name|User Goal|Description|");
        ps.println("|-|-|-|");
        for (RSimuGoalKey goalKey : RSimuGoalKey.values()) {
            ps.print("|`");
            ps.print(goalKey.getName());
            ps.print("`|");
            ps.print(goalKey.isForUser() ? "X" : "");
            ps.print('|');
            try {
                for (Annotation annotation : RSimuGoalKey.class.getField(goalKey.name()).getAnnotations()) {
                    if (annotation instanceof MDDescription) {
                        ps.print(((MDDescription) annotation).value());
                        break;
                    }
                }
            } catch (NoSuchFieldException e) {
                throw new RuntimeException(e);
            }
            ps.println('|');
        }
    }
}
