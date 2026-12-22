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
    /** Extracts the contigs of the genomes of the plan. */
    @MDDescription("Extract the contigs of the genomes of the plan, as `extractrefseqfasta` does for all of a database's, each to a file of its own in the project's `fasta` directory.")
    RS_EXTRACT("rsextract", false),
    /** Reads the sample plan. */
    @MDDescription("Read the sample plan `rs.plan`.")
    RS_PLAN("rsplan", false),
    @MDDescription("Draw the reads of the samples of the plan file `rs.plan` and write one FASTQ file per sample to the project's `fastq` directory and, per sample, a CSV file of what was drawn from each genome to `csv`. A line of the plan is `sample;taxon;depth;holdOut`. The taxon is a node of the database: a genome node stands for its genome, any other node for every genome node below it, all in the same sample. The depth is that of each genome; `holdOut` is `yes`, the default, or `no`. Lines with the same sample add to it. The genomes are the contigs `rsextract` writes to the project's `fasta` directory. A read starts at a base drawn evenly over the contigs of its genome, on either strand alike, and carries the tax id of its genome node. Its length is drawn by `rs.readLength` and `rs.readLengthDev`, its errors by `rs.errorRate`: at every base an error with that chance, which is a substitution, a deletion or an insertion by the shares `rs.substitution`, `rs.deletion` and `rs.insertion`. A sample is drawn the same way for the same `rs.seed`. Beside them it writes the fastq map of the samples, `<project>_rssamples_<plan>.txt` in `fastq`, which the project reads as its fastq map unless one is given.")
    RS_SAMPLES("rssamples", true),
    /** Finds the carriers of the k-mers of the held-out genomes. */
    @MDDescription("Find, for every *k*-mer of a genome the plan holds out, the nodes of the genomes that carry it, as the update of the database places them, in one pass over the files the database was built from. `rsmatch` places the *k*-mer from them as a database built without the held-out genomes would. Made only with `rs.holdOutExact`.")
    RS_CARRIERS("rscarriers", false),
    /** The fastq map of the samples. */
    @MDDescription("The fastq map of the samples of `rssamples`, read from its map file as Genestrip reads a fastq map file; it makes `rssamples` first.")
    RS_FASTQ_MAP("rsfastqmap", false),
    /** The fastq map of the samples as matching takes it. */
    @MDDescription("The fastq map of `rsfastqmap` as matching takes it, as `fastqmaptransform` does for `fastqmap`.")
    RS_FASTQ_MAP_TRANSFORM("rsfastqmaptransform", false),
    /** Matches the samples with what their plan holds out. */
    @MDDescription("Match the samples of `rssamples`, read through the fastq map of Genestrip, as `gdmatchres` does, each with the genomes its plan marks `holdOut=yes` taken out of the database. A key that is no sample of the plan is matched as `gdmatchres` matches it.")
    RS_MATCHRES("rsmatchres", false),
    /** Measures the share of the k-mers changed in one base that the database stores. */
    @MDDescription("Measure, for every genome of every sample of the plan, the share `sigma` of its *k*-mers changed in one base that the database stores: every *k*-mer of the genome (every `rs.sigmaStep`-th) changed at every position to each other base and looked up, in the database as the sample sees it, without the genomes it holds out. A sequencing error that changes one base of a *k*-mer gives a hit with this chance. One CSV file per sample, one row per genome.")
    RS_SIGMA("rssigma", true),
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
