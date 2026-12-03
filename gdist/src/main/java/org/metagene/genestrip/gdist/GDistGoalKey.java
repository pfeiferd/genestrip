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

import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.MDDescription;

/**
 * The goals of the genome distribution extension (gdist): where in their genomes the *k*-mers of
 * classified reads lie, as a histogram over equal parts of the genome, per data and genome node. The
 * goals with the prefix {@code gdft} do the same for the FT database; its positions are those of the
 * database of Genestrip.
 */
public enum GDistGoalKey implements GoalKey {
    /** Reads the genomes once and lays out, per genome that defines positions, where its contigs start. */
    @MDDescription("Read the genomes of the database's data and genome nodes once, count their bases per contig and lay out where each contig starts in its genome: the contigs of a genome in the order of their accessions. For a data node only one genome is laid out: its reference genome according to RefSeq's assembly summary, and where it has none, its longest genome. A complete assembly counts as one genome, chromosomes and plasmids together. No *k*-mers are formed in this pass. Only made if `gd.positions` is on.")
    GD_LAYOUT("gdlayout"),
    /** The pass over the genomes that computes the positions and the rows of the topic model, as configured. */
    @MDDescription("Read the genomes against the database, once, and compute what `gd.positions` and `gd.topicRows` ask for. Positions: for every *k*-mer stored at a data or genome node, the part of the genome (out of `gd.bins`) its first base lies in, recorded from the genomes laid out by `gdlayout`; and from them, per data or genome node, its *k*-mers per part. Rows of the topic model: for every genome the update of the database considered, by `refseq.updateScope`, how many of its *k*-mers the database holds at each node. With the rows off only the genomes laid out by `gdlayout` form *k*-mers; with them on every genome in the update's scope does, as in the update.")
    GD_COMPUTE("gdcompute"),
    /** Adds the positions and rows to the database file. */
    @MDDescription("Add what `gdcompute` computed to the database file: the positions as the entry `gdist.ser`, the *k*-mers per part as `gdist-parts.ser` and the rows of the topic model as `gdist-rows.ser`. The database is not built anew; an existing database gets the entries added. Made once the file holds the entries `gd.positions` and `gd.topicRows` ask for; with both off it does nothing.")
    GD_DB("gddb", true),
    /** Loads the positions from the database file. */
    @MDDescription("Load the positions of `gddb` and the *k*-mers per part from the database file.")
    LOAD_GD("loadgd"),
    /** Matches the fastq files and records, per read, the part of the genome of its most specific k-mer. */
    @MDDescription("Match like `match` and record, per read classified at a data or genome node or above one, the part of the genome its most specific *k*-mer lies in.")
    GD_MATCHRES("gdmatchres"),
    /** Writes the match results, the histograms and how evenly they spread. */
    @MDDescription("Write the CSV file of `match` with more columns, for each node the genome distribution is measured at (`gd.rank`). `genome distribution`: for such a node with reads, the reads per part of its genome as `[c1,c2,...]`. `genome distribution entropy ratio`: `exp(H - E[H])`, with `H` the entropy of that histogram and `E[H]` the entropy expected for as many reads drawn from the node's *k*-mers per part; about one where the reads spread over the genome as its *k*-mers do, small where they cluster in a few parts. `genome distribution p-value`: the p-value of the G-test of the histogram against the node's *k*-mers per part, an approximation that wants about five reads per part. `genome distribution rho`: `exp(H - H(pi))` on the histogram coarsened to `gd.rhoParts` parts, with `H(pi)` the entropy of the node's *k*-mers over those parts; not corrected for the number of reads, so small for a few reads as for reads that cluster, and close to one for many reads spread as the *k*-mers are. `species genome`: the tax id of the node the genome measured on is from. `species evo distance`, `species evo distance low`, `species evo distance high`: the evolutionary distance of the sample from that genome with its confidence interval (`sharedFractionConfidence`), estimated as `evo distance` is but over the *k*-mers of that genome at or below the node; with `kmerHitCounterBits=2` by Chao's estimate.")
    GD_MATCH("gdmatch", true),
    /** Writes the database information with the node each species' genome is from. */
    @MDDescription("Write the CSV file of `dbinfo` with one more column, `species genome`: for a node the genome distribution is measured at (`gd.rank`), the tax id of the node the genome laid out for it is from --- its genome node, or the data node of its taxon, as precisely as the database knows it.")
    GD_DBINFO("gddbinfo", true),

    /** As {@link #GD_COMPUTE}, for the FT database, taking the positions over where it can. */
    @MDDescription("As `gdcompute`, for the Genestrip-FT database. The positions are taken over from the database file of `gddb` if it holds them, since the FT update keeps every *k*-mer at its store index; otherwise they are computed: in this goal's pass if it reads the genomes anyway for the rows, else by `gdcompute` on the database of Genestrip. The *k*-mers per part and the rows of the topic model are always computed on the FT database, as its update moves *k*-mers to other nodes.")
    GDFT_COMPUTE("gdftcompute"),
    /** As {@link #GD_DB}, for the FT database. */
    @MDDescription("As `gddb`, for the Genestrip-FT database.")
    GDFT_DB("gdftdb", true),
    /** As {@link #LOAD_GD}, for the FT database. */
    @MDDescription("As `loadgd`, for the Genestrip-FT database.")
    LOAD_GDFT("loadgdft"),
    /** As {@link #GD_MATCHRES}, for the FT database. */
    @MDDescription("As `gdmatchres`, with the Genestrip-FT database.")
    GDFT_MATCHRES("gdftmatchres"),
    /** As {@link #GD_MATCH}, for the FT database. */
    @MDDescription("As `gdmatch`, with the Genestrip-FT database.")
    GDFT_MATCH("gdftmatch", true),
    /** As {@link #GD_DBINFO}, for the FT database. */
    @MDDescription("As `gddbinfo`, for the Genestrip-FT database.")
    GDFT_DBINFO("gdftdbinfo", true);

    private final String name;
    private final boolean forUser;

    GDistGoalKey(String name) {
        this(name, false);
    }

    GDistGoalKey(String name, boolean forUser) {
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
     * Prints a Markdown table listing the gdist goals with their user flag and descriptions.
     *
     * @param ps the stream the Markdown table is written to
     */
    public static void printGoalInfo(PrintStream ps) {
        ps.println("|Name|User Goal|Description|");
        ps.println("|-|-|-|");
        for (GDistGoalKey goalKey : GDistGoalKey.values()) {
            ps.print("|`");
            ps.print(goalKey.getName());
            ps.print("`|");
            ps.print(goalKey.isForUser() ? "X" : "");
            ps.print('|');
            try {
                for (Annotation annotation : GDistGoalKey.class.getField(goalKey.name()).getAnnotations()) {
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
