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
    @MDDescription("Read the genomes of the database's data and genome nodes once, count their bases per contig and lay out where each contig starts in its genome: the contigs of a genome in the order of their accessions. For a data node only one genome is laid out: its reference genome according to RefSeq's assembly summary, and where it has none, its longest genome. A complete assembly counts as one genome, chromosomes and plasmids together. No *k*-mers are formed in this pass.")
    GD_LAYOUT("gdlayout"),
    /** Determines, per stored k-mer of a data or genome node, its part of the genome. */
    @MDDescription("Read the genomes a second time and record, for every *k*-mer stored at a data or genome node, the part of the genome (out of `gd.bins`) its first base lies in. Only the genomes laid out by `gdlayout` form *k*-mers.")
    GD_POSITIONS("gdpositions"),
    /** Adds the positions to the database file. */
    @MDDescription("Add the positions of `gdpositions` to the database file as the entry `gdist.ser`. The database is not built anew; an existing database gets the entry added.")
    GD_DB("gddb", true),
    /** Loads the positions from the database file. */
    @MDDescription("Load the positions of `gddb` from the database file.")
    LOAD_GD("loadgd"),
    /** Matches the fastq files and records, per read, the part of the genome of its most specific k-mer. */
    @MDDescription("Match like `match` and record, per read classified at a data or genome node or above one, the part of the genome its most specific *k*-mer lies in.")
    GD_MATCHRES("gdmatchres"),
    /** Writes the match results and the histograms. */
    @MDDescription("Write the CSV file of `match` with one more column, `genome distribution`: for a data or genome node with reads, the reads per part of its genome as `[c1,c2,...]`.")
    GD_MATCH("gdmatch", true),

    /** Takes the positions for the FT database over from {@link #GD_DB}, or has them computed. */
    @MDDescription("Take the positions for the Genestrip-FT database over from the database file of `gddb` if it holds them already, since the FT update keeps every *k*-mer at its store index; otherwise compute them on the database of Genestrip via `gdpositions`.")
    GDFT_TAKEOVER("gdfttakeover"),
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
    GDFT_MATCH("gdftmatch", true);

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
