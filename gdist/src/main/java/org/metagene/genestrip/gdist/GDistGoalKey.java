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
    /** Reduces the fastq map to the keys whose CSV file of gdmatch is missing. */
    @MDDescription("Reduce the fastq map to the keys whose CSV file of `gdmatch` is missing, so that `gdmatchres` matches only these.")
    GD_MATCHMAP("gdmatchmap"),
    /** Matches the fastq files and records, per read, the part of the genome of its most specific k-mer. */
    @MDDescription("Match like `match` and record, per read classified at a data or genome node or above one, the part of the genome its most specific *k*-mer lies in.")
    GD_MATCHRES("gdmatchres"),
    /** Writes the match results, the histograms and how evenly they spread. */
    @MDDescription("Write the CSV file of `match` with more columns, for each node the genome distribution is measured at (`gd.rank`): the genome distribution and its measures, the split of a node's hits into a deep and a thin part with the shared fraction and evolutionary distance of the larger part, and, with `gd.topics` on, the fit of the topic model (`gdtopics`). `CSVColumns.md` of gdist describes every column.")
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
    /** As {@link #GD_MATCHMAP}, for the FT database. */
    @MDDescription("As `gdmatchmap`, for `gdftmatch`.")
    GDFT_MATCHMAP("gdftmatchmap"),
    /** As {@link #GD_MATCHRES}, for the FT database. */
    @MDDescription("As `gdmatchres`, with the Genestrip-FT database.")
    GDFT_MATCHRES("gdftmatchres"),
    /** As {@link #GD_MATCH}, for the FT database. */
    @MDDescription("As `gdmatch`, with the Genestrip-FT database.")
    GDFT_MATCH("gdftmatch", true),
    /** As {@link #GD_DBINFO}, for the FT database. */
    @MDDescription("As `gddbinfo`, for the Genestrip-FT database.")
    GDFT_DBINFO("gdftdbinfo", true),

    /** Adds the Jaccard field of the genomes to the database file. */
    @MDDescription("Compute the Jaccard field of the database of Genestrip and add it to the database file as the entry `gdist-jaccard.ser`: for every pair of genomes with a row of the topic model (`gd.topicRows`), the Jaccard index of their *k*-mer sets as far as the database holds them. No genome is read. Two genomes share *k*-mers only on the path from the node where they meet to the root. At the meeting node the shared *k*-mers come from the *k*-mer index of Genestrip-FT (goal `intersectcount`), which counts what every pair of child subtrees of a node shares at it; the counts are corrected for the false positives of the index (`ft.ftIndexBloomFilterFpp`). They are the pair's own if each of the two subtrees holds one genome; otherwise they are scaled by the share each genome has of its subtree. At the nodes above, the shared *k*-mers are estimated as the product of the two genomes' *k*-mers at the node by the *k*-mers the database holds there. A meeting node without counts is estimated in the same way.")
    GD_JACCARD("gdjaccard"),
    /** Writes the Jaccard field as a CSV file. */
    @MDDescription("Write the Jaccard field of `gdjaccard` as a CSV file, one line per pair of genomes with an index of at least `gd.jaccardCSVMin`. Beside the index, `distance` gives the evolutionary distance $1 - j^{1/k}$ of the pair. A genome is given by the tax id of the node it sits at, its index among the genomes there and the node's name. `meeting node` tells how the shared *k*-mers at the node where the two meet were arrived at: `counted`, `scaled` or `estimated`.")
    GD_JACCARD_CSV("gdjaccardcsv", true),

    /** Fit the branch lengths of the database's tree to the distances of its genomes. */
    @MDDescription("Fit the lengths of the branches of the database's tree to the evolutionary distances $1 - j^{1/k}$ of the pairs of its genomes, by non-negative least squares, and write the result as `dbinfo` writes its report --- the same columns in the same order, so that the stored *k*-mers of a node stand beside the fitted length of its branch --- with `chain`, `branch length`, `depth`, `pairs` and `rms residual` appended: the fitted length of the node's branch, its distance from the root, the number of pairs whose path crosses it and the root-mean-square residual over those pairs. A node the fit does not reach, having no genome below it, keeps those columns empty rather than being left out. The tree is not altered and nothing is clustered: what the fit asks is how well the tree accounts for the distances, and a large residual at a node is where the grouping and the *k*-mers disagree. A tree of $n$ genomes gives $n (n - 1) / 2$ distances against at most $2n - 3$ lengths, so the lengths are fitted to all of them at once. Edges no distance can tell apart - a node with a single child, or the two edges below a root of two children - are one chain of the fit, whose length is written once, at the last of its edges; `chain` says how many edges it spans. With `gd.branchFitWeighted` the pairs are weighted by how much of each was counted rather than estimated.")
    GD_BRANCH_FIT("gdbranchfit", true),

    /** Draw the database's tree with the branch lengths of gdbranchfit. */
    @MDDescription("Draw the database's tree as `svgtaxtree` does, but with the branch lengths `gdbranchfit` fits to the measured distances of the genomes in place of the distance portions estimated from the database's own counters: the indentation of a node is the fitted length of its branch, and the distance printed beside it its distance from the root. Set beside `gdjaccardtreesvg`, which draws the tree the distances imply, this draws the same distances on the tree the reference collection gives.")
    GD_BRANCH_FIT_SVG("gdbranchfitsvg", true),

    /** Estimates how many pairs gdjaccardtreequalcounts will produce. */
    @MDDescription("As `dbqualsize`, for the database of `gdjaccardtreedb`.")
    GD_JACCARD_TREE_QUALITY_SIZE("gdjaccardtreequalsize"),
    /** Counts the k-mers per taxid of the database on the estimated tree from the genomic files. */
    @MDDescription("As `dbqualcounts`, for the database of `gdjaccardtreedb`.")
    GD_JACCARD_TREE_QUALITY_COUNTS("gdjaccardtreequalcounts"),
    /** Writes the per-taxid quality metrics of the database on the estimated tree to a CSV file. */
    @MDDescription("As `dbquality`, for the database of `gdjaccardtreedb`: the *k*-mer precision and recall per tax id of the tree estimated from the distances. Measured the same way for all three trees --- `dbquality` for the database's own, `ftquality` for the refined one of Genestrip-FT and this one for the estimated one --- it compares them by what the *k*-mers say rather than by how well the same distances fit the same tree again, which is a comparison the differing numbers of free branch lengths make hard to read.")
    GD_JACCARD_TREE_QUALITY("gdjaccardtreequality", true),

    /** Place every genome on the tree of the others and write where the distances put it. */
    @MDDescription("Place every genome of the database on the tree of the others and write where its measured distances put it, one line per genome: the genome is left out, the branch lengths of what remains are fitted as in `gdbranchfit`, and the genome is then attached to the edge its own distances support --- the candidates being the edges from the nearest genome by distance up to the root, and the cost of a candidate the residual over the new genome's own pairs when its branch and the division of the candidate edge are fitted to them. The column `steps` gives the number of edges between where it was placed and where the tree has it, nought meaning the two agree. Leaving each genome out in turn measures the placement; the use is the same procedure with a genome the collection does not contain.")
    GD_PLACEMENT_CSV("gdplacementcsv", true),

    /** Estimate a tree of the genomes from the Jaccard field. */
    @MDDescription("Estimate a tree of the genomes of the database from the Jaccard field of `gdjaccard`, by agglomerative clustering with the clusterer of Genestrip-FT (`gd.jaccardTreeMethod`). The result is a tree only, without k-mers: below the root the clusters, named by the Jaccard index at which their parts merge (merges at the same index as shown become one cluster), and below them the genomes at genome nodes, named by their accession and their species. The clusterer takes time cubic in the number of genomes.")
    GD_JACCARD_TREE("gdjaccardtree"),

    /** Write true and estimated Jaccard indices of the genome pairs as a CSV file. */
    @MDDescription("For evaluation: compute the true Jaccard index of every pair of genomes at genome nodes from the fasta files of `extractrefseqfasta`, as `extractrefseqcsv` lists them, and write it as a CSV file beside the estimate of `gdjaccard`, each also as the evolutionary distance $1 - j^{1/k}$, one line per pair with either index of at least `gd.jaccardCSVMin`. A genome's *k*-mers are taken as the database takes them: canonical, with `maxDust` and `kMerSampling`, without the adapter *k*-mers. For each genome the sorted array of its *k*-mers is made and the *k*-mers of each genome after it are looked up in it, so the goal reads every genome about as often as there are genomes.")
    GD_TRUE_JACCARD_CSV("gdtruejaccardcsv", true),

    /** Counts the exact Jaccard index of every pair of genomes, in memory. */
    @MDDescription("For evaluation: count the exact Jaccard index of every pair of genomes at genome nodes, by reading every genome against every other, and hold it in memory. `gdtruejaccardcsv` writes it beside the estimate of `gdjaccard`, and with `gd.exactJaccard` the tree of `gdjaccardtree` and the fits of `gdbranchfit` and `gdplacementcsv` take it in place of the estimate. It is counted once however many of them ask for it.")
    GD_TRUE_JACCARD("gdtruejaccard"),

    /** Give the clusters of gdjaccardtree back the taxa of the database's tree. */
    @MDDescription("Give the clusters of `gdjaccardtree` back the taxa of the database's tree as far as possible: each node becomes the smallest taxon of the old tree holding all its genomes, with its name and rank and the taxon's tax id with `000` in front. Above it come, as a chain, the taxa above it in the old tree that hold the same genomes of the new tree. Where several nodes would become the same taxon, the top one does, and those below it are left with `no rank`, keeping their names. The genomes stay as they are.")
    GD_JACCARD_RANK_TREE("gdjaccardranktree"),

    /** Draw the tree of gdjaccardranktree as an SVG file. */
    @MDDescription("Draw the tree of `gdjaccardranktree` as an SVG file, as `svgtaxtree` draws the taxonomy, with its settings; the tree has no *k*-mers, so the nodes show none.")
    GD_JACCARD_TREE_SVG("gdjaccardtreesvg", true),

    /** Build a database on the tree of gdjaccardranktree. */
    @MDDescription("Build a database on the tree of `gdjaccardranktree`: read the genomes again as the update of Genestrip does and put each *k*-mer at the lowest common ancestor, in the new tree, of the genomes carrying it. A genome of the database stands for itself, any other genome for the lowest node holding all genomes of the database below its nearest ancestor in the database's tree, or for that ancestor's node in the chain above it, if `gdjaccardranktree` made one.")
    GD_JACCARD_TREE_UPDATE("gdjaccardtreeupdate"),

    /** Store the database of gdjaccardtreeupdate. */
    @MDDescription("Store the database of `gdjaccardtreeupdate`.")
    GD_JACCARD_TREE_DB("gdjaccardtreedb", true),

    /** Load the database of gdjaccardtreedb. */
    @MDDescription("Load the database of `gdjaccardtreedb`.")
    LOAD_GD_JACCARD_TREE_DB("loadgdjaccardtreedb"),

    /** Draw the database of gdjaccardtreedb as an SVG file. */
    @MDDescription("Draw the tree of the database of `gdjaccardtreedb` as an SVG file, with its *k*-mers per node, as `svgtaxtree` draws the database of Genestrip, with its settings.")
    GD_JACCARD_TREE_DB_SVG("gdjaccardtreedbsvg", true),

    /** Fit the topic model to the match results of gdmatchres. */
    @MDDescription("Fit the topic model with binomial channels to the match result of every key that `gdmatchres` matched. A topic is a genome at a genome node or the unknown member of an inner node of the taxonomy, not of a node Genestrip-FT inserts. A topic is admitted where the sample has hits at its node, for an unknown member at its level: the node and the inserted nodes below it down to the next taxa. The input per node is what `gdmatch` writes as `kmers`, `unique kmers`, `kmers hit once`, `kmers hit twice`, `db kmers`, `genome distribution rho` and `kmers mean error`; from the database file come the rows of the topic model (`gd.topicRows`) and the Jaccard field of `gdjaccard`. It needs genome nodes (`genomeNodes`) and `kmerHitCounterBits=2`. With `gd.topics` on, `gdmatch` writes the fit.")
    GD_TOPICS("gdtopics"),

    /** As gdtopics, for gdftmatchres. */
    @MDDescription("As `gdtopics`, for the match results of `gdftmatchres` and the rows of the Genestrip-FT database. The Jaccard field is that of `gdjaccard`, as the genomes are the same. With `gd.topics` on, `gdftmatch` writes the fit.")
    GDFT_TOPICS("gdfttopics"),

    /** Finds PCR primer pairs for the requested tax ids, from their genomes and the database. */
    @MDDescription("Find PCR primer pairs for the tax ids of `taxids` or `-tx`, in memory. The genomes of the project's taxa are "
            + "read once more, and every *k*-mer of a genome of such a tax id is looked up in the database: it is specific to the tax id "
            + "if the database files it there, or, with the suffix `+`, there or below, as for `db2fastq`. Without tax ids, the pairs are "
            + "for the project's taxa as a whole, as `db2fastq` then writes the whole database.")
    PRIMER_PAIRS("primerpairs"),
    /** Writes fastq files of primer pairs, a fixed number per tax id. */
    @MDDescription("Write PCR primer pairs for the tax ids of `taxids` or `-tx`, the `primerCount` best per tax id, as found by the "
            + "goal `primerpairs`. Both primers of a pair are *k*-mers specific to the tax id according to the database, the forward primer "
            + "as it stands on a contig of the tax id's genome and the reverse primer as the reverse complement of the contig downstream, "
            + "with an amplicon between `primerMinAmplicon` and `primerMaxAmplicon` bases. A primer is rated by the usual rules of primer "
            + "design: GC content within 40 to 60 %, a GC clamp at the 3' end, no runs of four or more equal bases, no dinucleotide "
            + "repeats and little self-complementarity, the least at the 3' end; it is considered if its penalty is at most "
            + "`primerMaxPenalty`. A pair adds half a point per degree of difference between the melting temperatures of its primers "
            + "and a penalty for the primers pairing with each other. Of the pairs whose reverse primer starts within one stretch of "
            + "`primerMaxAmplicon` bases only the best is kept. A second pass over the genomes counts where the candidates' primers "
            + "occur, on either strand, and the products any two sites would yield, facing each other at most 3000 bases apart: "
            + "a product of another length than the amplicon is off target and costs ten points, each site of a primer beyond those "
            + "of the target products half a point. The same pass reads every other genome the database's update read and looks "
            + "for sites where a primer could bind despite mismatches: its last `primerThreePrimeAnchor` bases exact and at most "
            + "`primerMaxMismatches` mismatches in all. Each product the pair would yield in such a genome costs twenty points, "
            + "each such site one, up to ten. Of the chosen pairs no two amplicons overlap while there are "
            + "enough others. Each pair is written as two reads, forward and reverse, whose descriptions give the pair's number and "
            + "penalty, the primer's penalty, GC content and melting temperature (nearest-neighbor, SantaLucia 1998, 50 mM Na+, "
            + "50 nM oligo), the amplicon length, the contig, the position, the primer's number of sites and the pair's products "
            + "and off-target products, and the sites, products and fewest mismatches in other genomes. The files are named "
            + "`<project_name>_primer_<taxid>.fastq`, uncompressed whatever `gzipFastqOutput` says. Specificity is checked only with respect to the "
            + "genomes the database's update read; nothing is known of other species or of other individuals, "
            + "so the pairs are candidates to be checked further.")
    PRIMER("primer", true);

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
