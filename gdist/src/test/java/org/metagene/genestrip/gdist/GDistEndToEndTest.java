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

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistData;
import org.junit.Test;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.util.CGAT;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Random;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

/**
 * Builds a small database from made-up genomes and checks the positions of gdist and the histograms
 * of a match against values computed here. Species A (E. coli) has a draft genome a1 of two contigs and
 * a shorter finished one, a2; species B (S. enterica) has one genome. The made-up genomes share no k-mers.
 */
public class GDistEndToEndTest {
    private static final int K = 31;
    private static final int BINS = 10;
    private static final String A1_C1 = "NZ_AAAA01000001.1";
    private static final String A1_C2 = "NZ_AAAA01000002.1";
    private static final String A2 = "NC_100001.1";
    // A contig of a draft that RefSeq's assembly summary marks as a reference genome (WGS master
    // AASC00000000, of another species; only the prefix is looked at).
    private static final String A2_REFERENCE = "NZ_AASC01000001.1";
    private static final String B1 = "NC_200001.1";
    // Escherichia coli and Salmonella enterica.
    private static final String A = "562";
    private static final String B = "28901";

    private final Random random = new Random(42);
    private final String a1c1 = randomSequence(3000);
    private final String a1c2 = randomSequence(2000);
    private final String a2 = randomSequence(1500);
    private final String b1 = randomSequence(2500);

    private String randomSequence(int length) {
        StringBuilder b = new StringBuilder(length);
        for (int i = 0; i < length; i++) {
            b.append("ACGT".charAt(random.nextInt(4)));
        }
        return b.toString();
    }

    private File setUp(String name, boolean genomeNodes) throws IOException {
        return setUp(name, genomeNodes, A2);
    }

    private File setUp(String name, boolean genomeNodes, String a2Accession) throws IOException {
        File base = Files.createTempDirectory("gdist").toFile();
        // The taxonomy and the RefSeq catalog the tests of core use, so that nothing is downloaded.
        Files.createSymbolicLink(new File(base, "common").toPath(), new File(commonBaseDir(), "common").getCanonicalFile().toPath());
        File project = new File(base, "projects/" + name);
        File fasta = new File(project, "fasta");
        fasta.mkdirs();
        write(new File(project, "taxids.txt"), A + "\n" + B + "\n");
        // Filled from the viral release, which is at hand and adds nothing under the two species, and
        // from the additional fastas. With refseq.filldb=false every requested taxon would be fetched from
        // Genbank instead.
        write(new File(project, "categories.txt"), "viral\n");
        write(new File(project, "config.properties"), "maxDust=-1\nkMerSize=" + K + "\n"
                + (genomeNodes ? "genomeNodes=true\n" : "dataNodes=true\n") + "gd.bins=" + BINS + "\n");
        write(new File(fasta, "a1.fa"), ">" + A1_C2 + " a1 contig 2\n" + a1c2 + "\n>" + A1_C1 + " a1 contig 1\n" + a1c1 + "\n");
        write(new File(fasta, "a2.fa"), ">" + a2Accession + " a2\n" + a2 + "\n");
        write(new File(fasta, "b1.fa"), ">" + B1 + " b1\n" + b1 + "\n");
        write(new File(project, "additional.txt"), A + " a1.fa\n" + A + " a2.fa\n" + B + " b1.fa\n");
        return base;
    }

    // The data directory of the Genestrip project, as in the tests of core.
    private static File commonBaseDir() {
        String dir = System.getProperty("maven.multiModuleProjectDirectory");
        return new File(dir != null ? new File(dir) : new File("."), "data");
    }

    private static void write(File file, String content) throws IOException {
        Files.write(file.toPath(), content.getBytes(StandardCharsets.UTF_8));
    }

    private static long kmer(String s, int start) {
        byte[] b = s.getBytes(StandardCharsets.US_ASCII);
        long straight = CGAT.kMerToLongStraight(b, start, K, null);
        long reverse = CGAT.kMerToLongReverse(b, start, K, null);
        return CGAT.standardKMer(straight, reverse);
    }

    // The part every k-mer of a contig should get, given the contig's offset and the genome's length.
    private static void assertParts(KMerStore<SmallTaxTree.SmallTaxIdNode> store, GDistPositions positions,
                                    String contig, long offset, long length, SmallTaxTree.SmallTaxIdNode leaf) {
        long[] index = new long[1];
        for (int i = 0; i + K <= contig.length(); i++) {
            SmallTaxTree.SmallTaxIdNode stored = store.getLong(kmer(contig, i), index);
            assertNotNull(stored);
            assertEquals(leaf, stored);
            assertEquals("k-mer " + i, GDistPositions.bin(offset + i, length, BINS) + 1, positions.get(index[0]));
        }
    }

    private static void assertNoParts(KMerStore<SmallTaxTree.SmallTaxIdNode> store, GDistPositions positions,
                                      String contig) {
        long[] index = new long[1];
        for (int i = 0; i + K <= contig.length(); i++) {
            assertNotNull(store.getLong(kmer(contig, i), index));
            assertEquals("k-mer " + i, GDistPositions.NONE, positions.get(index[0]));
        }
    }

    private static SmallTaxTree.SmallTaxIdNode child(SmallTaxTree tree, String taxId, Rank rank, String name) {
        SmallTaxTree.SmallTaxIdNode parent = tree.getNodeByTaxId(taxId);
        for (SmallTaxTree.SmallTaxIdNode node : tree) {
            if (node.getParent() == parent && node.getRankOrdinal() == rank.ordinal()
                    && (name == null || node.getName().contains(name))) {
                return node;
            }
        }
        return null;
    }

    // Reads of 150 bases from contig 1 and 2 of a1, starting at the given offsets.
    private File fastq(File base, int[] starts1, int[] starts2) throws IOException {
        File file = new File(base, "reads.fastq");
        try (PrintStream out = new PrintStream(file)) {
            int n = 0;
            for (int[] starts : new int[][] { starts1, starts2 }) {
                String contig = starts == starts1 ? a1c1 : a1c2;
                for (int s : starts) {
                    String read = contig.substring(s, s + 150);
                    out.println("@r" + n++);
                    out.println(read);
                    out.println("+");
                    out.println(read.replaceAll(".", "I"));
                }
            }
        }
        return file;
    }

    @Test
    public void testDataNodes() throws IOException {
        File base = setUp("gdd", false);
        int[] starts1 = { 0, 400, 2800 };
        int[] starts2 = { 100, 1500 };
        File reads = fastq(base, starts1, starts2);
        GDistProject project = new GDistProject(new GSCommon(base), "gdd", null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);

        maker.getGoal(GDistGoalKey.GD_DB).make();
        File dbFile = project.getDBFile();
        assertTrue(GDistDBFile.hasPositions(dbFile));
        GDistPositions positions = GDistDBFile.read(dbFile);
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        KMerStore<SmallTaxTree.SmallTaxIdNode> store = db.convertKMerStore();
        assertEquals(store.getEntries(), positions.getEntries());
        assertEquals(BINS, positions.getBins());

        SmallTaxTree tree = db.getTaxTree();
        SmallTaxTree.SmallTaxIdNode dataA = child(tree, A, Rank.DATA, null);
        SmallTaxTree.SmallTaxIdNode dataB = child(tree, B, Rank.DATA, null);
        assertNotNull(dataA);
        assertNotNull(dataB);
        // a1 is the longest genome of A: its contigs in the order of their accessions, although contig 2
        // comes first in its file.
        // Positions and lengths in bases.
        long l1 = a1c1.length();
        long length = l1 + a1c2.length();
        assertParts(store, positions, a1c1, 0, length, dataA);
        assertParts(store, positions, a1c2, l1, length, dataA);
        // a2 is the shorter genome of A: no positions.
        assertNoParts(store, positions, a2);
        assertParts(store, positions, b1, 0, b1.length(), dataB);
        // Per species, the node its genome was taken from: the data node, as precise as the database is.
        Map<String, String> sources = GDistDBFile.readData(dbFile, true, false).getSources();
        assertEquals(2, sources.size());
        assertEquals(dataA.getTaxId(), sources.get(A));
        assertEquals(dataB.getTaxId(), sources.get(B));

        maker.getGoal(GDistGoalKey.GD_MATCH).make();
        Map<String, String> distributions = distributions(base, "gdd", "gdmatch");
        // Only species A has reads.
        assertEquals(distributions.toString(), 1, distributions.size());
        long[] expected = new long[BINS];
        for (int s : starts1) {
            expected[GDistPositions.bin(s, length, BINS)]++;
        }
        for (int s : starts2) {
            expected[GDistPositions.bin(l1 + s, length, BINS)]++;
        }
        StringBuilder b = new StringBuilder("[");
        for (int i = 0; i < BINS; i++) {
            b.append(i > 0 ? "," : "").append(expected[i]);
        }
        // The histogram is the species' (gd.rank), not the data node's.
        assertEquals(b.append(']').toString(), distributions.get(A));

        // Cleaning removes the entry, the database stays.
        maker.getGoal(GDistGoalKey.GD_DB).clean();
        assertTrue(dbFile.exists());
        assertFalse(GDistDBFile.hasPositions(dbFile));
        maker.dumpAll();
    }

    @Test
    public void testTopicRowsAndPartsAreStored() throws IOException {
        File base = setUp("gdt", false);
        GDistProject project = new GDistProject(new GSCommon(base), "gdt", null, null,
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);

        maker.getGoal(GDistGoalKey.GD_DB).make();
        File dbFile = project.getDBFile();
        GDistData data = GDistDBFile.readData(dbFile, true, true);
        assertNotNull(data.getPositions());
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        SmallTaxTree tree = db.getTaxTree();
        String dataA = child(tree, A, Rank.DATA, null).getTaxId();
        String dataB = child(tree, B, Rank.DATA, null).getTaxId();

        // The k-mers per part, by species: those of the genome laid out, a1 for A, b1 for B.
        long kmersA1 = a1c1.length() - K + 1 + a1c2.length() - K + 1;
        long kmersA2 = a2.length() - K + 1;
        long kmersB1 = b1.length() - K + 1;
        assertEquals(2, data.getKMersPerPart().size());
        assertEquals(kmersA1, java.util.Arrays.stream(data.getKMersPerPart().get(A)).sum());
        assertEquals(kmersB1, java.util.Arrays.stream(data.getKMersPerPart().get(B)).sum());

        // The rows: every genome, laid out or not, with all its k-mers at its data node, as the made-up
        // genomes share none. The viral release is read too, but the database holds none of its k-mers.
        Map<String, long[][]> rows = data.getTopicRows();
        assertEquals(rows.keySet().toString(), new java.util.HashSet<>(java.util.Arrays.asList(dataA, dataB)),
                rows.keySet());
        java.util.Set<Long> totalsA = new java.util.HashSet<>();
        for (Map.Entry<String, long[][]> e : rows.entrySet()) {
            int pathLength = tree.getNodeByTaxId(e.getKey()).getDepth() + 1;
            for (long[] row : e.getValue()) {
                assertEquals(pathLength, row.length);
                long total = java.util.Arrays.stream(row).sum();
                assertEquals(total, row[0]);
                if (e.getKey().equals(dataA)) {
                    totalsA.add(total);
                } else {
                    assertEquals(kmersB1, total);
                }
            }
        }
        assertEquals(2, rows.get(dataA).length);
        assertEquals(1, rows.get(dataB).length);
        assertEquals(new java.util.HashSet<>(java.util.Arrays.asList(kmersA1, kmersA2)), totalsA);

        // Cleaning removes all three entries.
        maker.getGoal(GDistGoalKey.GD_DB).clean();
        for (String entry : new String[] { GDistDBFile.ENTRY, GDistDBFile.PARTS_ENTRY, GDistDBFile.ROWS_ENTRY }) {
            assertFalse(entry, GDistDBFile.has(dbFile, entry));
        }
        maker.dumpAll();
    }

    @Test
    public void testConfiguredOff() throws IOException {
        File base = setUp("gdo", false);
        GDistProject project = new GDistProject(new GSCommon(base), "gdo", null, null,
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        project.initConfigParam(GDistConfigKey.GD_TOPIC_ROWS, false);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);
        maker.getGoal(GDistGoalKey.GD_DB).make();
        File dbFile = project.getDBFile();
        assertTrue(GDistDBFile.has(dbFile, GDistDBFile.ENTRY));
        assertTrue(GDistDBFile.has(dbFile, GDistDBFile.PARTS_ENTRY));
        assertFalse(GDistDBFile.has(dbFile, GDistDBFile.ROWS_ENTRY));
        maker.dumpAll();

        // With the positions off as well, gddb has nothing to do.
        GDistProject none = new GDistProject(new GSCommon(base), "gdo", null, null,
                null, null, null, null, null, null, null, false);
        none.initConfigParam(GSConfigKey.THREADS, 0);
        none.initConfigParam(GDistConfigKey.GD_TOPIC_ROWS, false);
        none.initConfigParam(GDistConfigKey.GD_POSITIONS, false);
        GDistMaker<GDistProject> noneMaker = new GDistMaker<>(none);
        noneMaker.getGoal(GDistGoalKey.GD_DB).clean();
        assertTrue(noneMaker.getGoal(GDistGoalKey.GD_DB).isMade());
        noneMaker.getGoal(GDistGoalKey.GD_DB).make();
        assertTrue(dbFile.exists());
        for (String entry : new String[] { GDistDBFile.ENTRY, GDistDBFile.PARTS_ENTRY, GDistDBFile.ROWS_ENTRY }) {
            assertFalse(entry, GDistDBFile.has(dbFile, entry));
        }
        noneMaker.dumpAll();
    }

    @Test
    public void testReferenceGenomeFirst() throws IOException {
        File base = setUp("gdr", false, A2_REFERENCE);
        GDistProject project = new GDistProject(new GSCommon(base), "gdr", null, null, null, null, null, null, null,
                null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);

        maker.getGoal(GDistGoalKey.GD_DB).make();
        GDistPositions positions = GDistDBFile.read(project.getDBFile());
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        KMerStore<SmallTaxTree.SmallTaxIdNode> store = db.convertKMerStore();
        SmallTaxTree.SmallTaxIdNode dataA = child(db.getTaxTree(), A, Rank.DATA, null);
        // a2 is the reference genome of A, though shorter than a1: it defines the positions.
        assertParts(store, positions, a2, 0, a2.length(), dataA);
        assertNoParts(store, positions, a1c1);
        assertNoParts(store, positions, a1c2);
        maker.dumpAll();
    }

    // The non-empty values of a column of the CSV file a goal wrote, by tax id.
    private static Map<String, String> column(File base, String project, String goal, String name) throws IOException {
        File csv = null;
        for (File f : new File(base, "projects/" + project + "/csv").listFiles()) {
            if (f.getName().startsWith(project + "_" + goal) && f.getName().endsWith(".csv")) {
                csv = f;
            }
        }
        assertNotNull("CSV file of " + goal, csv);
        List<String> lines = Files.readAllLines(csv.toPath());
        List<String> head = java.util.Arrays.asList(lines.get(0).split(";", -1));
        int taxid = head.indexOf("taxid");
        int column = head.indexOf(name);
        assertTrue(name, column >= 0);
        Map<String, String> res = new java.util.HashMap<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] cells = line.split(";", -1);
            if (cells.length > column && !cells[column].isEmpty()) {
                res.put(cells[taxid], cells[column]);
            }
        }
        return res;
    }

    // Holds a1 out of a database with genome nodes: its reads leave nothing at its node, and what a1
    // shares with a2, which stays entered, stays at the species.
    @Test
    public void testHoldOut() throws IOException {
        String name = "gdh";
        File base = setUp(name, true);
        String shared = a1c1.substring(500, 1000);
        write(new File(base, "projects/" + name + "/fasta/a2.fa"), ">" + A2 + " a2\n" + a2 + shared + "\n");
        int[] starts1 = new int[(a1c1.length() - 150) / 20 + 1];
        for (int i = 0; i < starts1.length; i++) {
            starts1[i] = 20 * i;
        }
        File reads = fastq(base, starts1, new int[0]);
        GDistProject project = new GDistProject(new GSCommon(base), name, null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        project.initConfigParam(GSConfigKey.KMER_HIT_COUNTER_BITS, 2);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);
        maker.getGoal(GDistGoalKey.GD_MATCH).make();
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        String genomeA1 = db.convertKMerStore().getLong(kmer(a1c1, 0), null).getTaxId();
        Map<String, String> kmers = column(base, name, "gdmatch", "kmers");
        assertTrue(Long.parseLong(kmers.get(genomeA1)) > 0);
        long atSpecies = Long.parseLong(kmers.get(A));
        assertTrue(atSpecies > 0);
        maker.dumpAll();
        for (File f : new File(base, "projects/" + name + "/csv").listFiles()) {
            assertTrue(f.delete());
        }

        GDistProject held = new GDistProject(new GSCommon(base), name, null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        held.initConfigParam(GSConfigKey.THREADS, 0);
        held.initConfigParam(GSConfigKey.KMER_HIT_COUNTER_BITS, 2);
        held.initConfigParam(GDistConfigKey.GD_HOLD_OUT, genomeA1);
        GDistMaker<GDistProject> heldMaker = new GDistMaker<>(held);
        heldMaker.getGoal(GDistGoalKey.GD_MATCH).make();
        Map<String, String> heldKMers = column(base, name, "gdmatch", "kmers");
        assertTrue(heldKMers.get(genomeA1) == null || Long.parseLong(heldKMers.get(genomeA1)) == 0);
        assertEquals(atSpecies, Long.parseLong(heldKMers.get(A)));
        heldMaker.dumpAll();
    }

    // Matches reads tiling a1 and checks which genome species A is measured on.
    @Test
    public void testSpeciesGenome() throws IOException {
        String name = "gde";
        File base = setUp(name, false);
        // Reads every 20 bases over both contigs of a1: each of its k-mers is hit several times.
        int[] starts1 = new int[(a1c1.length() - 150) / 20 + 1];
        for (int i = 0; i < starts1.length; i++) {
            starts1[i] = 20 * i;
        }
        int[] starts2 = new int[(a1c2.length() - 150) / 20 + 1];
        for (int i = 0; i < starts2.length; i++) {
            starts2[i] = 20 * i;
        }
        File reads = fastq(base, starts1, starts2);
        GDistProject project = new GDistProject(new GSCommon(base), name, null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        project.initConfigParam(GSConfigKey.KMER_HIT_COUNTER_BITS, 2);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);
        maker.getGoal(GDistGoalKey.GD_MATCH).make();
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        String dataA = child(db.getTaxTree(), A, Rank.DATA, null).getTaxId();

        // The species genome is a1, at A's data node.
        assertEquals(dataA, column(base, name, "gdmatch", "species genome").get(A));
        // The sample is a1 itself, so it holds all k-mers of A's data node and its distance from that
        // genome is nought.
        assertEquals(0, Double.parseDouble(column(base, name, "gdmatch", "genome evo distance").get(dataA)), 1e-3);
        assertTrue(Double.parseDouble(column(base, name, "gdmatch", "genome evo distance high").get(dataA)) < 0.01);

        // The database information names the species genomes too.
        maker.getGoal(GDistGoalKey.GD_DBINFO).make();
        Map<String, String> sources = column(base, name, "gddbinfo", "species genome");
        assertEquals(dataA, sources.get(A));
        assertEquals(child(db.getTaxTree(), B, Rank.DATA, null).getTaxId(), sources.get(B));
        assertEquals(2, sources.size());
        maker.dumpAll();
    }

    // The non-empty values of the distribution column of the CSV file a match goal wrote, by tax id.
    private static Map<String, String> distributions(File base, String project, String goal) throws IOException {
        File csv = null;
        for (File f : new File(base, "projects/" + project + "/csv").listFiles()) {
            if (f.getName().startsWith(project + "_" + goal + "_") && f.getName().endsWith(".csv")) {
                csv = f;
            }
        }
        assertNotNull("CSV file of " + goal, csv);
        List<String> lines = Files.readAllLines(csv.toPath());
        List<String> head = java.util.Arrays.asList(lines.get(0).split(";", -1));
        int taxid = head.indexOf("taxid");
        int column = head.indexOf("genome distribution");
        int ratio = head.indexOf("genome distribution entropy ratio");
        int pValue = head.indexOf("genome distribution p-value");
        int rho = head.indexOf("genome distribution rho");
        assertEquals(head.size() - 14, column);
        assertEquals(head.size() - 13, ratio);
        assertEquals(head.size() - 12, pValue);
        assertEquals(head.size() - 11, rho);
        assertEquals(head.size() - 10, head.indexOf("species genome"));
        // The columns of the split of a node's hits come last.
        assertEquals(head.size() - 9, head.indexOf("kmer depth"));
        assertEquals(head.size() - 8, head.indexOf("genome share"));
        assertEquals(head.size() - 7, head.indexOf("genome shared fraction"));
        assertEquals(head.size() - 6, head.indexOf("genome shared fraction low"));
        assertEquals(head.size() - 5, head.indexOf("genome shared fraction high"));
        assertEquals(head.size() - 4, head.indexOf("genome evo distance"));
        assertEquals(head.size() - 3, head.indexOf("genome evo distance low"));
        assertEquals(head.size() - 2, head.indexOf("genome evo distance high"));
        // Every row has as many fields as the header. The rows of the topic model are on by default, so
        // nodes with hits have a genome share, which is a share.
        int share = head.indexOf("genome share");
        int shares = 0;
        for (String line : lines) {
            String[] fields = line.split(";", -1);
            assertEquals(line, head.size(), fields.length);
            if (line != lines.get(0) && !fields[share].isEmpty()) {
                double g = Double.parseDouble(fields[share]);
                assertTrue(line, g > 0 && g <= 1);
                shares++;
            }
        }
        assertTrue("genome shares", shares > 0);
        Map<String, String> res = new java.util.HashMap<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] cells = line.split(";", -1);
            assertEquals(line, head.size(), cells.length);
            if (!cells[column].isEmpty()) {
                res.put(cells[taxid], cells[column]);
                // A node with a histogram has k-mers with a part, so its entropy ratio is defined.
                double r = Double.parseDouble(cells[ratio]);
                assertTrue(line, r > 0 && r < 1.5);
                double h = Double.parseDouble(cells[rho]);
                assertTrue(line, h > 0 && h <= 1.0000001);
                if (!cells[pValue].isEmpty()) {
                    double p = Double.parseDouble(cells[pValue]);
                    assertTrue(line, p >= 0 && p <= 1);
                }
            } else {
                assertTrue(line, cells[ratio].isEmpty() && cells[pValue].isEmpty() && cells[rho].isEmpty());
            }
        }
        return res;
    }

    @Test
    public void testFTTakesOverThePositions() throws IOException {
        File base = setUp("gdf", false);
        File reads = fastq(base, new int[] { 0, 400, 2800 }, new int[] { 100, 1500 });
        GDistProject project = new GDistProject(new GSCommon(base), "gdf", null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);

        // Without gddb having run, the positions are computed on the database of Genestrip.
        maker.getGoal(GDistGoalKey.GDFT_DB).make();
        File dbFile = project.getDBFile();
        File ftDBFile = ((FileGoal<GDistProject>) maker.getGoal(FTGoalKey.FTDB)).getFile();
        assertFalse(GDistDBFile.hasPositions(dbFile));
        assertTrue(GDistDBFile.hasPositions(ftDBFile));
        GDistPositions computed = GDistDBFile.read(ftDBFile);

        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        Database ftDB = ((ObjectGoal<Database, GDistProject>) maker.getGoal(FTGoalKey.LOAD_FTDB)).get();
        KMerStore<SmallTaxTree.SmallTaxIdNode> store = db.convertKMerStore();
        KMerStore<SmallTaxTree.SmallTaxIdNode> ftStore = ftDB.convertKMerStore();
        assertEquals(store.getEntries(), ftStore.getEntries());
        // Every k-mer has the same store index in both databases.
        long[] index = new long[1];
        long[] ftIndex = new long[1];
        for (String contig : new String[] { a1c1, a1c2, a2, b1 }) {
            for (int i = 0; i + K <= contig.length(); i++) {
                long kmer = kmer(contig, i);
                assertNotNull(store.getLong(kmer, index));
                assertNotNull(ftStore.getLong(kmer, ftIndex));
                assertEquals(index[0], ftIndex[0]);
            }
        }
        // Positions and lengths in bases.
        long l1 = a1c1.length();
        long length = l1 + a1c2.length();
        SmallTaxTree.SmallTaxIdNode dataA = child(ftDB.getTaxTree(), A, Rank.DATA, null);
        assertParts(ftStore, computed, a1c1, 0, length, dataA);
        assertParts(ftStore, computed, a1c2, l1, length, dataA);
        assertNoParts(ftStore, computed, a2);

        // Once gddb has run, gdftdb takes its positions over.
        maker.getGoal(GDistGoalKey.GD_DB).make();
        assertTrue(GDistDBFile.hasPositions(dbFile));
        maker.getGoal(GDistGoalKey.GDFT_DB).clean();
        assertTrue(ftDBFile.exists());
        assertTrue(dbFile.exists());
        assertFalse(GDistDBFile.hasPositions(ftDBFile));
        maker.getGoal(GDistGoalKey.GDFT_DB).make();
        GDistPositions taken = GDistDBFile.read(ftDBFile);
        GDistPositions fromDB = GDistDBFile.read(dbFile);
        assertEquals(fromDB.getEntries(), taken.getEntries());
        for (long i = 0; i < taken.getEntries(); i++) {
            assertEquals(fromDB.get(i), taken.get(i));
            assertEquals(computed.get(i), taken.get(i));
        }

        // Matching with either database gives the same histogram.
        maker.getGoal(GDistGoalKey.GD_MATCH).make();
        maker.getGoal(GDistGoalKey.GDFT_MATCH).make();
        Map<String, String> gd = distributions(base, "gdf", "gdmatch");
        Map<String, String> gdft = distributions(base, "gdf", "gdftmatch");
        // The sources are taken over with the positions.
        assertEquals(GDistDBFile.readData(dbFile, true, false).getSources(),
                GDistDBFile.readData(ftDBFile, true, false).getSources());
        assertEquals(1, gd.size());
        assertEquals(gd, gdft);
        maker.dumpAll();
    }

    @Test
    public void testGenomeNodes() throws IOException {
        File base = setUp("gdg", true);
        // a2 shares 500 bases with contig 1 of a1. With a genome node each, the k-mers of those bases end
        // up at the species, where nothing of them would be left to measure at a genome node.
        String shared = a1c1.substring(500, 1000);
        write(new File(base, "projects/gdg/fasta/a2.fa"), ">" + A2 + " a2\n" + a2 + shared + "\n");
        int[] starts1 = { 0, 600, 700, 2800 };
        File reads = fastq(base, starts1, new int[0]);
        GDistProject project = new GDistProject(new GSCommon(base), "gdg", null, new String[] { reads.getCanonicalPath() },
                null, null, null, null, null, null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);
        maker.getGoal(GDistGoalKey.GD_DB).make();
        GDistPositions positions = GDistDBFile.read(project.getDBFile());
        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        KMerStore<SmallTaxTree.SmallTaxIdNode> store = db.convertKMerStore();
        SmallTaxTree tree = db.getTaxTree();
        SmallTaxTree.SmallTaxIdNode species = tree.getNodeByTaxId(A);
        SmallTaxTree.SmallTaxIdNode genomeA1 = store.getLong(kmer(a1c1, 0), null);
        SmallTaxTree.SmallTaxIdNode genomeA2 = store.getLong(kmer(a2, 0), null);
        assertEquals(Rank.GENOME.ordinal(), genomeA1.getRankOrdinal());
        assertEquals(Rank.GENOME.ordinal(), genomeA2.getRankOrdinal());
        assertTrue(genomeA1 != genomeA2);
        assertNull(child(tree, A, Rank.DATA, null));
        // One genome per species defines the positions, a1 as the longer one; every k-mer of it held at
        // the species or below gets its part, those shared with a2 at the species included.
        long l1 = a1c1.length();
        long length = l1 + a1c2.length();
        long[] index = new long[1];
        int atSpecies = 0;
        for (int i = 0; i + K <= a1c1.length(); i++) {
            SmallTaxTree.SmallTaxIdNode stored = store.getLong(kmer(a1c1, i), index);
            assertTrue("k-mer " + i, stored == genomeA1 || stored == species);
            if (stored == species) {
                atSpecies++;
            }
            assertEquals("k-mer " + i, GDistPositions.bin(i, length, BINS) + 1, positions.get(index[0]));
        }
        // The k-mers of a1 that a2 has as well: those of the shared bases, and by chance one at its start.
        String a2Full = a2 + shared;
        java.util.Set<Long> inA2 = new java.util.HashSet<>();
        for (int i = 0; i + K <= a2Full.length(); i++) {
            inA2.add(kmer(a2Full, i));
        }
        int expectedAtSpecies = 0;
        for (int i = 0; i + K <= a1c1.length(); i++) {
            if (inA2.contains(kmer(a1c1, i))) {
                expectedAtSpecies++;
            }
        }
        assertTrue(expectedAtSpecies >= shared.length() - K + 1);
        assertEquals(expectedAtSpecies, atSpecies);
        // With genome nodes the source is the genome itself.
        assertEquals(genomeA1.getTaxId(),
                GDistDBFile.readData(project.getDBFile(), true, false).getSources().get(A));
        assertParts(store, positions, a1c2, l1, length, genomeA1);
        // a2's own k-mers get none.
        assertNoParts(store, positions, a2);

        // The reads from the shared bases have all their k-mers at the species and count there too.
        maker.getGoal(GDistGoalKey.GD_MATCH).make();
        Map<String, String> distributions = distributions(base, "gdg", "gdmatch");
        assertEquals(distributions.toString(), 1, distributions.size());
        long[] expected = new long[BINS];
        for (int s : starts1) {
            expected[GDistPositions.bin(s, length, BINS)]++;
        }
        StringBuilder b = new StringBuilder("[");
        for (int i = 0; i < BINS; i++) {
            b.append(i > 0 ? "," : "").append(expected[i]);
        }
        assertEquals(b.append(']').toString(), distributions.get(A));
        maker.dumpAll();
    }
}
