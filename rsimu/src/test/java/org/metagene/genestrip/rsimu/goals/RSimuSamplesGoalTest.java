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
package org.metagene.genestrip.rsimu.goals;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.rsimu.RSimuGoalKey;
import org.metagene.genestrip.rsimu.RSimuMaker;
import org.metagene.genestrip.rsimu.RSimuProject;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.util.CGAT;

public class RSimuSamplesGoalTest {
    private static final int K = 31;
    // Two species of the taxonomy the tests of core use, with genomes of their own.
    private static final String A = "562";
    private static final String B = "28901";
    private static final String GENUS_A = "561";

    private final Random rnd = new Random(7);
    private final String a1c1 = genome(20000);
    private final String a1c2 = genome(10000);
    private final String a2 = genome(15000);
    private final String b1 = genome(12000);
    private final String c1 = genome(11000);

    @SuppressWarnings("unchecked")
    @Test
    public void testSamples() throws IOException {
        File base = setUp("rs", "# sample;taxon;depth;holdOut\ns1;" + A + ";5\n\ns2;" + B + ";4;no\n"
                + "s3;00017;3\n");
        RSimuMaker<RSimuProject> maker = maker(base, "rs");
        RSimuSamplesGoal<RSimuProject> goal = (RSimuSamplesGoal<RSimuProject>) maker.getGoal(RSimuGoalKey.RS_SAMPLES);
        goal.make();
        Database db = ((ObjectGoal<Database, RSimuProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();

        // The species stands for its two genome nodes, both in sample s1 and held out.
        List<String[]> s1 = csv(goal.getCSVFile("s1"));
        assertEquals(2, s1.size());
        Map<String, String> sequences = new HashMap<>();
        for (String[] row : s1) {
            SmallTaxIdNode node = db.getTaxTree().getNodeByTaxId(row[1]);
            assertEquals(Rank.GENOME.ordinal(), node.getRankOrdinal());
            assertEquals(A, node.getParent().getTaxId());
            assertEquals(A, row[3]);
            assertEquals("yes", row[5]);
            long size = Long.parseLong(row[6]);
            assertTrue(row[1], size == a2.length() || size == a1c1.length() + a1c2.length());
            sequences.put(row[1], size == a2.length() ? a2 : a1c1 + "|" + a1c2);
            // Reads: depth times the genome over the read length of 100.
            assertEquals(5 * size / 100, Long.parseLong(row[7]));
        }
        assertEquals(2, new java.util.HashSet<>(sequences.values()).size());
        List<String[]> s2 = csv(goal.getCSVFile("s2"));
        assertEquals(1, s2.size());
        assertEquals("no", s2.get(0)[5]);
        assertEquals(b1.length(), Long.parseLong(s2.get(0)[6]));

        // The taxon additional.txt defines with 17:561 is 00017, of no rank, under the genus 561 of A, and
        // its genome is drawn from it. Under A it would be part of s1.
        SmallTaxIdNode defined = db.getTaxTree().getNodeByTaxId("00017");
        assertEquals(Rank.NO_RANK.ordinal(), defined.getRankOrdinal());
        assertEquals(GENUS_A, defined.getParent().getTaxId());
        List<String[]> s3 = csv(goal.getCSVFile("s3"));
        assertEquals(1, s3.size());
        assertEquals("00017", db.getTaxTree().getNodeByTaxId(s3.get(0)[1]).getParent().getTaxId());
        assertEquals(c1.length(), Long.parseLong(s3.get(0)[6]));

        // Matched with what the plan holds out: nothing of s1 arrives at the genome nodes of a1 and a2,
        // while b1 of s2 stays in the database and is hit at its own node.
        maker.getGoal(RSimuGoalKey.RS_MATCH).make();
        Map<String, String> m1 = column(base, "rs", "rsmatch_s1", "kmers");
        for (String[] row : s1) {
            assertTrue(row[1], m1.get(row[1]) == null || Long.parseLong(m1.get(row[1])) == 0);
        }
        Map<String, String> m2 = column(base, "rs", "rsmatch_s2", "kmers");
        assertTrue(Long.parseLong(m2.get(s2.get(0)[1])) > 0);

        // Without errors every read is a piece of its genome, on one strand or the other, and it carries
        // the tax id of its genome node.
        List<String> lines = Files.readAllLines(goal.getFastqFile("s1").toPath(), StandardCharsets.US_ASCII);
        assertEquals(0, lines.size() % 4);
        for (int i = 0; i < lines.size(); i += 4) {
            String genomeSeq = sequences.get(lines.get(i).split(":")[1]);
            String read = lines.get(i + 1);
            assertTrue(lines.get(i), genomeSeq != null);
            assertTrue(lines.get(i), genomeSeq.contains(read) || genomeSeq.contains(reverseComplement(read)));
        }

        // The same seed gives the same reads, whatever else the plan holds. Only the reads are compared:
        // the tax id of a genome node in the header is the database's, numbered as the build met it.
        List<String> first = sequences(goal.getFastqFile("s2"));
        maker.dumpAll();
        File base2 = setUp("rs", "s2;" + B + ";4;no\n");
        RSimuMaker<RSimuProject> maker2 = maker(base2, "rs");
        RSimuSamplesGoal<RSimuProject> goal2 = (RSimuSamplesGoal<RSimuProject>) maker2.getGoal(RSimuGoalKey.RS_SAMPLES);
        goal2.make();
        assertEquals(first, sequences(goal2.getFastqFile("s2")));
        maker2.dumpAll();
    }

    private static RSimuMaker<RSimuProject> maker(File base, String name) throws IOException {
        RSimuProject project = new RSimuProject(new GSCommon(base), name, null, null, null, null, null, null, null,
                null, null, true);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        return new RSimuMaker<>(project);
    }

    private File setUp(String name, String plan) throws IOException {
        File base = Files.createTempDirectory("rsimu").toFile();
        // The taxonomy and the RefSeq catalog the tests of core use, so that nothing is downloaded.
        Files.createSymbolicLink(new File(base, "common").toPath(),
                new File(commonBaseDir(), "common").getCanonicalFile().toPath());
        File project = new File(base, "projects/" + name);
        File fasta = new File(project, "fasta");
        fasta.mkdirs();
        write(new File(project, "taxids.txt"), A + "\n" + B + "\n");
        write(new File(project, "categories.txt"), "viral\n");
        write(new File(project, "config.properties"), "maxDust=-1\nkMerSize=" + K + "\ngenomeNodes=true\n"
                + "gzipFastqOutput=false\nrs.readLength=100\n");
        write(new File(fasta, "a1.fa"), ">NZ_AAAA01000001.1 a1 contig 1\n" + lines(a1c1)
                + ">NZ_AAAA01000002.1 a1 contig 2\n" + lines(a1c2));
        write(new File(fasta, "a2.fa"), ">NC_100001.1 a2\n" + lines(a2));
        write(new File(fasta, "b1.fa"), ">NC_200001.1 b1\n" + lines(b1));
        write(new File(fasta, "c1.fa"), ">NC_300001.1 c1\n" + lines(c1));
        write(new File(project, "additional.txt"), A + " a1.fa\n" + A + " a2.fa\n" + B + " b1.fa\n17:" + GENUS_A
                + " c1.fa\n");
        write(new File(project, "rsimu.txt"), plan);
        return base;
    }

    // A column of the CSV file a goal wrote for a key, by tax id.
    private static Map<String, String> column(File base, String project, String goalAndKey, String name)
            throws IOException {
        File csv = null;
        for (File f : new File(base, "projects/" + project + "/csv").listFiles()) {
            if (f.getName().startsWith(project + "_" + goalAndKey) && f.getName().endsWith(".csv")) {
                csv = f;
            }
        }
        assertTrue("CSV file of " + goalAndKey, csv != null);
        List<String> lines = Files.readAllLines(csv.toPath());
        List<String> head = java.util.Arrays.asList(lines.get(0).split(";", -1));
        int taxid = head.indexOf("taxid");
        int column = head.indexOf(name);
        assertTrue(name, column >= 0);
        Map<String, String> res = new HashMap<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] cells = line.split(";", -1);
            if (cells.length > column && !cells[column].isEmpty()) {
                res.put(cells[taxid], cells[column]);
            }
        }
        return res;
    }

    // The reads of a FASTQ file, without their headers.
    private static List<String> sequences(File fastq) throws IOException {
        List<String> lines = Files.readAllLines(fastq.toPath(), StandardCharsets.US_ASCII);
        List<String> res = new java.util.ArrayList<>();
        for (int i = 1; i < lines.size(); i += 4) {
            res.add(lines.get(i));
        }
        assertTrue(res.size() > 0);
        return res;
    }

    // The rows of the CSV file of a sample.
    private static List<String[]> csv(File file) throws IOException {
        List<String> lines = Files.readAllLines(file.toPath(), StandardCharsets.UTF_8);
        assertEquals(String.join(";", RSimuSamplesGoal.CSV_COLUMNS), lines.get(0));
        List<String[]> res = new java.util.ArrayList<>();
        for (String line : lines.subList(1, lines.size())) {
            res.add(line.split(";"));
        }
        return res;
    }

    // A sequence in lines of 80 bases, as FASTA files have it.
    private static String lines(String seq) {
        StringBuilder b = new StringBuilder();
        for (int i = 0; i < seq.length(); i += 80) {
            b.append(seq, i, Math.min(seq.length(), i + 80)).append('\n');
        }
        return b.toString();
    }

    private String genome(int length) {
        char[] bases = { 'A', 'C', 'G', 'T' };
        StringBuilder b = new StringBuilder(length);
        for (int i = 0; i < length; i++) {
            b.append(bases[rnd.nextInt(4)]);
        }
        return b.toString();
    }

    private static String reverseComplement(String s) {
        byte[] b = s.getBytes(StandardCharsets.US_ASCII);
        CGAT.reverse(b);
        return new String(b, StandardCharsets.US_ASCII);
    }

    private static File commonBaseDir() {
        String dir = System.getProperty("maven.multiModuleProjectDirectory");
        return new File(dir != null ? new File(dir) : new File("."), "data");
    }

    private static void write(File file, String content) throws IOException {
        Files.write(file.toPath(), content.getBytes(StandardCharsets.UTF_8));
    }
}
