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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;

import org.junit.Test;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.util.CGAT;

/**
 * Builds a small database from made-up genomes that share stretches of sequence and checks the Jaccard
 * field of {@code gdjaccard} against the Jaccard indices of the genomes' k-mer sets, counted here.
 * Species A (E. coli) has the genomes a1 and a2, species B (S. enterica) has b1. One stretch is in all
 * three, one in a1 and b1, one in a1 and a2.
 */
public class GDistJaccardTest {
    private static final int K = 31;
    private static final String A = "562";
    private static final String B = "28901";

    private final Random random = new Random(7);
    private final String all = randomSequence(800);
    private final String a1b1 = randomSequence(600);
    private final String a1a2 = randomSequence(700);
    private final String ownA1 = randomSequence(2000);
    private final String ownA2 = randomSequence(1500);
    private final String ownB1 = randomSequence(2500);
    private final String a1 = ownA1 + all + a1b1 + a1a2;
    private final String a2 = ownA2 + a1a2 + all;
    private final String b1 = ownB1 + a1b1 + all;

    private String randomSequence(int length) {
        StringBuilder b = new StringBuilder(length);
        for (int i = 0; i < length; i++) {
            b.append("ACGT".charAt(random.nextInt(4)));
        }
        return b.toString();
    }

    private File setUp(String name, boolean genomeNodes) throws IOException {
        File base = Files.createTempDirectory("gdjaccard").toFile();
        String dir = System.getProperty("maven.multiModuleProjectDirectory");
        File data = new File(dir != null ? new File(dir) : new File("."), "data");
        Files.createSymbolicLink(new File(base, "common").toPath(), new File(data, "common").getCanonicalFile().toPath());
        File project = new File(base, "projects/" + name);
        File fasta = new File(project, "fasta");
        fasta.mkdirs();
        write(new File(project, "taxids.txt"), A + "\n" + B + "\n");
        write(new File(project, "categories.txt"), "viral\n");
        // The index keeps its default false positive probability: the correction has to make up for it.
        write(new File(project, "config.properties"), "maxDust=-1\nkMerSize=" + K + "\n"
                + (genomeNodes ? "genomeNodes=true\n" : "dataNodes=true\n"));
        write(new File(fasta, "a1.fa"), ">NC_100001.1 a1\n" + lines(a1));
        write(new File(fasta, "a2.fa"), ">NC_100002.1 a2\n" + lines(a2));
        write(new File(fasta, "b1.fa"), ">NC_200001.1 b1\n" + lines(b1));
        write(new File(project, "additional.txt"), A + " a1.fa\n" + A + " a2.fa\n" + B + " b1.fa\n");
        return base;
    }

    private static void write(File file, String content) throws IOException {
        Files.write(file.toPath(), content.getBytes(StandardCharsets.UTF_8));
    }

    // A sequence as the lines of a fasta file.
    private static String lines(String sequence) {
        StringBuilder b = new StringBuilder();
        for (int i = 0; i < sequence.length(); i += 80) {
            b.append(sequence, i, Math.min(sequence.length(), i + 80)).append('\n');
        }
        return b.toString();
    }

    private static long kmer(String s, int start) {
        byte[] b = s.getBytes(StandardCharsets.US_ASCII);
        return CGAT.standardKMer(CGAT.kMerToLongStraight(b, start, K, null), CGAT.kMerToLongReverse(b, start, K, null));
    }

    private static Set<Long> kmers(String s) {
        Set<Long> res = new HashSet<>();
        for (int i = 0; i + K <= s.length(); i++) {
            res.add(kmer(s, i));
        }
        return res;
    }

    private static double jaccard(String s1, String s2) {
        Set<Long> k1 = kmers(s1);
        Set<Long> k2 = kmers(s2);
        Set<Long> both = new HashSet<>(k1);
        both.retainAll(k2);
        return (double) both.size() / (k1.size() + k2.size() - both.size());
    }

    @SuppressWarnings("unchecked")
    private GDistJaccard make(File base, String name, int[] genomes) throws IOException {
        GDistProject project = new GDistProject(new GSCommon(base), name, null, null, null, null, null, null, null,
                null, null, false);
        project.initConfigParam(GSConfigKey.THREADS, 0);
        GDistMaker<GDistProject> maker = new GDistMaker<>(project);
        maker.getGoal(GDistGoalKey.GD_JACCARD_CSV).make();
        File dbFile = project.getDBFile();
        assertTrue(GDistDBFile.has(dbFile, GDistDBFile.JACCARD_ENTRY));
        GDistJaccard jaccard = (GDistJaccard) GDistDBFile.readEntry(dbFile, GDistDBFile.JACCARD_ENTRY);
        assertEquals(3, jaccard.getGenomes());
        // One line per pair and the header.
        List<String> lines = Files.readAllLines(
                project.getOutputFile(GDistGoalKey.GD_JACCARD_CSV.getName(), GSProject.GSFileType.CSV, false).toPath());
        assertEquals(lines.toString(), 4, lines.size());
        assertTrue(lines.get(0), lines.get(0).endsWith("jaccard index;distance;meeting node"));

        Database db = ((ObjectGoal<Database, GDistProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
        KMerStore<SmallTaxTree.SmallTaxIdNode> store = db.convertKMerStore();
        String[] own = { ownA1, ownA2, ownB1 };
        boolean[] taken = new boolean[3];
        for (int g = 0; g < 3; g++) {
            String taxId = store.getLong(kmer(own[g], 0), null).getTaxId();
            // Genomes at one node are told apart by their order there, which is that of their files.
            int index = 0;
            int genome = jaccard.getGenome(taxId, index);
            while (genome >= 0 && taken[genome]) {
                genome = jaccard.getGenome(taxId, ++index);
            }
            assertTrue(taxId, genome >= 0);
            taken[genome] = true;
            genomes[g] = genome;
        }
        maker.dumpAll();
        return jaccard;
    }

    @Test
    public void testGenomeNodes() throws IOException {
        File base = setUp("gjg", true);
        int[] g = new int[3];
        GDistJaccard jaccard = make(base, "gjg", g);
        // a1 and a2 meet at their species, each in a subtree of its own: counted. What all three share
        // lies above and is estimated there, exactly so, as both carry all of it.
        assertEquals(GDistJaccard.COUNTED, jaccard.getKind(g[0], g[1]));
        assertEquals(jaccard(a1, a2), jaccard.get(g[0], g[1]), 0.005);
        // b1 meets the two above their species, where they are in one subtree: scaled.
        assertEquals(GDistJaccard.SCALED, jaccard.getKind(g[0], g[2]));
        assertEquals(jaccard(a1, b1), jaccard.get(g[0], g[2]), 0.005);
        assertEquals(GDistJaccard.SCALED, jaccard.getKind(g[1], g[2]));
        assertEquals(jaccard(a2, b1), jaccard.get(g[1], g[2]), 0.005);
        assertEquals(1, jaccard.get(g[0], g[0]), 0);
        assertEquals(jaccard.get(g[0], g[2]), jaccard.get(g[2], g[0]), 0);
    }

    @Test
    public void testDataNodes() throws IOException {
        File base = setUp("gjd", false);
        int[] g = new int[3];
        GDistJaccard jaccard = make(base, "gjd", g);
        // a1 and a2 sit at one data node, a leaf: nothing counted tells them apart.
        assertEquals(GDistJaccard.ESTIMATED, jaccard.getKind(g[0], g[1]));
        assertTrue(jaccard.get(g[0], g[1]) > 0 && jaccard.get(g[0], g[1]) < 1);
        // Across the species the data node of A is one subtree with two genomes.
        assertEquals(GDistJaccard.SCALED, jaccard.getKind(g[0], g[2]));
        assertEquals(jaccard(a1, b1), jaccard.get(g[0], g[2]), 0.005);
        assertEquals(jaccard(a2, b1), jaccard.get(g[1], g[2]), 0.005);
    }
}
