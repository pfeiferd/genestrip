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

import java.io.BufferedReader;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.fastqgen.FastQWriter;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.sim.ReadErrorModel;
import org.metagene.genestrip.rsimu.sim.ReadLengthModel;
import org.metagene.genestrip.rsimu.sim.ReadSimulator;
import org.metagene.genestrip.rsimu.sim.SimulatedRead;
import org.metagene.genestrip.rsimu.sim.SimulationStats;

/**
 * Draws the reads of the samples of the plan ({@link SamplePlan}): one FASTQ file and one CSV file of
 * what was drawn per sample.
 * <p>
 * The genomes come from {@link RSimuGenomesGoal}, out of the files the database was built from. A
 * sample draws from a random source of its own, seeded by {@link RSimuConfigKey#RS_SEED} and its name,
 * so its reads do not depend on the other samples of the plan. The FASTQ file and the CSV file of a
 * sample are written together. A read carries the tax id of its genome node.
 *
 * @param <P> the project type
 */
public class RSimuSamplesGoal<P extends GSProject> extends FileListGoal<P> {
    /** The columns of the CSV file of a sample, one row per genome. */
    public static final String[] CSV_COLUMNS = { "sample", "genome", "name", "taxon", "depth", "hold out",
            "genome bases", "reads", "bases", "kmers", "error kmers", "error kmer share", "substitutions",
            "deletions", "insertions" };

    private final ObjectGoal<Database, P> storeGoal;
    private final ObjectGoal<Map<String, File>, P> genomesGoal;
    private SamplePlan plan;
    private final Map<File, String> fileToSample;
    private final Set<String> made;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the goal key
     * @param storeGoal   the goal loading the database
     * @param genomesGoal the goal writing the genomes of the plan to files
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public RSimuSamplesGoal(P project, GoalKey key, ObjectGoal<Database, P> storeGoal,
                            ObjectGoal<Map<String, File>, P> genomesGoal, Goal<P>... deps) {
        super(project, key, (List<File>) null, Goal.append(deps, storeGoal, genomesGoal));
        this.storeGoal = storeGoal;
        this.genomesGoal = genomesGoal;
        fileToSample = new LinkedHashMap<>();
        made = new HashSet<>();
    }

    @Override
    protected void provideFiles() {
        for (String sample : getPlan().getSamples()) {
            File fastq = getFastqFile(sample);
            addFile(fastq);
            fileToSample.put(fastq, sample);
            File csv = getCSVFile(sample);
            addFile(csv);
            fileToSample.put(csv, sample);
        }
    }

    /**
     * Returns the FASTQ file of a sample.
     *
     * @param sample the sample
     * @return the file
     */
    public File getFastqFile(String sample) {
        return getProject().getOutputFile(getKey().getName(), sample, null, GSFileType.FASTQ,
                booleanConfigValue(GSConfigKey.GZIP_FASTQ_OUTPUT));
    }

    /**
     * Returns the CSV file of what was drawn for a sample.
     *
     * @param sample the sample
     * @return the file
     */
    public File getCSVFile(String sample) {
        return getProject().getOutputFile(getKey().getName(), sample, null, GSFileType.CSV, false);
    }

    @Override
    protected void makeFile(File file) throws IOException {
        String sample = fileToSample.get(file);
        if (made.add(sample)) {
            makeSample(sample, getPlan().getGenomes(sample, storeGoal.get().getTaxTree()));
        }
    }

    /**
     * Draws the reads of a sample and writes its FASTQ and CSV files.
     *
     * @param sample  the sample
     * @param genomes its genomes
     * @throws IOException if reading a genome or writing fails
     */
    protected void makeSample(String sample, List<SamplePlan.Genome> genomes) throws IOException {
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        Random random = new Random(longConfigValue(RSimuConfigKey.RS_SEED) * 31 + sample.hashCode());
        ReadErrorModel errorModel = new ReadErrorModel(doubleConfigValue(RSimuConfigKey.RS_ERROR_RATE),
                doubleConfigValue(RSimuConfigKey.RS_SUBSTITUTION), doubleConfigValue(RSimuConfigKey.RS_DELETION),
                doubleConfigValue(RSimuConfigKey.RS_INSERTION));
        ReadLengthModel lengthModel = new ReadLengthModel(intConfigValue(RSimuConfigKey.RS_READ_LENGTH),
                doubleConfigValue(RSimuConfigKey.RS_READ_LENGTH_DEV), k);
        ReadSimulator simulator = new ReadSimulator(errorModel, lengthModel, k, random);
        Map<String, File> files = genomesGoal.get();
        List<SimulationStats> stats = new ArrayList<>();
        List<Long> sizes = new ArrayList<>();
        try (OutputStream out = StreamProvider.getOutputStreamForFile(getFastqFile(sample))) {
            FastQWriter writer = new FastQWriter("@" + sample, out);
            for (SamplePlan.Genome genome : genomes) {
                String taxId = genome.getNode().getTaxId();
                List<byte[]> contigs = readGenome(files.get(taxId));
                long size = 0;
                for (byte[] contig : contigs) {
                    size += contig.length;
                }
                sizes.add(size);
                stats.add(simulator.simulate(contigs, genome.getLine().getDepth(),
                        (read, contig, position, reverse) -> writer.addRead(taxId, read.toBases(),
                                describe(read, contig, position, reverse))));
            }
            writer.done();
        }
        try (PrintStream out = new PrintStream(StreamProvider.getOutputStreamForFile(getCSVFile(sample)), false,
                "UTF-8")) {
            out.println(String.join(";", CSV_COLUMNS));
            for (int i = 0; i < genomes.size(); i++) {
                SamplePlan.Genome genome = genomes.get(i);
                SimulationStats s = stats.get(i);
                out.println(sample + ";" + genome.getNode().getTaxId() + ";" + genome.getNode().getName() + ";"
                        + genome.getLine().getTaxon() + ";" + genome.getLine().getDepth() + ";"
                        + (genome.getLine().isHoldOut() ? "yes" : "no") + ";" + sizes.get(i) + ";" + s.getReads()
                        + ";" + s.getBases() + ";" + s.getKMers() + ";" + s.getErrorKMers() + ";"
                        + s.getErrorKMerShare() + ";" + s.getSubstitutions() + ";" + s.getDeletions() + ";"
                        + s.getInsertions());
            }
        }
    }

    /**
     * Returns the description of a read: where it comes from and its errors.
     *
     * @param read     the read
     * @param contig   the index of its contig
     * @param position the first base of the contig it covers on the forward strand
     * @param reverse  whether it was read from the reverse strand
     * @return the description
     */
    protected String describe(SimulatedRead read, int contig, int position, boolean reverse) {
        return "contig=" + contig + " pos=" + position + " strand=" + (reverse ? '-' : '+') + " sub="
                + read.getSubstitutions() + " del=" + read.getDeletions() + " ins=" + read.getInsertions();
    }

    /**
     * Reads the contigs of a genome from a FASTA file, gzipped or not. Bases are taken in upper case;
     * what is not a letter is left out.
     *
     * @param fasta the file
     * @return the contigs
     * @throws IOException if reading fails
     */
    protected List<byte[]> readGenome(File fasta) throws IOException {
        List<byte[]> contigs = new ArrayList<>();
        ByteArrayOutputStream current = null;
        try (InputStream in = StreamProvider.getInputStreamForFile(fasta);
             BufferedReader reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.US_ASCII))) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith(">")) {
                    if (current != null && current.size() > 0) {
                        contigs.add(current.toByteArray());
                    }
                    current = new ByteArrayOutputStream();
                } else {
                    if (current == null) {
                        current = new ByteArrayOutputStream();
                    }
                    for (int i = 0; i < line.length(); i++) {
                        char c = line.charAt(i);
                        if (Character.isLetter(c)) {
                            current.write(Character.toUpperCase(c));
                        }
                    }
                }
            }
        }
        if (current != null && current.size() > 0) {
            contigs.add(current.toByteArray());
        }
        return contigs;
    }

    /**
     * Returns the plan, read when first asked for.
     *
     * @return the plan
     */
    public SamplePlan getPlan() {
        if (plan == null) {
            String path = stringConfigValue(RSimuConfigKey.RS_PLAN);
            File f = new File(path);
            try {
                plan = SamplePlan.read(f.isAbsolute() ? f : new File(getProject().getProjectDir(), path));
            } catch (IOException e) {
                throw new RuntimeException(e);
            }
        }
        return plan;
    }
}
