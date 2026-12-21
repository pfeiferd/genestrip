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

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.gdist.goals.AbstractGDistGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

/**
 * Writes the genomes of the sample plan to FASTA files, one per genome node, from the files the
 * database was built from: the RefSeq release and the additional fasta files. One pass reads them all,
 * and only if a genome's file is missing. The result maps the tax id of each genome node of the plan to
 * its file.
 *
 * @param <P> the project type
 */
public class RSimuGenomesGoal<P extends FTProject> extends AbstractGDistGoal<Map<String, File>, P> {
    // Held during the pass: the genomes wanted by node position, and what was read of them.
    private boolean[] wanted;
    private Map<Integer, ByteArrayOutputStream> sequences;
    private Set<String> accessions;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context for the reading threads
     * @param categoriesGoal   the goal of the RefSeq categories to read
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param fnaFilesGoal     the goal of the RefSeq release files
     * @param additionalGoal   the goal of the additional fasta files with their tax nodes
     * @param accessionMapGoal the goal of the map from accessions to tax nodes
     * @param storeGoal        the goal loading the database
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public RSimuGenomesGoal(P project, GoalKey key, ExecutionContext bundle,
                            ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                            ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                            ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                            ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                            Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, true, deps);
    }

    /**
     * Returns the file a genome is written to.
     *
     * @param taxId the tax id of its genome node
     * @return the file
     */
    public File getGenomeFile(String taxId) {
        return new File(new File(getProject().getProjectDir(), "rsimu"), taxId + ".fa.gz");
    }

    @Override
    protected void doMakeThis() {
        try {
            SamplePlan plan = SamplePlan.read(planFile());
            Set<SmallTaxIdNode> genomes = plan.getAllGenomes(storeGoal.get().getTaxTree());
            Map<String, File> res = new HashMap<>();
            Set<String> missing = new HashSet<>();
            for (SmallTaxIdNode genome : genomes) {
                File file = getGenomeFile(genome.getTaxId());
                res.put(genome.getTaxId(), file);
                if (!file.exists()) {
                    missing.add(genome.getTaxId());
                }
            }
            if (!missing.isEmpty()) {
                readGenomes(missing);
            }
            set(res);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * Returns the plan file.
     *
     * @return the file
     */
    protected File planFile() {
        String path = stringConfigValue(RSimuConfigKey.RS_PLAN);
        File f = new File(path);
        return f.isAbsolute() ? f : new File(getProject().getProjectDir(), path);
    }

    // One pass over the files the database was built from, keeping the contigs of the given genomes.
    private void readGenomes(Set<String> taxIds) throws IOException {
        try {
            prepare();
            wanted = new boolean[nodeCount];
            for (int pos = 0; pos < nodeCount; pos++) {
                wanted[pos] = taxIds.contains(nodeByPos[pos].getTaxId());
            }
            sequences = new HashMap<>();
            accessions = new HashSet<>();
            readFastas();
            for (Map.Entry<Integer, ByteArrayOutputStream> e : sequences.entrySet()) {
                String taxId = nodeByPos[e.getKey()].getTaxId();
                File file = getGenomeFile(taxId);
                file.getParentFile().mkdirs();
                try (OutputStream out = StreamProvider.getOutputStreamForFile(file)) {
                    e.getValue().writeTo(out);
                }
                taxIds.remove(taxId);
            }
            if (!taxIds.isEmpty()) {
                throw new IllegalStateException("No sequence found for the genome nodes " + taxIds
                        + " in the files the database was built from.");
            }
        } finally {
            wanted = null;
            sequences = null;
            accessions = null;
            releaseAfterPass();
        }
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new GenomeReader(contigsPerTaxid);
    }

    // Keeps the header and the bases of every contig of a wanted genome, each contig once.
    private class GenomeReader extends GDistReader {
        private ByteArrayOutputStream current;

        GenomeReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void contigStarted() {
            current = null;
            if (contigLeaf != null && wanted[contigLeaf.getPosition()]) {
                String accession = new String(target, 1, accessionEnd - 1, StandardCharsets.US_ASCII);
                ByteArrayOutputStream contig = new ByteArrayOutputStream();
                synchronized (accessions) {
                    if (accessions.add(accession)) {
                        current = contig;
                    }
                }
                if (current != null) {
                    current.write('>');
                    current.write(target, 1, accessionEnd - 1);
                    current.write('\n');
                }
            }
            if (current == null) {
                skipContig();
            }
        }

        // The bases of a line as they are, without the line end; no k-mers are formed.
        @Override
        protected void dataLine() {
            if (current != null) {
                int end = size;
                while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                    end--;
                }
                current.write(target, 0, end);
            }
        }

        // A contig is kept once it has ended, also the last one of a file.
        @Override
        protected void endContig() {
            super.endContig();
            keep();
        }

        private void keep() {
            if (current != null && contigLeaf != null) {
                current.write('\n');
                synchronized (sequences) {
                    ByteArrayOutputStream genome = sequences.computeIfAbsent(contigLeaf.getPosition(),
                            p -> new ByteArrayOutputStream());
                    try {
                        current.writeTo(genome);
                    } catch (IOException e) {
                        throw new RuntimeException(e);
                    }
                }
            }
            current = null;
        }

        // Not called, as dataLine() forms no k-mers.
        @Override
        protected boolean handleStore(long kmer) {
            return false;
        }
    }
}
