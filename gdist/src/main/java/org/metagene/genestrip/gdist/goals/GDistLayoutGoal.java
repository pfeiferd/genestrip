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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.gdist.store.GDistLayout;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * The first pass of gdist: counts the bases of every contig of a data or genome node and lays out, per
 * genome that defines positions, where its contigs start. A genome node's genome is laid out; of a data
 * node's genomes only the longest, the k-mers of the others get no position.
 * <p>
 * Only the lengths of the sequence lines are added up: no k-mer is formed in this pass.
 * <p>
 * The contigs of an assembly are spread over the release files and so over the reading threads, which
 * is why the offsets are not taken in reading order but in the order of the accessions.
 *
 * @param <P> the project type
 */
public class GDistLayoutGoal<P extends FTProject> extends AbstractGDistGoal<GDistLayout, P> {
    @SafeVarargs
    public GDistLayoutGoal(P project, GoalKey key, ExecutionContext bundle,
                           ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                           ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                           ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                           ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                           Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, deps);
    }

    /** A contig as counted. */
    private static final class Contig {
        final String accession;
        final int leafPos;
        final String genomeKey;
        long bases;

        Contig(String accession, int leafPos, String genomeKey) {
            this.accession = accession;
            this.leafPos = leafPos;
            this.genomeKey = genomeKey;
        }
    }

    /** A genome: the contigs of one node with one genome key. */
    private static final class Genome implements Comparable<Genome> {
        final int leafPos;
        final String key;
        final List<Contig> contigs = new ArrayList<>();
        long length;

        Genome(int leafPos, String key) {
            this.leafPos = leafPos;
            this.key = key;
        }

        void add(Contig contig) {
            contigs.add(contig);
            length += contig.bases;
        }

        // The longer genome first; on a tie the smaller key, so that the choice does not depend on
        // the reading order.
        @Override
        public int compareTo(Genome other) {
            int c = Long.compare(other.length, length);
            return c != 0 ? c : key.compareTo(other.key);
        }

        @Override
        public boolean equals(Object o) {
            if (!(o instanceof Genome)) {
                return false;
            }
            Genome g = (Genome) o;
            return leafPos == g.leafPos && key.equals(g.key);
        }

        @Override
        public int hashCode() {
            return 31 * leafPos + key.hashCode();
        }
    }

    @Override
    protected void doMakeThis() {
        try {
            prepare();
            readFastas();
            Map<String, Contig> contigs = new HashMap<>();
            for (GenomeStoreReader reader : readers) {
                // A contig met twice, in two files, counts once.
                for (Map.Entry<String, Contig> e : ((CountingReader) reader).contigs.entrySet()) {
                    contigs.merge(e.getKey(), e.getValue(), (a, b) -> a.bases >= b.bases ? a : b);
                }
            }
            set(layout(contigs.values()));
            if (getLogger().isInfoEnabled()) {
                getLogger().info(get().toString() + " (out of " + contigs.size() + " contigs read)");
            }
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            releaseAfterPass();
        }
    }

    // Groups the contigs by genome, keeps per node one genome - for a genome node its only one, for a
    // data node the longest - and lays out its contigs in the order of their accessions.
    private static GDistLayout layout(Collection<Contig> contigs) {
        Map<Genome, Genome> genomes = new HashMap<>();
        for (Contig contig : contigs) {
            Genome genome = new Genome(contig.leafPos, contig.genomeKey);
            genomes.computeIfAbsent(genome, g -> g).add(contig);
        }
        Map<Integer, Genome> kept = new HashMap<>();
        for (Genome genome : genomes.values()) {
            kept.merge(genome.leafPos, genome, (a, b) -> a.compareTo(b) <= 0 ? a : b);
        }
        Map<String, GDistLayout.Place> places = new HashMap<>();
        int count = 0;
        for (Genome genome : kept.values()) {
            if (genome.length == 0) {
                continue;
            }
            count++;
            genome.contigs.sort(Comparator.comparing(c -> c.accession));
            long offset = 0;
            for (Contig contig : genome.contigs) {
                places.put(contig.accession, new GDistLayout.Place(genome.leafPos, offset, genome.length));
                offset += contig.bases;
            }
        }
        return new GDistLayout(places, count);
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new CountingReader(contigsPerTaxid);
    }

    private class CountingReader extends GDistReader {
        // Per reader, so that the threads do not contend; merged after the pass.
        private final Map<String, Contig> contigs = new HashMap<>();
        private Contig current;

        CountingReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void contigStarted() {
            current = null;
            if (contigLeaf != null && !contigs.containsKey(accession)) {
                current = new Contig(accession, contigLeaf.getPosition(), genomeKey);
                contigs.put(accession, current);
            } else {
                // No data or genome node, or counted before: its k-mers are not needed.
                skipContig();
            }
        }

        // The bases of a line are added up as they are, without the line end; no k-mers are formed.
        @Override
        protected void dataLine() {
            if (current != null) {
                int end = size;
                while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                    end--;
                }
                current.bases += end;
            }
        }

        // Not called, as dataLine() forms no k-mers.
        @Override
        protected boolean handleStore(long kmer) {
            return false;
        }
    }
}
