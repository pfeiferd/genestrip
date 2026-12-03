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
import org.metagene.genestrip.genbank.AssemblySummaryReader;
import org.metagene.genestrip.gdist.store.GDistLayout;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.AccessionTrie;
import org.metagene.genestrip.refseq.AssemblyInfo;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.refseq.ReferenceGenomes;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * The first pass of gdist: counts the bases of every contig of a data or genome node and lays out, per
 * node the genome distribution is measured at ({@code gd.rank}, see {@link GDistPositions#anchor}), one
 * genome and where its contigs start: the reference genome among the genomes at or below the node, and
 * where it has none among them the longest. The k-mers of the others get no position.
 * <p>
 * Which genome is a reference is read off RefSeq's assembly summary, as for
 * {@code refseq.genomesOnly=preferRefFirst}: a complete assembly through {@link AssemblyInfo#isReference()},
 * a draft through its WGS prefix ({@link ReferenceGenomes}). Where the summary is not in the RefSeq
 * directory, no genome is known as a reference and the longest is taken. A complete assembly is also
 * taken as one genome, its chromosomes and plasmids together; otherwise a genome is what the genome key
 * of {@link GenomeKeyTrie} groups.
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
                           ObjectGoal<AccessionTrie<AssemblyInfo>, P> assemblyMetaGoal, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, Goal.append(deps, assemblyMetaGoal));
        this.assemblyMetaGoal = assemblyMetaGoal;
    }

    private final ObjectGoal<AccessionTrie<AssemblyInfo>, P> assemblyMetaGoal;
    // Read before the pass, null where the assembly summary is missing.
    private AccessionTrie<AssemblyInfo> assemblies;
    private ReferenceGenomes references;

    // All contigs counted, by accession: the threads share it, a contig met twice counts once, and its
    // order is that of the accessions. After the layout the same contigs are the places.
    private AccessionTrie<GDistLayout.Place> contigs;
    // One key per genome key in a header, and one per assembly, so that a contig's genome is told
    // without making a string of it. Apart, so that an assembly and a genome key never meet.
    private AccessionTrie<GenomeKey> genomeKeys;
    private AccessionTrie<GenomeKey> assemblyKeys;
    // The genome of a contig whose node is its genome - a genome node, or a taxon with one genome only -
    // where no assembly tells it: one key per node, by position, made when first needed.
    private GenomeKey[] leafKeys;

    /** What tells a genome apart at its node; two keys are the same genome only if they are one object. */
    private static final class GenomeKey {
    }

    /** A contig as counted, and once laid out, its place. */
    private static final class Contig extends GDistLayout.Place {
        final int leafPos;
        final int anchorPos;
        // The contig's genome: the key of its assembly, of its node, or of its genome key.
        final GenomeKey genome;
        final boolean reference;
        long bases;

        Contig(int leafPos, int anchorPos, GenomeKey genome, boolean reference) {
            this.leafPos = leafPos;
            this.anchorPos = anchorPos;
            this.genome = genome;
            this.reference = reference;
        }

        void layOut(long offset, long length) {
            place(anchorPos, offset, length);
        }
    }

    /** A genome: the contigs of one node with one genome key. */
    private static final class Genome implements Comparable<Genome> {
        final int leafPos;
        final int anchorPos;
        // The position of its first contig in the order of the accessions, for a choice that does not
        // depend on the reading order.
        final int order;
        final List<Contig> contigs = new ArrayList<>();
        long length;
        boolean reference;

        Genome(int leafPos, int anchorPos, int order) {
            this.leafPos = leafPos;
            this.anchorPos = anchorPos;
            this.order = order;
        }

        void add(Contig contig) {
            contigs.add(contig);
            length += contig.bases;
            reference |= contig.reference;
        }

        // A reference genome first, then the longer genome; on a tie the one first in the order of the
        // accessions.
        @Override
        public int compareTo(Genome other) {
            if (reference != other.reference) {
                return reference ? -1 : 1;
            }
            int c = Long.compare(other.length, length);
            return c != 0 ? c : Integer.compare(order, other.order);
        }
    }

    @Override
    protected void doMakeThis() {
        try {
            prepare();
            readReferences();
            contigs = new AccessionTrie<>();
            genomeKeys = newKeyTrie();
            assemblyKeys = newKeyTrie();
            leafKeys = new GenomeKey[nodeCount];
            readFastas();
            List<GDistLayout.Place> counted = new ArrayList<>();
            // In the order of the accessions.
            contigs.collect(counted);
            set(layout(counted));
            if (getLogger().isInfoEnabled()) {
                getLogger().info(get().toString() + " (out of " + counted.size() + " contigs read)");
            }
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            contigs = null;
            genomeKeys = null;
            assemblyKeys = null;
            leafKeys = null;
            releaseAfterPass();
        }
    }

    // A trie that makes a new key for a key it has not met.
    private static AccessionTrie<GenomeKey> newKeyTrie() {
        return new AccessionTrie<GenomeKey>() {
            @Override
            protected GenomeKey createInGet(byte[] seq, int start, int end, Object createContext) {
                return new GenomeKey();
            }
        };
    }

    private void readReferences() throws IOException {
        File summary = new File(getProject().getCommon().getRefSeqDir(), AssemblySummaryReader.ASSEMLY_SUM_REFSEQ);
        if (summary.exists()) {
            assemblies = assemblyMetaGoal.get();
            references = new ReferenceGenomes(summary);
        } else if (getLogger().isWarnEnabled()) {
            getLogger().warn("No assembly summary " + summary + ": no genome is known as a reference genome, "
                    + "every species is laid out by its longest genome, and the replicons of a complete assembly "
                    + "- its chromosomes and plasmids - count as genomes of their own, so only the longest of "
                    + "them is laid out.");
        }
    }

    // Groups the contigs by genome, keeps per node the distribution is measured at one genome - the
    // reference genome among those at or below it, or else the longest - and lays out its contigs in
    // the order of their accessions, which is the order they come in. The genomes are grouped at that
    // node and not at their leaves, so that a complete assembly whose replicons sit at genome nodes of
    // their own is one genome; its source is the leaf of its first replicon.
    private GDistLayout layout(List<GDistLayout.Place> counted) {
        Map<GenomeKey, Genome> genomes = new HashMap<>();
        for (int i = 0; i < counted.size(); i++) {
            Contig contig = (Contig) counted.get(i);
            int order = i;
            genomes.computeIfAbsent(contig.genome, g -> new Genome(contig.leafPos, contig.anchorPos, order))
                    .add(contig);
        }
        Map<Integer, Genome> kept = new HashMap<>();
        for (Genome genome : genomes.values()) {
            kept.merge(genome.anchorPos, genome, (x, y) -> x.compareTo(y) <= 0 ? x : y);
        }
        int count = 0;
        int placed = 0;
        int referenceCount = 0;
        Map<Integer, Integer> sources = new HashMap<>();
        for (Genome genome : kept.values()) {
            if (genome.length == 0) {
                continue;
            }
            count++;
            if (genome.reference) {
                referenceCount++;
            }
            sources.put(genome.anchorPos, genome.leafPos);
            long offset = 0;
            for (Contig contig : genome.contigs) {
                contig.layOut(offset, genome.length);
                offset += contig.bases;
                placed++;
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Laid out by their reference genome: " + referenceCount + " of " + count + " nodes.");
        }
        return new GDistLayout(contigs, placed, count, sources);
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new CountingReader(contigsPerTaxid);
    }

    private class CountingReader extends GDistReader {
        private Contig current;

        CountingReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void contigStarted() {
            current = null;
            if (contigLeaf != null && contigAnchor != null) {
                // The trie is shared by the threads; a header is rare beside the lines of a contig.
                synchronized (contigs) {
                    if (contigs.get(target, 1, accessionEnd) == null) {
                        current = newContig();
                        contigs.set(target, 1, accessionEnd, current);
                    }
                }
            }
            if (current == null) {
                // No data or genome node, or counted before: its bases are not needed.
                skipContig();
            }
        }

        private GenomeKey leafKey(int pos) {
            synchronized (leafKeys) {
                GenomeKey key = leafKeys[pos];
                if (key == null) {
                    key = leafKeys[pos] = new GenomeKey();
                }
                return key;
            }
        }

        // The contig in the header, with what tells its genome, made without a string.
        private Contig newContig() {
            int keyEnd = 1 + GenomeKeyTrie.genomeKeyLength(target, 1, accessionEnd);
            AssemblyInfo info = assemblies == null ? null : assemblies.get(target, 1, keyEnd);
            boolean reference = (info != null && info.isReference())
                    || (references != null && references.isReferenceDraft(target, 1, accessionEnd));
            GenomeKey genome;
            if (isOneGenomePerTaxon()) {
                // The taxon is the genome, all its chromosomes together.
                genome = leafKey(contigLeaf.getPosition());
            } else if (info != null) {
                // A complete assembly is one genome, chromosomes and plasmids together, also where each
                // replicon has a genome node of its own.
                byte[] assembly = info.getKey();
                genome = assemblyKeys.get(assembly, 0, assembly.length, Boolean.TRUE);
            } else if (contigLeaf.getRankOrdinal() == Rank.GENOME.ordinal()) {
                genome = leafKey(contigLeaf.getPosition());
            } else {
                genome = genomeKeys.get(target, 1, keyEnd, Boolean.TRUE);
            }
            return new Contig(contigLeaf.getPosition(), contigAnchor.getPosition(), genome, reference);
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
