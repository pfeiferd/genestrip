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

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.gdist.goals.AbstractGDistGoal;
import org.metagene.genestrip.goals.refseq.DBGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.rsimu.RSimuProject;
import org.metagene.genestrip.rsimu.match.HoldOutCarriers;
import org.metagene.genestrip.rsimu.sim.GenomeFastaReader;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.CGAT;


/**
 * Finds the carriers of the k-mers of the genomes the plan holds out (see {@link HoldOutCarriers}). The
 * k-mers are those of the contigs {@link RSimuExtractGoal} extracted for them. One pass over the files
 * the database was built from then records, for each such k-mer, the nodes of every genome carrying it,
 * placed as gdist's rows of the topic model place a genome: its genome or data node where the
 * selection entered it, otherwise, if the update reads it, the lowest node of the database's tree
 * above its taxon.
 * <p>
 * As a check, the lowest common ancestor of all carriers of a k-mer is compared with the node the
 * database stores it at; the two should agree, and the log says how often they do.
 *
 * @param <P> the project type
 */
public class RSimuCarriersGoal<P extends RSimuProject> extends AbstractGDistGoal<HoldOutCarriers, P> {
    private final ObjectGoal<SamplePlan, P> planGoal;
    private final RSimuSamplesGoal<P> samplesGoal;
    // Held during the pass.
    private HoldOutCarriers carriers;
    private GSConfigKey.UpdateScope updateScope;
    private Set<TaxTree.TaxIdNode> selectedTaxNodes;
    private Set<TaxTree.TaxIdNode> excludedTaxNodes;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param planGoal         the goal of the sample plan
     * @param samplesGoal      the goal drawing the samples, which knows the extracted contigs of a genome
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
    public RSimuCarriersGoal(P project, GoalKey key, ObjectGoal<SamplePlan, P> planGoal,
                             RSimuSamplesGoal<P> samplesGoal, ExecutionContext bundle,
                             ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                             ObjectGoal<TaxNodeSelection, P> taxNodesGoal, RefSeqFnaFilesDownloadGoal fnaFilesGoal,
                             ObjectGoal<Map<File, TaxTree.TaxIdNode>, P> additionalGoal,
                             ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> storeGoal,
                             Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, fnaFilesGoal, additionalGoal, accessionMapGoal,
                storeGoal, true, Goal.append(deps, planGoal));
        this.planGoal = planGoal;
        this.samplesGoal = samplesGoal;
    }

    @Override
    protected void doMakeThis() {
        try {
            SmallTaxTree dbTree = storeGoal.get().getTaxTree();
            SamplePlan plan = planGoal.get();
            Map<SmallTaxIdNode, List<File>> files = samplesGoal.getContigFiles(dbTree);
            Set<SmallTaxIdNode> heldOut = new LinkedHashSet<>();
            for (String sample : plan.getSamples()) {
                for (SamplePlan.Genome genome : plan.getGenomes(sample, dbTree)) {
                    if (genome.getLine().isHoldOut()) {
                        heldOut.add(genome.getNode());
                    }
                }
            }
            prepare();
            carriers = new HoldOutCarriers(nodeByPos, heldOut);
            int k = intConfigValue(GSConfigKey.KMER_SIZE);
            for (SmallTaxIdNode genome : heldOut) {
                List<File> contigFiles = files.get(genome);
                if (contigFiles == null) {
                    throw new IllegalStateException("No extracted contig for the held-out genome node "
                            + genome.getTaxId() + ".");
                }
                for (File f : contigFiles) {
                    for (byte[] contig : readContigs(f)) {
                        registerKMers(contig, k);
                    }
                }
            }
            updateScope = (GSConfigKey.UpdateScope) configValue(GSConfigKey.UPDATE_SCOPE);
            TaxNodeSelection selection = taxNodesGoal.get();
            selectedTaxNodes = selection.getSelected();
            excludedTaxNodes = selection.getExcluded();
            readFastas();
            check();
            set(carriers);
        } catch (IOException e) {
            throw new RuntimeException(e);
        } finally {
            carriers = null;
            releaseAfterPass();
        }
    }

    // Compares the lowest common ancestor of all carriers of each k-mer with the node the database
    // stores it at, and logs how often they agree.
    private void check() {
        long stored = 0;
        long agree = 0;
        long[] kmers = carriers.kmers();
        for (long kmer : kmers) {
            SmallTaxIdNode at = kMerSortedArray.getLong(kmer, null);
            if (at != null) {
                stored++;
                if (carriers.placeWithout(kmer, null) == at) {
                    agree++;
                }
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Carriers of " + kmers.length + " k-mers of " + "held-out genomes; " + stored
                    + " of them stored in the database, and for " + agree
                    + " the lowest common ancestor of the carriers is the node they are stored at.");
        }
    }

    /**
     * Reads the contigs of an extracted FASTA file.
     *
     * @param file the file
     * @return the contigs
     * @throws IOException if reading fails
     */
    protected List<byte[]> readContigs(File file) throws IOException {
        try (InputStream in = StreamProvider.getInputStreamForFile(file)) {
            return new GenomeFastaReader(intConfigValue(GSConfigKey.FASTA_LINE_SIZE_BYTES)).readContigs(in);
        }
    }

    // Registers the canonical k-mers of a contig as k-mers to find carriers for.
    private void registerKMers(byte[] contig, int k) {
        int[] badPos = new int[1];
        long kmer = -1;
        long reverse = -1;
        for (int i = 0; i + k <= contig.length; i++) {
            if (kmer == -1) {
                kmer = CGAT.kMerToLongStraight(contig, i, k, badPos);
                if (kmer == -1) {
                    i = badPos[0];
                    continue;
                }
                reverse = CGAT.kMerToLongReverse(contig, i, k, null);
            } else {
                byte base = contig[i + k - 1];
                kmer = CGAT.nextKMerStraight(kmer, base, k);
                if (kmer == -1) {
                    i += k - 1;
                    continue;
                }
                reverse = CGAT.nextKMerReverse(reverse, base, k);
            }
            carriers.register(CGAT.standardKMer(kmer, reverse));
        }
    }

    @Override
    protected GenomeStoreReader newReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
        return new CarrierReader(contigsPerTaxid);
    }

    // Records, for every k-mer of a held-out genome, the node of each contig that carries it.
    private class CarrierReader extends GDistReader {
        private boolean selected;
        private SmallTaxIdNode carrier;

        CarrierReader(AbstractRefSeqFastaReader.StringLong2DigitTrie contigsPerTaxid) {
            super(contigsPerTaxid);
        }

        @Override
        protected void updateLeafNode() {
            selected = includeContig;
            super.updateLeafNode();
        }

        // As gdist's rows place a genome: where the selection took the contig, at its leaf; otherwise, if
        // the update reads it, at the lowest node of the tree above its taxon.
        @Override
        protected void contigStarted() {
            carrier = null;
            if (selected) {
                carrier = leafNode != null ? leafNode : lowestInTree(node);
            } else if (node != null && DBGoal.isContigInScope(updateScope, selectedTaxNodes, excludedTaxNodes, node,
                    isRefSeqReleaseContig())) {
                carrier = lowestInTree(node);
                if (carrier != null) {
                    includeContig = true;
                }
            }
            if (carrier == null) {
                skipContig();
            }
        }

        private SmallTaxIdNode lowestInTree(TaxTree.TaxIdNode taxon) {
            for (TaxTree.TaxIdNode n = taxon; n != null; n = n.getParent()) {
                SmallTaxIdNode small = tree.getNodeByTaxId(n.getTaxId());
                if (small != null) {
                    return small;
                }
            }
            return null;
        }

        @Override
        protected boolean handleStore(long kmer) {
            if (carriers.isRegistered(kmer)) {
                carriers.add(kmer, carrier);
            }
            return false;
        }
    }
}
