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
package org.metagene.genestrip.finertree.refseq;

import org.metagene.genestrip.refseq.AbstractRefSeqFastaReader;
import org.metagene.genestrip.refseq.AbstractStoreFastaReader;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.util.ByteArrayUtil;

import java.util.Set;

/**
 * Abstract fasta reader for the finer-tree (FT) update phase. On top of the standard store reader it
 * resolves, for each fasta info line, the current leaf node of the refined {@link SmallTaxTree} that
 * a read's *k*-mers should be attributed to, descending from the plain tax node into id, file or data
 * refinement nodes depending on the enabled refinement flags.
 */
public abstract class AbstractUpdateFastaReader extends AbstractStoreFastaReader {
    private final boolean idNodes;
    private final boolean genomeNodes;
    private final boolean fileNodes;
    private final boolean dataNodes;

    /**
     * The refined leaf node the current fasta contig's k-mers are attributed to, as resolved by
     * {@link #updateLeafNode()}, or {@code null} if the contig is not covered by the refined tree.
     */
    protected SmallTaxTree.SmallTaxIdNode leafNode;

    /**
     * Creates an update fasta reader that resolves refined leaf nodes according to the given
     * refinement flags.
     *
     * @param bufferSize             the read buffer size in bytes
     * @param taxNodes               the tax nodes the database is built for
     * @param accessionMap           the map resolving accessions to tax ids
     * @param k                      the *k*-mer length
     * @param maxDust                the maximum dust (low-complexity) threshold for *k*-mers
     * @param kMerSampling               the step size between consecutive *k*-mers
     * @param assemblyAccessionsOnly    whether only genomic accessions are considered, dropping `NG_`, `NT_` and `NW_`
     * @param contigsPerTaxid        the trie tracking the covered contigs per tax id
     * @param enableLowerCaseBases   whether lower-case bases are treated as valid bases
     * @param idNodes                whether refinement into id nodes (by accession) is enabled
     * @param genomeNodes            whether refinement into genome nodes (by the genome key of the
     *                               accession) is enabled
     * @param fileNodes              whether refinement into file nodes (by file name) is enabled
     * @param dataNodes              whether refinement into the data child node is enabled
     */
    public AbstractUpdateFastaReader(int bufferSize, Set<TaxTree.TaxIdNode> taxNodes, AccessionMap accessionMap, int k, int maxDust, int kMerSampling, boolean assemblyAccessionsOnly, StringLong2DigitTrie contigsPerTaxid, boolean enableLowerCaseBases, boolean idNodes, boolean genomeNodes, boolean fileNodes, boolean dataNodes) {
        super(bufferSize, taxNodes, accessionMap, k, maxDust, kMerSampling, assemblyAccessionsOnly, contigsPerTaxid, enableLowerCaseBases);
        this.idNodes = idNodes;
        this.genomeNodes = genomeNodes;
        this.fileNodes = fileNodes;
        this.dataNodes = dataNodes;
    }

    /**
     * Returns the refined taxonomy tree whose nodes leaf resolution descends into.
     *
     * @return the refined {@link SmallTaxTree} used to resolve leaf nodes
     */
    protected abstract SmallTaxTree getTree();

    /**
     * Processes a fasta info line and additionally re-resolves the current refined leaf node.
     */
    @Override
    protected void infoLine() {
        super.infoLine();
        updateLeafNode();
    }

    /**
     * Returns whether a contig is resolved to its genome node, searched for by the contig's key from the
     * root of the tree, instead of to its taxon and the refinements below that. No by default, which is
     * how every pass over a database of Genestrip reads it.
     * <p>
     * It is the way out where the tree does not hold the contig's taxon at all: a tree estimated from
     * measured distances groups the genomes its own way, so the taxa of the reference collection are
     * mostly not in it, while the genomes are --- with the names and tax ids they have everywhere. A pass
     * that is to measure such a tree therefore resolves the genome and nothing above it.
     *
     * @return whether the genome node is searched for from the root
     */
    protected boolean isGenomeNodeFromRoot() {
        return false;
    }

    /**
     * Returns the genome node of the current contig, searched for by its key from the root of the tree,
     * taking a node named by the key and something more for the genome as well --- a tree built over the
     * taxonomy may name a genome by its accession and its species.
     *
     * @return the genome node, or {@code null} where the tree holds no such genome
     */
    protected SmallTaxTree.SmallTaxIdNode genomeNodeFromRoot() {
        if (getTree().getRoot() == null) {
            return null;
        }
        int pos = ByteArrayUtil.indexOf(target, 0, size, ' ');
        if (pos < 0) {
            pos = size;
        }
        int keyEnd = 1 + GenomeKeyTrie.genomeKeyLength(target, 1, pos);
        return getTree().getRoot().getDescendantWithKey(target, 1, keyEnd);
    }

    /**
     * Resolves {@link #leafNode} to the most specific refined node for the current read, starting from
     * the plain tax node and descending, in order, into an id node (matched by the accession in the
     * info line), a file node (matched by the source file name) and finally the data child node, as
     * far as the corresponding refinement flags are enabled and matching nodes exist. If the current
     * contig is not included, the leaf node is left unchanged.
     */
    protected void updateLeafNode() {
        if (includeContig) {
            leafNode = isGenomeNodeFromRoot() ? genomeNodeFromRoot()
                    : getTree().getNodeByTaxId(node.getTaxId());
            if (leafNode != null) {
                // Try to find id node first:
                // If we first try the file node via the file's name we may end up at the wrong node...
                if (idNodes) {
                    if (Rank.ID.ordinal() != leafNode.getRankOrdinal()) {
                        int pos = ByteArrayUtil.indexOf(target, 0, size, ' ');
                        if (pos < 0) {
                            pos = size;
                        }
                        SmallTaxTree.SmallTaxIdNode h = leafNode.getDescendantWithName(target, 1, pos);
                        if (h != null) {
                            leafNode = h;
                            return;
                        }
                    }
                }
                if (genomeNodes) {
                    if (Rank.GENOME.ordinal() != leafNode.getRankOrdinal()) {
                        SmallTaxTree.SmallTaxIdNode h;
                        if (isOneGenomePerTaxon()) {
                            // Named by its taxon, as ReworkingStoreFastaReader created it.
                            h = leafNode.getDescendantWithName(node.getTaxId());
                        } else {
                            int pos = ByteArrayUtil.indexOf(target, 0, size, ' ');
                            if (pos < 0) {
                                pos = size;
                            }
                            int keyEnd = 1 + GenomeKeyTrie.genomeKeyLength(target, 1, pos);
                            h = leafNode.getDescendantWithName(target, 1, keyEnd);
                        }
                        if (h != null) {
                            leafNode = h;
                            return;
                        }
                    }
                }
                if (fileNodes && file != null) {
                    if (Rank.FILE.ordinal() != leafNode.getRankOrdinal()) {
                        SmallTaxTree.SmallTaxIdNode h = leafNode.getDescendantWithName(file.getName());
                        if (h != null) {
                            leafNode = h;
                            return;
                        }
                    }
                }
                if (dataNodes) {
                    if (Rank.DATA.ordinal() != leafNode.getRankOrdinal()) {
                        SmallTaxTree.SmallTaxIdNode h = leafNode.getDataChild();
                        if (h != null) {
                            leafNode = h;
                            return;
                        }
                    }
                }
            }
        }
    }
}
