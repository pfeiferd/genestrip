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
package org.metagene.genestrip.gdist.goals;

import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.jaccard.GenomeKMers;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistIsolateJaccard;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Computes exactly the Jaccard indices the field estimates badly for the isolates {@code additional.txt}
 * hooks in, and adds them to the database file of gdist, as the entry
 * {@link GDistDBFile#ISOLATE_JACCARD_ENTRY}: of each isolate with each genome below its hook outside the
 * node of the isolates, a reference genome for instance, and of the isolates with each other if there are no
 * more than {@code gd.isolateJaccardMax} of them below a hook. The k-mers all isolates share with a genome
 * below the hook are at the hook, above the isolates' meeting nodes, where the field can only estimate.
 * {@code gdjaccard} takes these values in place of its estimates.
 * <p>
 * The tree comes from the database: the nodes of rank {@code ISOLATES}, their hooks and the genome nodes
 * below. The files come from the update's sources: those of the genomes from {@code extractrefseqcsv}, those
 * of the isolates from {@code additional.txt}. Each file is read once: the genomes below a hook are held,
 * and each isolate is compared with them as it is read. An isolate of the database without files means
 * that {@code additional.txt} has changed since the database was built. Without isolate lines the goal does
 * nothing.
 *
 * @param <P> the project type
 */
public class GDistIsolateJaccardGoal<P extends GSProject> extends FileGoal<P> {
    private final StoreGDistGoal<P> storeGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final FileGoal<P> extractCSVGoal;
    private final ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal;
    private final ObjectGoal<AdapterKMers, P> adapterKMersGoal;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param storeGoal        the goal that adds the rows to the database file of gdist
     * @param dbGoal           the goal loading the database of Genestrip; no dependency
     * @param extractCSVGoal   the goal listing the contigs {@code extractrefseqfasta} writes
     * @param additionalGoal   the goal of the files of {@code additional.txt}
     * @param adapterKMersGoal the goal of the adapter k-mers the database leaves out
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public GDistIsolateJaccardGoal(P project, GoalKey key, StoreGDistGoal<P> storeGoal, ObjectGoal<Database, P> dbGoal,
                                   FileGoal<P> extractCSVGoal, ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal,
                                   ObjectGoal<AdapterKMers, P> adapterKMersGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, storeGoal, extractCSVGoal, additionalGoal, adapterKMersGoal));
        this.storeGoal = storeGoal;
        this.dbGoal = dbGoal;
        this.extractCSVGoal = extractCSVGoal;
        this.additionalGoal = additionalGoal;
        this.adapterKMersGoal = adapterKMersGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(storeGoal.getFile());
    }

    @Override
    protected boolean isMade(File file) {
        try {
            return file.exists() && (!hasIsolateLines() || GDistDBFile.has(file, GDistDBFile.ISOLATE_JACCARD_ENTRY));
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * Returns whether {@code additional.txt} has isolate lines {@code <id>?<taxid> <file>}.
     *
     * @return whether it has
     * @throws IOException if the file cannot be read
     */
    protected boolean hasIsolateLines() throws IOException {
        File additional = getProject().getAdditionalFile();
        if (!additional.exists()) {
            return false;
        }
        try (CSVParser parser = AdditionalFastasGoal.FORMAT.parse(new InputStreamReader(
                StreamProvider.getInputStreamForFile(additional), StandardCharsets.UTF_8))) {
            for (CSVRecord record : parser) {
                if (record.get(0).indexOf(AdditionalFastasGoal.ISOLATE_MARK) >= 0) {
                    return true;
                }
            }
        }
        return false;
    }

    @Override
    protected void makeFile(File file) throws IOException {
        SmallTaxTree tree = dbGoal.get().getTaxTree();
        GenomeKMers reader = new GenomeKMers(getProject(), adapterKMersGoal.get());
        Map<SmallTaxIdNode, List<File>> files = reader.genomeFiles(tree,
                reader.contigs(extractCSVGoal.getFiles().get(0)));
        reader.addIsolates(tree, files, additionalGoal.get());
        int max = intConfigValue(GDistConfigKey.GD_ISOLATE_JACCARD_MAX);
        GDistIsolateJaccard res = new GDistIsolateJaccard();
        for (SmallTaxIdNode node : tree) {
            if (node.isIsolatesNode() && node.getParent() != null) {
                compare(node, files, reader, max, res);
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info(res.size() + " exact Jaccard indices of isolates. Adding "
                    + GDistDBFile.ISOLATE_JACCARD_ENTRY + " to " + file);
        }
        GDistDBFile.writeEntries(file, Collections.singletonMap(GDistDBFile.ISOLATE_JACCARD_ENTRY, res));
    }

    /**
     * Compares the isolates below a node of isolates with the genomes below its hook outside that node, and
     * with each other if there are no more than the given number of them.
     *
     * @param isolatesNode the node of the isolates
     * @param files        the files per genome node
     * @param reader       the reader of the k-mers
     * @param max          the most isolates compared with each other
     * @param res          where the indices go
     * @throws IOException if a file cannot be read
     */
    protected void compare(SmallTaxIdNode isolatesNode, Map<SmallTaxIdNode, List<File>> files, GenomeKMers reader,
                           int max, GDistIsolateJaccard res) throws IOException {
        SmallTaxIdNode hook = isolatesNode.getParent();
        List<SmallTaxIdNode> isolates = new ArrayList<>();
        Map<SmallTaxIdNode, long[]> genomes = new HashMap<>();
        for (Map.Entry<SmallTaxIdNode, List<File>> e : files.entrySet()) {
            SmallTaxIdNode n = e.getKey();
            if (below(n, isolatesNode)) {
                isolates.add(n);
            } else if (below(n, hook)) {
                genomes.put(n, reader.kmers(e.getValue()));
            }
        }
        for (SmallTaxIdNode leaf : isolatesNode.getSubNodes() == null ? new SmallTaxIdNode[0]
                : isolatesNode.getSubNodes()) {
            if (reader.isIsolate(leaf) && !files.containsKey(leaf)) {
                throw new IllegalStateException("No file in additional.txt for the isolate " + leaf.getName()
                        + " (" + leaf.getTaxId() + ") of the database: additional.txt has changed since the database"
                        + " was built.");
            }
        }
        boolean pairs = isolates.size() <= max;
        if (!pairs && getLogger().isWarnEnabled()) {
            getLogger().warn(isolates.size() + " isolates below " + hook.getTaxId() + ", more than gd.isolateJaccardMax = "
                    + max + ": the isolates are not compared with each other, their Jaccard indices stay estimated.");
        }
        List<long[]> held = new ArrayList<>();
        for (SmallTaxIdNode isolate : isolates) {
            long[] k = reader.kmers(files.get(isolate));
            for (Map.Entry<SmallTaxIdNode, long[]> g : genomes.entrySet()) {
                res.add(isolate.getTaxId(), g.getKey().getTaxId(), k.length, g.getValue().length,
                        reader.shared(k, g.getValue()));
            }
            if (pairs) {
                for (int j = 0; j < held.size(); j++) {
                    res.add(isolate.getTaxId(), isolates.get(j).getTaxId(), k.length, held.get(j).length,
                            reader.shared(k, held.get(j)));
                }
                held.add(k);
            }
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info(isolates.size() + " isolates below " + hook.getTaxId() + " compared with " + genomes.size()
                    + " genomes below it" + (pairs ? " and with each other." : "."));
        }
    }

    // Whether a node is at or below another.
    private boolean below(SmallTaxIdNode node, SmallTaxIdNode up) {
        for (SmallTaxIdNode n = node; n != null; n = n.getParent()) {
            if (n == up) {
                return true;
            }
        }
        return false;
    }

    @Override
    protected void doCleanThis() {
        try {
            File file = storeGoal.getFile();
            if (file.exists() && GDistDBFile.has(file, GDistDBFile.ISOLATE_JACCARD_ENTRY)) {
                GDistDBFile.writeEntries(file, Collections.singletonMap(GDistDBFile.ISOLATE_JACCARD_ENTRY, null));
            }
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    public boolean isAllowTransitiveClean() {
        return false;
    }
}
