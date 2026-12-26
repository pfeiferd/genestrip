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
package org.metagene.genestrip.finertree.goals;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.ObjectInputStream;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;

import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.probfilter.BloomFilter;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Splits the k-mers below every hook of isolates ({@code ft.isolatesSplit}) by the Bloom filters of
 * {@link IsolateFiltersGoal}: all other children of the hook h are moved below its node of isolates k, beside
 * the isolates, and of the k-mers at h only those every filter of the hook holds, those all children carry,
 * stay at h; the others go to k. h then has k as its only child, so the k-mer index of FT has nothing to do
 * there; FT refines k with the rest, clustering the isolates and the genomes of the hook together.
 * <p>
 * The database is changed in place, as the update of FT does, and the goal loading it is cleaned, so that
 * it is loaded again when asked for. With {@code ft.isolatesSplit} off, the goal passes the loaded database
 * on unchanged; as it is the same object then, cleaning this goal cleans the goal loading it as well.
 *
 * @param <P> the project type
 */
public class IsolatesSplitGoal<P extends FTProject> extends ObjectGoal<Database, P> {
    private final ObjectGoal<Database, P> storeGoal;
    private final IsolateFiltersGoal<P> filtersGoal;
    // Whether this goal holds the database of storeGoal itself, passed on unchanged.
    private boolean passedOn;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param storeGoal   the goal loading the database
     * @param filtersGoal the goal writing the Bloom filters of the k-mers all children of a hook carry
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public IsolatesSplitGoal(P project, GoalKey key, ObjectGoal<Database, P> storeGoal,
                             IsolateFiltersGoal<P> filtersGoal, Goal<P>... deps) {
        super(project, key, append(deps, storeGoal, filtersGoal));
        this.storeGoal = storeGoal;
        this.filtersGoal = filtersGoal;
    }

    @Override
    protected void doMakeThis() {
        if (!booleanConfigValue(FTConfigKey.ISOLATES_SPLIT)) {
            passedOn = true;
            set(storeGoal.get());
            return;
        }
        passedOn = false;
        Map<String, List<BloomFilter>> filters;
        try {
            filters = readFilters(filtersGoal.getFiles().get(0));
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        Database database = storeGoal.get();
        SmallTaxTree tree = database.getTaxTree();
        Map<String, SmallTaxIdNode[]> subNodes = new HashMap<>();
        // Per hook's store index, the store index of its node of isolates and the hook's filters.
        Map<Integer, Integer> kByH = new HashMap<>();
        Map<Integer, List<BloomFilter>> filtersByH = new HashMap<>();
        for (SmallTaxIdNode k : tree) {
            if (!k.isIsolatesNode() || k.getParent() == null) {
                continue;
            }
            SmallTaxIdNode h = k.getParent();
            List<BloomFilter> hFilters = filters.get(h.getTaxId());
            if (hFilters == null || hFilters.isEmpty()) {
                if (getLogger().isWarnEnabled()) {
                    getLogger().warn("No filters for the hook " + h.getTaxId() + ": its k-mers are not split.");
                }
                continue;
            }
            List<SmallTaxIdNode> below = new ArrayList<>();
            for (SmallTaxIdNode c : h.getSubNodes()) {
                if (c != k) {
                    below.add(c);
                }
            }
            if (k.getSubNodes() != null) {
                for (SmallTaxIdNode c : k.getSubNodes()) {
                    below.add(c);
                }
            }
            subNodes.put(h.getTaxId(), new SmallTaxIdNode[] { k });
            subNodes.put(k.getTaxId(), below.toArray(new SmallTaxIdNode[0]));
            kByH.put(h.getStoreIndex(), k.getStoreIndex());
            filtersByH.put(h.getStoreIndex(), hFilters);
        }
        if (!kByH.isEmpty()) {
            KMerStore<String> store = database.getKmerStore();
            long[] counts = new long[2];
            store.visit((s, kmer, index, pos) -> {
                Integer k = kByH.get(index);
                if (k != null) {
                    for (BloomFilter f : filtersByH.get(index)) {
                        if (!f.containsLong(kmer)) {
                            s.setIndexAtPosition(pos, k);
                            counts[1]++;
                            return;
                        }
                    }
                    counts[0]++;
                }
            });
            tree.setSubNodes(subNodes);
            store.invalidateNKmersPerTaxid();
            if (getLogger().isInfoEnabled()) {
                getLogger().info(kByH.size() + " hooks of isolates split: " + counts[0] + " k-mers all children carry"
                        + " stay at the hooks, " + counts[1] + " go to the nodes of isolates.");
            }
        }
        set(database);
        // The database has been changed in place.
        storeGoal.cleanThis();
    }

    @Override
    public boolean isWeakDependency(Goal<P> toGoal) {
        // With ft.isolatesSplit off, the filters are not needed and their files not written.
        return super.isWeakDependency(toGoal)
                || (toGoal == filtersGoal && !booleanConfigValue(FTConfigKey.ISOLATES_SPLIT));
    }

    @Override
    protected void doCleanThis() {
        super.doCleanThis();
        if (passedOn) {
            // The goals working on this database may have changed it in place, as the update of FT does.
            storeGoal.cleanThis();
        }
    }

    // The filters per hook's tax id, from the zip file of IsolateFiltersGoal.
    @SuppressWarnings("unchecked")
    private Map<String, List<BloomFilter>> readFilters(File file) throws IOException {
        Map<String, List<BloomFilter>> res = new HashMap<>();
        if (!file.exists()) {
            return res;
        }
        try (ZipInputStream zip = new ZipInputStream(new FileInputStream(file))) {
            for (ZipEntry e = zip.getNextEntry(); e != null; e = zip.getNextEntry()) {
                ObjectInputStream in = new ObjectInputStream(zip);
                try {
                    res.put(e.getName(), (List<BloomFilter>) in.readObject());
                } catch (ClassNotFoundException ex) {
                    throw new IOException(ex);
                }
            }
        }
        return res;
    }
}
