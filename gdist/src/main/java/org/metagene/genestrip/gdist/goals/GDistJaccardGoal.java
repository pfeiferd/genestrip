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
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.finertree.goals.KMerIntersectCountGoal.IntersectionsPerNode;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.jaccard.JaccardComputer;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistIsolateJaccard;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;

/**
 * Computes the Jaccard field of the database and adds it to the database file, as the entry
 * {@link GDistDBFile#JACCARD_ENTRY}: the Jaccard index of every pair of genomes the rows of the topic
 * model were computed for. No genome is read: the field comes from the rows, the k-mers per node and
 * the counts of the k-mer index of Genestrip-FT, see {@link JaccardComputer}.
 *
 * @param <P> the type of the project
 */
public class GDistJaccardGoal<P extends GSProject> extends FileGoal<P> {
    private final StoreGDistGoal<P> storeGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<IntersectionsPerNode, P> intersectionsGoal;

    /**
     * Creates the goal.
     *
     * @param project           the project
     * @param key               the goal key
     * @param storeGoal         the goal that adds the rows of the topic model to the database file
     * @param dbGoal            the goal loading the database. It is no dependency, as cleaning this goal
     *                          must not reach the database; it is asked for when the field is computed.
     * @param intersectionsGoal the goal counting what the child subtrees of a node share, on the same
     *                          database; no dependency either
     * @param deps              further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardGoal(P project, GoalKey key, StoreGDistGoal<P> storeGoal, ObjectGoal<Database, P> dbGoal,
                            ObjectGoal<IntersectionsPerNode, P> intersectionsGoal, Goal<P>... deps) {
        this(project, key, storeGoal, dbGoal, intersectionsGoal, null, deps);
    }

    /**
     * Creates the goal with the exact Jaccard indices of the isolates, which it takes in place of its
     * estimates.
     *
     * @param project            the project
     * @param key                the goal key
     * @param storeGoal          as for the other constructor
     * @param dbGoal             as for the other constructor
     * @param intersectionsGoal  as for the other constructor
     * @param isolateJaccardGoal the goal of the exact Jaccard indices of the isolates, or {@code null}
     * @param deps               further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardGoal(P project, GoalKey key, StoreGDistGoal<P> storeGoal, ObjectGoal<Database, P> dbGoal,
                            ObjectGoal<IntersectionsPerNode, P> intersectionsGoal,
                            GDistIsolateJaccardGoal<P> isolateJaccardGoal, Goal<P>... deps) {
        super(project, key, isolateJaccardGoal == null ? Goal.append(deps, storeGoal)
                : Goal.append(deps, storeGoal, isolateJaccardGoal));
        this.storeGoal = storeGoal;
        this.dbGoal = dbGoal;
        this.intersectionsGoal = intersectionsGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(storeGoal.getFile());
    }

    @Override
    protected boolean isMade(File file) {
        try {
            return file.exists() && GDistDBFile.has(file, GDistDBFile.JACCARD_ENTRY);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    @SuppressWarnings("unchecked")
    protected void makeFile(File file) throws IOException {
        Map<String, long[][]> rows = (Map<String, long[][]>) GDistDBFile.readEntry(file, GDistDBFile.ROWS_ENTRY);
        if (rows == null) {
            throw new IllegalStateException("No rows of the topic model in " + file
                    + (booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS) ? "" : ": gd.topicRows is off"));
        }
        long genomes = 0;
        for (long[][] nodeRows : rows.values()) {
            genomes += nodeRows.length;
        }
        int max = intConfigValue(GDistConfigKey.GD_JACCARD_MAX_GENOMES);
        if (genomes > max) {
            throw new IllegalStateException("The Jaccard field of " + genomes + " genomes has "
                    + GDistJaccard.pairs(genomes) + " pairs: more genomes than gd.jaccardMaxGenomes = " + max);
        }
        Database db = dbGoal.get();
        Map<String, long[]> distinct = (Map<String, long[]>) GDistDBFile.readEntry(file, GDistDBFile.DISTINCT_ENTRY);
        GDistJaccard jaccard = createComputer(db, intersectionsGoal.get()).compute(rows, distinct);
        int exact = takeExact(jaccard,
                (GDistIsolateJaccard) GDistDBFile.readEntry(file, GDistDBFile.ISOLATE_JACCARD_ENTRY));
        if (getLogger().isInfoEnabled()) {
            long[] kinds = new long[4];
            for (int j = 1; j < jaccard.getGenomes(); j++) {
                for (int i = 0; i < j; i++) {
                    kinds[jaccard.getKind(i, j)]++;
                }
            }
            getLogger().info("Jaccard field of " + jaccard.getGenomes() + " genomes: " + kinds[GDistJaccard.COUNTED]
                    + " pairs counted at their meeting node, " + kinds[GDistJaccard.SCALED] + " scaled, "
                    + kinds[GDistJaccard.ESTIMATED] + " estimated, " + exact + " exact. Adding "
                    + GDistDBFile.JACCARD_ENTRY + " to " + file);
        }
        GDistDBFile.writeEntries(file, Collections.singletonMap(GDistDBFile.JACCARD_ENTRY, jaccard));
    }

    /**
     * Creates the computer of the field.
     *
     * @param db            the database
     * @param intersections the counts of the k-mer index
     * @return the computer
     */
    /**
     * Sets the exact Jaccard indices of the isolates in place of the field's estimates.
     *
     * @param jaccard the field
     * @param exact   the exact indices, or {@code null}
     * @return the number of pairs set
     */
    protected int takeExact(GDistJaccard jaccard, GDistIsolateJaccard exact) {
        if (exact == null) {
            return 0;
        }
        int res = 0;
        for (int i = 0; i < exact.size(); i++) {
            int a = jaccard.getGenome(exact.getTaxId1(i), 0);
            int b = jaccard.getGenome(exact.getTaxId2(i), 0);
            if (a >= 0 && b >= 0 && a != b) {
                jaccard.set(Math.min(a, b), Math.max(a, b), exact.getJaccard(i), GDistJaccard.EXACT);
                res++;
            }
        }
        return res;
    }

    protected JaccardComputer createComputer(Database db, IntersectionsPerNode intersections) {
        return new JaccardComputer(db.getTaxTree(), db.getStats(), intersections, getIndexFpp());
    }

    /**
     * Returns the false positive probability of the k-mer index, which the counts are corrected with:
     * the one the index was sized for.
     *
     * @return the probability
     */
    protected double getIndexFpp() {
        return doubleConfigValue(FTConfigKey.FT_INDEX_BLOOM_FILTER_FPP);
    }

    @Override
    protected void doCleanThis() {
        try {
            File file = getFile();
            if (isMade(file)) {
                GDistDBFile.writeEntries(file, Collections.singletonMap(GDistDBFile.JACCARD_ENTRY, null));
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
