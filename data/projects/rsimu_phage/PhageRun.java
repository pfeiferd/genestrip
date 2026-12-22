import java.io.File;
import java.io.PrintStream;
import java.util.Map;

import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.gdist.GDistGoalKey;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.RSimuGoalKey;
import org.metagene.genestrip.rsimu.RSimuMaker;
import org.metagene.genestrip.rsimu.RSimuProject;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

// Drives the run of the model on simulated reads. Usage:
//   db   <base> <project>                 builds the database, the Jaccard field, and writes tree.csv and rows.csv
//   sim  <base> <project> <plan> <eps>    draws the samples of the plan at error rate eps and matches them
public class PhageRun {
    public static void main(String[] args) throws Exception {
        File base = new File(args[1]);
        String name = args[2];
        String[] fastqs = args[0].equals("match") ? java.util.Arrays.copyOfRange(args, 3, args.length) : null;
        RSimuProject project = new RSimuProject(new GSCommon(base), name, null, fastqs, null, null, null, null, null,
                null, null, true);
        if (args[0].equals("sim")) {
            project.initConfigParam(RSimuConfigKey.RS_PLAN, args[3]);
            project.initConfigParam(RSimuConfigKey.RS_ERROR_RATE, Double.parseDouble(args[4]));
        }
        RSimuMaker<RSimuProject> maker = new RSimuMaker<>(project);
        if (args[0].equals("match")) {
            maker.getGoal(GDistGoalKey.GD_MATCH).make();
            maker.dumpAll();
            System.exit(0);
        }
        if (args[0].equals("db")) {
            maker.getGoal(GDistGoalKey.GD_DB).make();
            maker.getGoal(GDistGoalKey.GD_JACCARD_CSV).make();
            Database db = ((ObjectGoal<Database, RSimuProject>) maker.getGoal(GSGoalKey.LOAD_DB)).get();
            SmallTaxTree tree = db.getTaxTree();
            KMerStore<SmallTaxIdNode> store = db.convertKMerStore();
            Map<SmallTaxIdNode, Long> counts = store.getNKmersPerTaxid();
            File dir = new File(base, "projects/" + name);
            try (PrintStream out = new PrintStream(new File(dir, "tree.csv"))) {
                out.println("taxid;parent;rank;name;db kmers");
                for (SmallTaxIdNode node : tree) {
                    Long c = counts.get(node);
                    out.println(node.getTaxId() + ";" + (node.getParent() == null ? "" : node.getParent().getTaxId()) + ";"
                            + (node.getRankOrdinal() < 0 ? "" : Rank.values()[node.getRankOrdinal()]) + ";"
                            + node.getName().replace(';', ',') + ";" + (c == null ? 0 : c));
                }
            }
            Map<String, long[][]> rows = (Map<String, long[][]>) GDistDBFile.readEntry(project.getDBFile(),
                    GDistDBFile.ROWS_ENTRY);
            try (PrintStream out = new PrintStream(new File(dir, "rows.csv"))) {
                out.println("node;index;at;kmers");
                for (Map.Entry<String, long[][]> e : rows.entrySet()) {
                    SmallTaxIdNode node = tree.getNodeByTaxId(e.getKey());
                    if (node == null) {
                        continue;
                    }
                    long[][] r = e.getValue();
                    for (int i = 0; i < r.length; i++) {
                        SmallTaxIdNode at = node;
                        for (int d = 0; d < r[i].length && at != null; d++, at = at.getParent()) {
                            if (r[i][d] != 0) {
                                out.println(e.getKey() + ";" + i + ";" + at.getTaxId() + ";" + r[i][d]);
                            }
                        }
                    }
                }
            }
        } else {
            // Two steps: the fastq map of Genestrip is read when the match goal lists its files, so the
            // samples and their map file must exist before a fresh maker asks for it.
            maker.getGoal(RSimuGoalKey.RS_SAMPLES).make();
            maker.dumpAll();
            RSimuProject p2 = new RSimuProject(new GSCommon(base), name, null, null, null, null, null, null, null,
                    null, null, true);
            p2.initConfigParam(RSimuConfigKey.RS_PLAN, args[3]);
            p2.initConfigParam(RSimuConfigKey.RS_ERROR_RATE, Double.parseDouble(args[4]));
            maker = new RSimuMaker<>(p2);
            maker.getGoal(RSimuGoalKey.RS_MATCH).make();
        }
        maker.dumpAll();
        System.exit(0);
    }
}
