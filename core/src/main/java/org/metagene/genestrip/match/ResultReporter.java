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
package org.metagene.genestrip.match;

import java.io.PrintStream;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.*;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import org.metagene.genestrip.util.ByteArrayUtil;

/**
 * Writes textual reports as semicolon-separated CSV: database/tax-tree information and
 * the per-tax-id match result. The result columns are driven reflectively by the
 * {@link MDCDescription} annotations on {@link CountsPerTaxid} getters.
 */
public class ResultReporter {
    private static final DecimalFormat DF = new DecimalFormat("0.00000000", new DecimalFormatSymbols(Locale.US));
    private static final CountsPerTaxid.ValueType[] VALUES = CountsPerTaxid.ValueType.values();

    /**
     * Creates a result reporter.
     */
    public ResultReporter() {
    }

    /**
     * Prints one CSV row per taxonomy node describing the database: level, name, rank,
     * tax id, stored k-mer count, requested flag and, if asked for, the evolutionary distances.
     * <p>
     * The distance columns are off unless {@code dbInfoWithDistance} says otherwise, the estimate
     * behind them not being settled yet; with them off nothing computes them either.
     *
     * @param database     the database whose store information is reported
     * @param out          the stream to write the CSV rows to
     * @param withDistance whether to compute and write the distance columns
     */
    public void printStoreInfo(Database database, PrintStream out, boolean withDistance) {
        Object2LongMap<String> stats = database.getStats();
        Map<SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> distanceInfoMap =
                withDistance ? new EvoDistanceEstimator().computeDistances(database) : null;

        out.print("pos;level;name;rank;taxid;stored kmers;requested;");
        out.print(withDistance ? "distance;distance portion;" : "");
        printStoreHeaderEnd(out);
        out.println();

        out.print("0;0;TOTAL;");
        out.print(Rank.NO_RANK);
        out.print(';');
        String md5 = database.getConfigInfo().getProperty(GSProject.DB_MD5);
        if (md5 != null) {
            out.print(md5);
        }
        out.print(';');
        out.print(stats.getLong(null));
        out.print(withDistance ? ";false;0;0;" : ";false;");
        printStoreRowEnd(null, out);
        out.println();

        int i = 1;
        Iterator<SmallTaxIdNode> it = database.getTaxTree().iterator();
        while (it.hasNext()) {
            SmallTaxIdNode taxNode = it.next();
            out.print(i++);
            out.print(';');
            out.print(taxNode.getLevel());
            out.print(';');
            out.print(taxNode.getName());
            out.print(';');
            out.print(taxNode.getRank());
            out.print(';');
            out.print(taxNode.getTaxId());
            out.print(';');
            out.print(stats.getOrDefault(taxNode.getTaxId(), 0L));
            out.print(';');
            out.print(taxNode.isRequested());
            out.print(';');
            if (withDistance) {
                EvoDistanceEstimator.DistanceInfo distanceInfo = distanceInfoMap.get(taxNode);
                out.print(DF.format(distanceInfo.getDistance()));
                out.print(';');
                out.print(DF.format(distanceInfo.getDistancePortion()));
                out.print(';');
            }
            printStoreRowEnd(taxNode, out);
            out.println();
        }
    }


    /**
     * Prints a Markdown table documenting every match-result column (its name and
     * description) as declared by the {@link MDCDescription} annotations.
     *
     * @param ps the stream to write the Markdown table to
     */
    public static void printMDColumnInfo(PrintStream ps) {
        printMDColumnInfo(ps, CountsPerTaxid.class);
    }

    /**
     * Prints a Markdown table describing the columns of the CSV files this reporter writes: those of
     * the annotated getters of {@link #getCountsClass()}.
     *
     * @param ps the stream to print to
     */
    public void printColumnInfo(PrintStream ps) {
        printMDColumnInfo(ps, getCountsClass());
    }

    /**
     * Returns the class whose getters annotated with {@link MDCDescription} give the columns of the CSV
     * file of a match: {@link CountsPerTaxid}, or a subclass that adds columns. A row whose counts are not
     * of that class leaves the added columns empty.
     *
     * @return the class
     */
    protected Class<? extends CountsPerTaxid> getCountsClass() {
        return CountsPerTaxid.class;
    }

    private static void printMDColumnInfo(PrintStream ps, Class<? extends CountsPerTaxid> countsClass) {
        ps.print('|');
        ps.print("Name");
        ps.print('|');
        ps.print("Description");
        ps.print('|');
        ps.println();

        ps.print('|');
        ps.print('-');
        ps.print('|');
        ps.print('-');
        ps.print('|');
        ps.println();

        for (MethodAndDescription methodAndDescription : getSortedMethodAndDescriptions(countsClass)) {
            MDCDescription description = methodAndDescription.getDescription();
            ps.print('|');
            if (description.pos() == 998) {
                int i = 0;
                for (CountsPerTaxid.ValueType type : VALUES) {
                    if (i++ > 0) {
                        ps.print(',');
                    }
                    ps.print('`');
                    ps.print(description.name() + " " + type.getName());
                    ps.print('`');
                }
            } else if (description.pos() == 999) {
                int i = 0;
                for (CountsPerTaxid.ValueType type : VALUES) {
                    if (i++ > 0) {
                        ps.print(',');
                    }
                    ps.print('`');
                    ps.print(description.name() + " " + type.getName());
                    ps.print('`');
                    ps.print(',');
                    ps.print('`');
                    ps.print(description.name() + " norm. " + type.getName());
                    ps.print('`');
                }
            } else {
                ps.print('`');
                ps.print(description.name());
                ps.print('`');
            }
            ps.print('|');
            ps.print(description.desc());
            ps.print('|');
            ps.println();
        }
    }

    private static List<MethodAndDescription> getSortedMethodAndDescriptions(Class<?> countsClass) {
        List<MethodAndDescription> methodAndDescriptions = new ArrayList<>();
        Method[] methods = countsClass.getMethods();
        for (Method method : methods) {
            MDCDescription description = method.getAnnotation(MDCDescription.class);
            if (description != null) {
                methodAndDescriptions.add(new MethodAndDescription(method, description));
            }
        }
        Collections.sort(methodAndDescriptions);
        return methodAndDescriptions;
    }

    /**
     * Prints the match result as CSV: a header row of column names followed by one row
     * per tax id, with values obtained reflectively from the annotated getters.
     *
     * @param res the matching result to report
     * @param out the stream to write the CSV rows to
     */
    public void printMatchResult(MatchingResult res, PrintStream out) {
        List<MethodAndDescription> methodAndDescriptions = getSortedMethodAndDescriptions(getCountsClass());

        for (MethodAndDescription methodAndDescription : methodAndDescriptions) {
            MDCDescription description = methodAndDescription.getDescription();
            if (description.pos() == 998) {
                for (CountsPerTaxid.ValueType type : VALUES) {
                    out.print(description.name());
                    out.print(' ');
                    out.print(type.getName());
                    out.print(';');
                }
            } else if (description.pos() == 999) {
                for (CountsPerTaxid.ValueType type : VALUES) {
                    out.print(description.name());
                    out.print(' ');
                    out.print(type.getName());
                    out.print(';');
                    out.print(description.name());
                    out.print(" norm. ");
                    out.print(type.getName());
                    out.print(';');
                }
            } else {
                out.print(methodAndDescription.getDescription().name());
                out.print(';');
            }
        }
        printHeaderEnd(out);
        out.println();

        List<CountsPerTaxid> values = new ArrayList<>(res.getTaxid2Stats().values());
        Collections.sort(values);
        for (CountsPerTaxid counts : values) {
            for (MethodAndDescription methodAndDescription : methodAndDescriptions) {
                MDCDescription description = methodAndDescription.getDescription();
                if (description.pos() == 998) {
                    for (CountsPerTaxid.ValueType type : VALUES) {
                        double v = counts.getNormalizedFor(type);
                        if (!Double.isNaN(v) && !Double.isInfinite(v) && counts.getPos() != 0) {
                            out.print(v);
                        }
                        out.print(';');
                    }
                } else if (description.pos() == 999) {
                    for (CountsPerTaxid.ValueType type : VALUES) {
                        CountsPerTaxid.AccValues accValues = counts.getAccValuesFor(type);
                        if (accValues != null) {
                            out.print(accValues.getAccumulated());
                        }
                        out.print(';');
                        if (accValues != null) {
                            out.print(accValues.getAccumulatedNormalized());
                        }
                        out.print(';');
                    }
                } else if (!methodAndDescription.getMethod().getDeclaringClass().isInstance(counts)) {
                    // A column of a subclass, and counts that are not of it.
                    out.print(';');
                } else {
                    Method method = methodAndDescription.getMethod();
                    try {
                        Object value = method.invoke(counts);
                        if (value instanceof Double) {
                            double v = ((Double) value).doubleValue();
                            if (!Double.isNaN(v) && !Double.isInfinite(v) && (counts.getPos() != 0 || description.pos() == 13)) {
                                out.print(v);
                            }
                        } else if (value instanceof byte[]) {
                            ByteArrayUtil.print((byte[]) value, out);
                        } else {
                            out.print(value == null ? "" : value.toString());
                        }
                        out.print(';');
                    } catch (IllegalAccessException e) {
                        throw new RuntimeException(e);
                    } catch (InvocationTargetException e) {
                        throw new RuntimeException(e);
                    }
                }
            }
            printRowEnd(counts, out);
            out.println();
        }
    }

    /**
     * Hook for subclasses to append further columns to the header of {@link #printStoreInfo}; does
     * nothing by default. Each column must end with {@code ';'}.
     *
     * @param out the stream to write to
     */
    protected void printStoreHeaderEnd(PrintStream out) {
    }

    /**
     * Hook for subclasses to append further columns to a row of {@link #printStoreInfo}; does nothing
     * by default. Each column must end with {@code ';'}.
     *
     * @param node the node of the row, or {@code null} for the total row
     * @param out  the stream to write to
     */
    protected void printStoreRowEnd(SmallTaxIdNode node, PrintStream out) {
    }

    /**
     * Called at the end of the header line of {@link #printMatchResult}, so that a subclass can add
     * columns. Each column is to end with {@code ';'}. Prints nothing by default.
     *
     * @param out the stream the CSV rows are written to
     */
    protected void printHeaderEnd(PrintStream out) {
    }

    /**
     * Called at the end of every row of {@link #printMatchResult}, with the counts of the row's tax id,
     * so that a subclass can add the values of the columns of {@link #printHeaderEnd}. Prints nothing by
     * default.
     *
     * @param counts the counts the row is about
     * @param out    the stream the CSV rows are written to
     */
    protected void printRowEnd(CountsPerTaxid counts, PrintStream out) {
    }

    private static class MethodAndDescription implements Comparable<MethodAndDescription> {
        Method method;
        MDCDescription description;

        public MethodAndDescription(Method method, MDCDescription description) {
            this.method = method;
            this.description = description;
        }

        @Override
        public int compareTo(MethodAndDescription o) {
            return this.description.pos() - o.description.pos();
        }

        public MDCDescription getDescription() {
            return description;
        }

        public Method getMethod() {
            return method;
        }
    }
}
