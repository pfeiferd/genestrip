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
package org.metagene.genestrip.goals.refseq;

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import me.tongfei.progressbar.ProgressBar;
import org.apache.batik.dom.GenericDOMImplementation;
import org.apache.batik.svggen.SVGGraphics2D;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.TaxTreePainter;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.match.EvoDistanceEstimator;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.util.progressbar.GSProgressBarCreator;
import org.metagene.genestrip.util.progressbar.GSProgressUpdate;
import org.w3c.dom.DOMImplementation;
import org.w3c.dom.Document;

import java.awt.*;
import java.io.*;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.*;
import java.util.List;
import java.util.Map;

/**
 * Goal that renders the database's taxonomy tree to an SVG file using {@link TaxTreePainter},
 * configured from the project's {@code SVG_*} settings.
 *
 * @param <P> the project type
 */
public class SVGTaxTreeGoal<P extends GSProject> extends FileGoal<P> {
    private final ObjectGoal<Database, P> storeGoal;

    /**
     * Creates the goal under the given goal key, wiring the database goal whose tax tree is rendered.
     *
     * @param project the project this goal belongs to
     * @param key the goal key identifying this goal
     * @param storeGoal the goal supplying the database whose tax tree is rendered
     * @param deps additional goals this goal depends on
     */
    public SVGTaxTreeGoal(P project, GoalKey key, ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, storeGoal));
        this.storeGoal = storeGoal;
    }

    /**
     * Creates the goal for a subclass that supplies the tree itself, by overriding {@link #getTaxTree()},
     * {@link #getStats()} and {@link #getK()}, rather than from a database.
     *
     * @param project the project this goal belongs to
     * @param key the goal key identifying this goal
     * @param deps the goals this goal depends on, among them the one supplying the tree
     */
    @SafeVarargs
    protected SVGTaxTreeGoal(P project, GoalKey key, Goal<P>... deps) {
        super(project, key, deps);
        this.storeGoal = null;
    }

    /**
     * Returns the tree to render: by default that of the database.
     *
     * @return the tree
     */
    protected SmallTaxTree getTaxTree() {
        return storeGoal.get().getTaxTree();
    }

    /**
     * Returns the number of k-mers per tax id, shown with the nodes: by default those of the database.
     *
     * @return the number of k-mers per tax id
     */
    protected Object2LongMap<String> getStats() {
        return storeGoal.get().getStats();
    }

    /**
     * Returns the k-mer size, for the distances: by default that of the database.
     *
     * @return the k-mer size
     */
    protected int getK() {
        return storeGoal.get().getKmerStore().getK();
    }

    /**
     * Returns the pixels a node is indented by per unit of what the indentation follows, which
     * {@code svgNodeIndentFactor} says. A subclass whose quantity has a scale of its own derives it
     * instead, there being no factor that suits every quantity.
     *
     * @param fontSize the font size of the drawing, a scale to relate the factor to
     * @return the factor
     */
    protected double getNodeIndentFactor(int fontSize) {
        return doubleConfigValue(GSConfigKey.SVG_NODE_INDENT_FACTOR);
    }

    /**
     * Returns whether a node is indented by its distance rather than by its stored k-mers, which
     * {@code svgNodeIndentBasis} says. A subclass drawing distances of its own overrides it, there being
     * no point in drawing those and indenting by something else.
     *
     * @return whether the indentation follows the distance
     */
    protected boolean isDistanceIndent() {
        return configValue(GSConfigKey.SVG_NODE_INDENT_BASIS) == GSConfigKey.SVGIndentBasis.DISTANCE;
    }

    /**
     * Returns the rank below which the k-mer indentation takes over from the distance one, which
     * {@code svgDistanceIndentBelowRank} says, or {@code null} to indent every node by its distance.
     *
     * @return the rank, or {@code null}
     */
    protected Rank getDistanceIndentBelowRank() {
        return (Rank) configValue(GSConfigKey.SVG_DISTANCE_INDENT_BELOW_RANK);
    }

    /**
     * Returns the distance of every node of the tree to draw, or {@code null} for the estimate of
     * {@link EvoDistanceEstimator} over the database's own counters, which is what a subclass with
     * distances of its own overrides.
     *
     * @return the distances, or {@code null}
     */
    protected Map<SmallTaxTree.SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> getDistances() {
        return null;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(getProject().getOutputFile(getKey().getName(), GSProject.GSFileType.SVG, false));
    }

    @Override
    protected void makeFile(File file) throws IOException {
        // Get a DOMImplementation.
        DOMImplementation domImpl =
                GenericDOMImplementation.getDOMImplementation();

        // Create an instance of org.w3c.dom.Document.
        String svgNS = "http://www.w3.org/2000/svg";
        Document document = domImpl.createDocument(svgNS, "svg", null);

        // Create an instance of the SVG Generator.
        SVGGraphics2D svgGenerator = new SVGGraphics2D(document);
        Dimension d = new TaxTreePainter(getTaxTree(), getStats(), getK()) {
            @Override
            protected void initParams() {
                int fontSize = intConfigValue(GSConfigKey.SVG_FONT_SIZE);
                font = new Font(stringConfigValue(GSConfigKey.SVG_FONT), Font.PLAIN, fontSize);
                requestedFont = booleanConfigValue(GSConfigKey.SVG_REQ_NODES) ? font.deriveFont(Font.BOLD) : font;
                spacingFactor = doubleConfigValue(GSConfigKey.SVG_LINE_HEIGHT_FACTOR);
                indentFactor = doubleConfigValue(GSConfigKey.SVG_INDENTATION_FACTOR);
                xTextGap = (int) (fontSize * doubleConfigValue(GSConfigKey.SVG_TEXT_GAP_FACTOR));
                nodeIndentFactor = getNodeIndentFactor(fontSize);
                distanceIndent = isDistanceIndent();
                distanceIndentBelowRank = getDistanceIndentBelowRank();
                markLongestPath = booleanConfigValue(GSConfigKey.SVG_MARK_LONGEST_PATH);
                showRank = booleanConfigValue(GSConfigKey.SVG_SHOW_RANK);
                showDistance = booleanConfigValue(GSConfigKey.SVG_SHOW_DISTANCE);
                showDistancePortion = booleanConfigValue(GSConfigKey.SVG_SHOW_DISTANCE_PORTION);
                textAsShapes = booleanConfigValue(GSConfigKey.SVG_TEXT_AS_SHAPES);
                largeDistanceThreshold = doubleConfigValue(GSConfigKey.SVG_TOO_LARGE_DISTANCE);
            }

            @Override
            protected Map<SmallTaxTree.SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> computeDistances() {
                Map<SmallTaxTree.SmallTaxIdNode, EvoDistanceEstimator.DistanceInfo> own = getDistances();
                return own == null ? super.computeDistances() : own;
            }

            @Override
            protected ProgressBar getProgressBar(GSProgressUpdate update) {
                return booleanConfigValue(GSConfigKey.PROGRESS_BAR) ? GSProgressBarCreator.newGSProgressBar(getKey().getName(), " nodes", update, null) : null;
            }
        }.paintTree(svgGenerator);
        svgGenerator.setSVGCanvasSize(d);

        // Finally, stream out SVG to the standard output using
        // UTF-8 encoding.
        try (Writer out = new OutputStreamWriter(new FileOutputStream(file), "UTF-8")) {
            svgGenerator.stream(out, false);
        }
    }
}
