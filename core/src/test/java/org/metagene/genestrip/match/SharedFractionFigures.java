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

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;

import org.junit.Test;
import org.metagene.genestrip.APITest;
import org.metagene.genestrip.match.SharedFractionSimulator.Counts;
import org.metagene.genestrip.match.SharedFractionSimulator.Isolate;

/**
 * Writes the data and the figures of {@code SharedFraction.md} to the directory {@code sharedfraction}
 * of the project: three isolates and, once more, the second of them with a multi-copy plasmid, each
 * read against one database node up to four hits per stored k-mer (see
 * {@link SharedFractionSimulator}). Per isolate, a CSV file holds the counts and both estimates with
 * their 95 % intervals over the depth; {@code isolates.csv} holds the true shared fractions.
 * Rendered as a test because it is only needed when the documentation changes.
 */
public class SharedFractionFigures {
	private static final int G = 2_000_000;
	private static final double MAX_X = 4;
	private static final double STEP = 0.01;
	// The one-bit estimate at this depth gives the model curve of the first figure.
	private static final double FIT_X = 1;
	// Estimates are plotted from this depth on; below it they scatter too much to be read.
	private static final double PLOT_FROM_X = 0.2;
	private static final double PLASMID_SHARE = 0.05;
	private static final double PLASMID_COPIES = 20;

	private static final String[] NAMES = { "A", "B", "C" };
	// Per isolate: deleted share of the genome, mean deletion length, SNP rate per base.
	private static final double[][] LOSSES = { { 0, 1, 2e-4 }, { 0.08, 5000, 1e-3 }, { 0.2, 5000, 3e-3 } };
	private static final String[] COLORS = { "#2b4fa8", "#d2701b", "#18806f" };
	private static final String GRAY = "#555555";

	private final SharedFractionEstimator estimator = new SharedFractionEstimator(SharedFractionSimulator.K, 0.95);

	@Test
	public void writeFigures() throws IOException {
		File dir = new File(APITest.getProjectDir(), "sharedfraction");
		dir.mkdirs();
		Random random = new Random(20261120);
		SharedFractionSimulator simulator = new SharedFractionSimulator(random, G, 0.3, 2000);

		Curve[] curves = new Curve[NAMES.length];
		Isolate[] isolates = new Isolate[NAMES.length];
		for (int i = 0; i < NAMES.length; i++) {
			isolates[i] = simulator.isolate(random, LOSSES[i][0], (int) LOSSES[i][1], LOSSES[i][2]);
			curves[i] = new Curve(isolates[i], random, null);
			curves[i].write(new File(dir, "isolate_" + NAMES[i].toLowerCase() + ".csv"));
		}
		Isolate b = isolates[1];
		Curve plasmid = new Curve(b, random, b.plasmidWeights(random, PLASMID_SHARE, PLASMID_COPIES));
		plasmid.write(new File(dir, "isolate_b_plasmid.csv"));

		try (PrintStream out = new PrintStream(new File(dir, "isolates.csv"))) {
			out.println("isolate;stored kmers;shared kmers;shared fraction;one-bit estimate at x = 1;u/N at x = 1");
			for (int i = 0; i < NAMES.length; i++) {
				out.println(String.format(Locale.ROOT, "%s;%d;%d;%.4f;%.4f;%.4f", NAMES[i], isolates[i].n,
						isolates[i].m, isolates[i].pi, curves[i].piFit, curves[i].yFit));
			}
			out.println(String.format(Locale.ROOT, "B with plasmid (%.0f %% at %.0f copies);%d;%d;%.4f;;",
					100 * PLASMID_SHARE, PLASMID_COPIES, b.n, b.m, b.pi));
		}

		String xlabel = "hits per stored k-mer, x = c/N";
		SvgPlot coverage = new SvgPlot("unique coverage", 0, MAX_X, 1, 0, 1, 0.2, xlabel, "unique coverage, u/N")
				.shade(0, FIT_X, "#eeeeee", "fit");
		for (int i = 0; i < NAMES.length; i++) {
			Curve c = curves[i];
			coverage.line(c.x, c.y, COLORS[i], 2.2, null, "isolate " + NAMES[i]);
		}
		for (int i = 0; i < NAMES.length; i++) {
			Curve c = curves[i];
			coverage.line(c.x, c.model, COLORS[i], 1, "5,3", null).hline(c.piFit, COLORS[i], 1.4, "1.5,2.5", null);
		}
		SvgPlot.write(new File(dir, "coverage.svg"), coverage);

		SvgPlot chao = new SvgPlot("(a) three isolates, Chao's estimator", 0, MAX_X, 1, 0.6, 1, 0.1, xlabel,
				"shared fraction");
		for (int i = 0; i < NAMES.length; i++) {
			Curve c = curves[i];
			chao.band(c.x, c.chao[1], c.chao[2], COLORS[i], 0.25);
		}
		for (int i = 0; i < NAMES.length; i++) {
			Curve c = curves[i];
			chao.line(c.x, c.chao[0], COLORS[i], 1.8, null, "isolate " + NAMES[i]).hline(isolates[i].pi, COLORS[i],
					1.4, "1.5,2.5", null);
		}
		SvgPlot withPlasmid = new SvgPlot("(b) isolate B with a plasmid", 0, MAX_X, 1, 0.3, 1, 0.1, xlabel,
				"shared fraction")
				.band(plasmid.x, plasmid.chao[1], plasmid.chao[2], COLORS[1], 0.25)
				.band(plasmid.x, plasmid.endpoint[1], plasmid.endpoint[2], GRAY, 0.25)
				.line(plasmid.x, plasmid.chao[0], COLORS[1], 1.8, null, "Chao (2 bits)")
				.line(plasmid.x, plasmid.endpoint[0], GRAY, 1.8, "6,3", "one-bit")
				.hline(b.pi, "black", 1.4, "1.5,2.5", "true shared fraction");
		SvgPlot.write(new File(dir, "intervals.svg"), chao, withPlasmid);
	}

	/** The counts and estimates of one isolate over the depth. */
	private class Curve {
		final List<Counts> points = new ArrayList<>();
		final double[] x, y, model;
		final double[][] endpoint = new double[3][], chao = new double[3][];
		final double piFit, yFit;

		Curve(Isolate isolate, Random random, double[] weights) {
			isolate.sample(random, MAX_X, weights, 0, STEP, points::add);
			int size = points.size();
			x = new double[size];
			y = new double[size];
			model = new double[size];
			for (int j = 0; j < 3; j++) {
				endpoint[j] = new double[size];
				chao[j] = new double[size];
			}
			Counts fit = points.get(0);
			for (Counts counts : points) {
				if (counts.x() <= FIT_X + 1e-9) {
					fit = counts;
				}
			}
			piFit = SharedFractionEstimator.endpoint(fit.c, fit.u, fit.n);
			yFit = (double) fit.u / fit.n;
			for (int i = 0; i < size; i++) {
				Counts counts = points.get(i);
				x[i] = counts.x();
				y[i] = (double) counts.u / counts.n;
				model[i] = piFit * (1 - Math.exp(-x[i] / piFit));
				double[] e = counts.endpoint(estimator);
				double[] c = counts.chao(estimator);
				for (int j = 0; j < 3; j++) {
					endpoint[j][i] = x[i] < PLOT_FROM_X ? Double.NaN : e[j];
					chao[j][i] = x[i] < PLOT_FROM_X ? Double.NaN : c[j];
				}
			}
		}

		void write(File file) throws IOException {
			try (PrintStream out = new PrintStream(file)) {
				out.println("c;u;f1;f2;b;x;u/N;one-bit;one-bit low;one-bit high;chao;chao low;chao high");
				for (Counts counts : points) {
					double[] e = counts.endpoint(estimator);
					double[] c = counts.chao(estimator);
					out.println(String.format(Locale.ROOT, "%d;%d;%d;%d;%.2f;%.4f;%.5f;%.5f;%.5f;%.5f;%.5f;%.5f;%.5f",
							counts.c, counts.u, counts.f1, counts.f2, counts.b(), counts.x(),
							(double) counts.u / counts.n, e[0], e[1], e[2], c[0], c[1], c[2]));
				}
			}
		}
	}
}
