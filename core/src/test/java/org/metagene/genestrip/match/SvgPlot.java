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
import java.io.FileNotFoundException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/**
 * A minimal line plot written as SVG, for the figures of {@code SharedFraction.md}: lines, shaded
 * bands between two lines, horizontal reference lines, a shaded x range, a y grid and a legend. Several
 * plots can be written side by side into one file.
 */
class SvgPlot {
	static final int WIDTH = 440;
	static final int HEIGHT = 330;
	private static final int LEFT = 58;
	private static final int RIGHT = 14;
	private static final int TOP = 30;
	private static final int BOTTOM = 46;
	private static final String FONT = "font-family=\"Helvetica,Arial,sans-serif\"";

	private final String title;
	private final double xmin, xmax, ymin, ymax, xstep, ystep;
	private final String xlabel, ylabel;
	private final List<String> back = new ArrayList<>();
	private final List<String> front = new ArrayList<>();
	private final List<String[]> legend = new ArrayList<>();

	SvgPlot(String title, double xmin, double xmax, double xstep, double ymin, double ymax, double ystep,
			String xlabel, String ylabel) {
		this.title = title;
		this.xmin = xmin;
		this.xmax = xmax;
		this.xstep = xstep;
		this.ymin = ymin;
		this.ymax = ymax;
		this.ystep = ystep;
		this.xlabel = xlabel;
		this.ylabel = ylabel;
	}

	private double px(double x) {
		return LEFT + (x - xmin) / (xmax - xmin) * (WIDTH - LEFT - RIGHT);
	}

	private double py(double y) {
		return TOP + (ymax - y) / (ymax - ymin) * (HEIGHT - TOP - BOTTOM);
	}

	private static String f(double v) {
		return String.format(Locale.ROOT, "%.1f", v);
	}

	private static String style(String color, double width, String dash) {
		return "fill=\"none\" stroke=\"" + color + "\" stroke-width=\"" + width + "\""
				+ (dash == null ? "" : " stroke-dasharray=\"" + dash + "\"");
	}

	/** Shades the x range from {@code x0} to {@code x1} and writes {@code label} into it. */
	SvgPlot shade(double x0, double x1, String color, String label) {
		back.add("<rect x=\"" + f(px(x0)) + "\" y=\"" + f(py(ymax)) + "\" width=\"" + f(px(x1) - px(x0))
				+ "\" height=\"" + f(py(ymin) - py(ymax)) + "\" fill=\"" + color + "\"/>");
		back.add("<text x=\"" + f((px(x0) + px(x1)) / 2) + "\" y=\"" + f(py(ymin) - 6) + "\" " + FONT
				+ " font-size=\"11\" fill=\"#666\" text-anchor=\"middle\">" + label + "</text>");
		return this;
	}

	/** Shades the band between {@code lo} and {@code hi}; points with a NaN bound are left out. */
	SvgPlot band(double[] x, double[] lo, double[] hi, String color, double opacity) {
		StringBuilder upper = new StringBuilder();
		StringBuilder lower = new StringBuilder();
		for (int i = 0; i < x.length; i++) {
			if (Double.isNaN(lo[i]) || Double.isNaN(hi[i]) || x[i] < xmin || x[i] > xmax) {
				continue;
			}
			upper.append(f(px(x[i]))).append(',').append(f(py(clip(hi[i])))).append(' ');
			lower.insert(0, f(px(x[i])) + "," + f(py(clip(lo[i]))) + " ");
		}
		back.add("<polygon points=\"" + upper + lower + "\" fill=\"" + color + "\" fill-opacity=\"" + opacity
				+ "\" stroke=\"none\"/>");
		return this;
	}

	/** Draws a line through the points; it is broken where {@code y} is NaN. */
	SvgPlot line(double[] x, double[] y, String color, double width, String dash, String label) {
		StringBuilder d = new StringBuilder();
		boolean open = false;
		for (int i = 0; i < x.length; i++) {
			if (Double.isNaN(y[i]) || x[i] < xmin || x[i] > xmax) {
				open = false;
				continue;
			}
			d.append(open ? " L" : " M").append(f(px(x[i]))).append(',').append(f(py(clip(y[i]))));
			open = true;
		}
		front.add("<path d=\"" + d.toString().trim() + "\" " + style(color, width, dash) + "/>");
		if (label != null) {
			legend.add(new String[] { label, color, Double.toString(width), dash });
		}
		return this;
	}

	/** Draws a horizontal line across the plot at {@code y}. */
	SvgPlot hline(double y, String color, double width, String dash, String label) {
		return line(new double[] { xmin, xmax }, new double[] { y, y }, color, width, dash, label);
	}

	private double clip(double y) {
		return Math.max(ymin, Math.min(ymax, y));
	}

	private void write(PrintStream out, int dx) {
		out.println("<g transform=\"translate(" + dx + ",0)\">");
		out.println("<defs><clipPath id=\"clip" + dx + "\"><rect x=\"" + LEFT + "\" y=\"" + TOP + "\" width=\""
				+ (WIDTH - LEFT - RIGHT) + "\" height=\"" + (HEIGHT - TOP - BOTTOM) + "\"/></clipPath></defs>");
		out.println("<text x=\"" + f((LEFT + WIDTH - RIGHT) / 2.0) + "\" y=\"18\" " + FONT
				+ " font-size=\"14\" text-anchor=\"middle\">" + title + "</text>");
		out.println("<g clip-path=\"url(#clip" + dx + ")\">");
		for (String s : back) {
			out.println(s);
		}
		out.println("</g>");
		// The y grid with its labels and the x ticks.
		for (int i = 0; ymin + i * ystep <= ymax + 1e-9; i++) {
			double y = ymin + i * ystep;
			out.println("<line x1=\"" + LEFT + "\" x2=\"" + (WIDTH - RIGHT) + "\" y1=\"" + f(py(y)) + "\" y2=\""
					+ f(py(y)) + "\" stroke=\"#ddd\" stroke-width=\"0.8\"/>");
			out.println("<text x=\"" + (LEFT - 6) + "\" y=\"" + f(py(y) + 4) + "\" " + FONT
					+ " font-size=\"11\" text-anchor=\"end\">" + String.format(Locale.ROOT, "%.1f", y) + "</text>");
		}
		for (int i = 0; xmin + i * xstep <= xmax + 1e-9; i++) {
			double x = xmin + i * xstep;
			out.println("<line x1=\"" + f(px(x)) + "\" x2=\"" + f(px(x)) + "\" y1=\"" + f(py(ymin)) + "\" y2=\""
					+ f(py(ymin) + 4) + "\" stroke=\"black\" stroke-width=\"0.8\"/>");
			out.println("<text x=\"" + f(px(x)) + "\" y=\"" + f(py(ymin) + 16) + "\" " + FONT
					+ " font-size=\"11\" text-anchor=\"middle\">" + String.format(Locale.ROOT, "%g", x)
							.replaceAll("\\.?0+$", "") + "</text>");
		}
		out.println("<g clip-path=\"url(#clip" + dx + ")\">");
		for (String s : front) {
			out.println(s);
		}
		out.println("</g>");
		out.println("<rect x=\"" + LEFT + "\" y=\"" + TOP + "\" width=\"" + (WIDTH - LEFT - RIGHT) + "\" height=\""
				+ (HEIGHT - TOP - BOTTOM) + "\" fill=\"none\" stroke=\"black\" stroke-width=\"0.8\"/>");
		out.println("<text x=\"" + f((LEFT + WIDTH - RIGHT) / 2.0) + "\" y=\"" + (HEIGHT - 8) + "\" " + FONT
				+ " font-size=\"12\" text-anchor=\"middle\">" + xlabel + "</text>");
		double cy = (TOP + HEIGHT - BOTTOM) / 2.0;
		out.println("<text x=\"16\" y=\"" + f(cy) + "\" " + FONT + " font-size=\"12\" text-anchor=\"middle\""
				+ " transform=\"rotate(-90 16 " + f(cy) + ")\">" + ylabel + "</text>");
		// The legend, in the lower right corner.
		int lineHeight = 15;
		int boxWidth = 0;
		for (String[] entry : legend) {
			boxWidth = Math.max(boxWidth, 34 + 6 * entry[0].length());
		}
		int x0 = WIDTH - RIGHT - 8 - boxWidth;
		int y0 = HEIGHT - BOTTOM - 8 - lineHeight * legend.size() - 4;
		if (!legend.isEmpty()) {
			out.println("<rect x=\"" + x0 + "\" y=\"" + y0 + "\" width=\"" + boxWidth + "\" height=\""
					+ (lineHeight * legend.size() + 6) + "\" fill=\"white\" fill-opacity=\"0.85\" stroke=\"#999\""
					+ " stroke-width=\"0.6\"/>");
		}
		for (int i = 0; i < legend.size(); i++) {
			String[] entry = legend.get(i);
			int y = y0 + 3 + lineHeight * i + lineHeight / 2;
			out.println("<path d=\"M" + (x0 + 6) + "," + y + " L" + (x0 + 28) + "," + y + "\" "
					+ style(entry[1], Double.parseDouble(entry[2]), entry[3]) + "/>");
			out.println("<text x=\"" + (x0 + 32) + "\" y=\"" + (y + 4) + "\" " + FONT + " font-size=\"11\">"
					+ entry[0] + "</text>");
		}
		out.println("</g>");
	}

	/** Writes the plots side by side into an SVG file. */
	static void write(File file, SvgPlot... plots) throws FileNotFoundException {
		try (PrintStream out = new PrintStream(file)) {
			int width = WIDTH * plots.length;
			out.println("<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
			out.println("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" + width + "\" height=\"" + HEIGHT
					+ "\" viewBox=\"0 0 " + width + " " + HEIGHT + "\">");
			out.println("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>");
			for (int i = 0; i < plots.length; i++) {
				plots[i].write(out, i * WIDTH);
			}
			out.println("</svg>");
		}
	}
}
