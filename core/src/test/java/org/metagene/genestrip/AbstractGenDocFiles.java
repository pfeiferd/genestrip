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
package org.metagene.genestrip;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.util.Collection;
import java.util.function.Consumer;

import org.junit.Assume;
import org.junit.Test;
import org.metagene.genestrip.make.FileDownloadGoal;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * The documentation generation of a module, implemented as JUnit tests so it can be run on demand
 * (typically only for releases): the Markdown tables of its configuration parameters and goals and the
 * Graphviz graph of its goals, rendered as SVG. The modules core, ft and gdist each have a subclass;
 * core's test jar makes this class available to the others.
 * <p>
 * The graph shows the goals of the module and the goals of other modules they depend on directly. The
 * latter are drawn dashed, the user goals of the module bold. Only the dependencies of the module's own
 * goals are drawn as edges; those among the other goals are in the graphs of their modules.
 */
// Rendered as a test because normally not needed - just for releases...
public abstract class AbstractGenDocFiles {
	/**
	 * Writes {@code ConfigParams.md} and {@code Goals.md}, and whatever {@link #writeMoreDocFiles()} adds,
	 * into the project directory.
	 */
	@Test
	public void writeDokuFiles() {
		writeDocFile("ConfigParams.md", this::printConfigParams);
		writeDocFile("Goals.md", this::printGoals);
		writeMoreDocFiles();
	}

	/**
	 * Writes {@code GoalGraph.gv.txt} into the project directory and renders it as {@code GoalGraph.svg}
	 * via {@link #writeSVGFile(File)}.
	 *
	 * @throws IOException if writing the graph file or rendering it fails
	 */
	@Test
	public void writeGraphFile() throws IOException {
		File graphFile = new File(getProjectDir(), "GoalGraph.gv.txt");
		try (PrintStream ps = new PrintStream(graphFile)) {
			printGraph(createMaker(new GSCommon(getBaseDir())).getGoals(), ps);
		} catch (FileNotFoundException e) {
			throw new RuntimeException(e);
		}
		writeSVGFile(graphFile);
	}

	/**
	 * Prints the Markdown table of the module's configuration parameters.
	 *
	 * @param ps the stream to print to
	 */
	protected abstract void printConfigParams(PrintStream ps);

	/**
	 * Prints the Markdown table of the module's goals.
	 *
	 * @param ps the stream to print to
	 */
	protected abstract void printGoals(PrintStream ps);

	/** Writes further documentation files of the module; none by default. */
	protected void writeMoreDocFiles() {
	}

	/**
	 * Creates the maker whose goals the graph shows.
	 *
	 * @param config the common configuration, rooted at {@link #getBaseDir()}
	 * @return the maker
	 */
	protected abstract GSMaker<?> createMaker(GSCommon config);

	/**
	 * Returns whether the key is one of the module's own goals.
	 *
	 * @param key the goal key
	 * @return whether the goal belongs to the module
	 */
	protected abstract boolean isOwnGoal(GoalKey key);

	/**
	 * Returns whether the key is one of the module's own goals meant for users.
	 *
	 * @param key a key for which {@link #isOwnGoal(GoalKey)} holds
	 * @return whether the goal is a user goal
	 */
	protected abstract boolean isUserGoal(GoalKey key);

	/**
	 * Returns whether the goal is left out of the graph: by default the setup goal of Genestrip, on which
	 * nearly everything depends.
	 *
	 * @param key the goal key
	 * @return whether to leave the goal out
	 */
	protected boolean isOmittedGoal(GoalKey key) {
		return GSGoalKey.SETUP.equals(key);
	}

	/**
	 * Writes a documentation file into the project directory.
	 *
	 * @param name    the file name
	 * @param printer prints the file's content
	 */
	protected void writeDocFile(String name, Consumer<PrintStream> printer) {
		try (PrintStream ps = new PrintStream(new File(getProjectDir(), name))) {
			printer.accept(ps);
		} catch (FileNotFoundException e) {
			throw new RuntimeException(e);
		}
	}

	private <G extends Goal<?>> void printGraph(Collection<G> goals, PrintStream ps) {
		ps.println("digraph regexp {");
		ps.println("rankdir=\"BT\"");
		ps.println("fontname=\"Helvetica,Arial,sans-serif\"");
		ps.println("node [fontname=\"Helvetica,Arial,sans-serif\", style=rounded, shape=box]");
		for (G goal : goals) {
			GoalKey key = goal.getKey();
			if (isOmittedGoal(key) || !isRelevantGoal(goal, goals)) {
				continue;
			}
			ps.print(key.getName());
			ps.print(" [label=\"");
			if (goal instanceof ObjectGoal) {
				ps.print("o:");
			} else if (goal instanceof FileDownloadGoal) {
				ps.print("d:");
			} else if (goal instanceof FileGoal) {
				ps.print("f:");
			}
			ps.print(key.getName());
			ps.print("\"");
			if (!isOwnGoal(key)) {
				ps.print(" style=\"rounded, dashed\"");
			} else if (isUserGoal(key)) {
				ps.print(" style=\"rounded, bold\"");
			}
			ps.println("];");
		}
		for (G goal : goals) {
			if (isOmittedGoal(goal.getKey()) || !isOwnGoal(goal.getKey())) {
				continue;
			}
			for (Goal<?> to : goal.getDependencies()) {
				if (to == null || isOmittedGoal(to.getKey())) {
					continue;
				}
				ps.print(goal.getKey().getName());
				ps.print(" -> ");
				ps.print(to.getKey().getName());
				if (isWeakDependency(goal, to)) {
					ps.print(" [style=dotted]");
				}
				ps.println(";");
			}
		}
		ps.println("}");
	}

	@SuppressWarnings({ "unchecked", "rawtypes" })
	private static boolean isWeakDependency(Goal goal, Goal to) {
		return goal.isWeakDependency(to);
	}

	// The module's own goals and the goals they depend on directly.
	private <G extends Goal<?>> boolean isRelevantGoal(G goal, Collection<G> goals) {
		if (isOwnGoal(goal.getKey())) {
			return true;
		}
		for (G g : goals) {
			if (isOwnGoal(g.getKey())) {
				for (Goal<?> dep : g.getDependencies()) {
					if (dep == goal) {
						return true;
					}
				}
			}
		}
		return false;
	}

	/**
	 * Renders the given Graphviz file next to itself as an SVG file (with the {@code .gv...} part of its
	 * name replaced by {@code .svg}) by running {@code dot} from Graphviz (https://graphviz.org/).
	 * If {@code dot} is not on the PATH, the SVG file is left as it is and the calling test is skipped
	 * rather than failed.
	 *
	 * @param graphFile the Graphviz file to render
	 * @throws IOException if {@code dot} could not be run to completion or reported a failure
	 */
	public static void writeSVGFile(File graphFile) throws IOException {
		String name = graphFile.getName();
		int index = name.indexOf(".gv");
		File svgFile = new File(graphFile.getParentFile(), (index < 0 ? name : name.substring(0, index)) + ".svg");

		ProcessBuilder builder = new ProcessBuilder("dot", "-Tsvg", graphFile.getAbsolutePath(), "-o",
				svgFile.getAbsolutePath());
		builder.redirectErrorStream(true);
		Process process;
		try {
			process = builder.start();
		} catch (IOException e) {
			String message = "Graphviz's 'dot' is not on the PATH, so " + svgFile
					+ " was not regenerated. Install Graphviz (https://graphviz.org/) for that.";
			System.err.println(message);
			Assume.assumeNoException(message, e);
			return;
		}
		StringBuilder output = new StringBuilder();
		try (BufferedReader reader = new BufferedReader(new InputStreamReader(process.getInputStream()))) {
			for (String line = reader.readLine(); line != null; line = reader.readLine()) {
				output.append(line).append('\n');
			}
		}
		int exitValue;
		try {
			exitValue = process.waitFor();
		} catch (InterruptedException e) {
			Thread.currentThread().interrupt();
			throw new IOException("Interrupted while waiting for 'dot' to create " + svgFile, e);
		}
		if (exitValue != 0) {
			throw new IOException("'dot' failed with exit value " + exitValue + " when creating " + svgFile + ": "
					+ output);
		}
	}

	/**
	 * Returns the directory the documentation files are written to: the {@code project.directory} system
	 * property if set, otherwise the module directory, derived from the location of the subclass's
	 * compiled code.
	 *
	 * @return the project directory
	 */
	protected File getProjectDir() {
		String projectDir = System.getProperty("project.directory");
		if (projectDir != null) {
			return new File(projectDir);
		}
		String relPath = getClass().getProtectionDomain().getCodeSource().getLocation().getFile();
		return new File(relPath).getParentFile().getParentFile();
	}

	/**
	 * Returns the base directory holding the release's project data: the {@code data} subdirectory of
	 * {@link #getProjectDir()}.
	 *
	 * @return the base data directory
	 */
	protected File getBaseDir() {
		return new File(getProjectDir(), "data");
	}
}
