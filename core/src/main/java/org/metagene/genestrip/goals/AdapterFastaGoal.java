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
package org.metagene.genestrip.goals;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.io.PrintStream;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;

/**
 * Provides the fasta files of adapters that {@code adapterFastas} names by default, from two sources:
 * <ul>
 * <li>{@value #UNIVEC_FILE_NAME} from NCBI's UniVec_Core. UniVec_Core is not a file of adapters alone.
 * Besides adapters and primers it holds cloning vectors and whole biological sequences, among them phage
 * lambda, the lac operon of <i>E. coli</i> and plasmids such as RSF1010; left out of a database, their
 * <i>k</i>-mers would be missing for the taxa that carry them. So only the entries whose description
 * names an adapter or a primer are kept.</li>
 * <li>{@value #PORECHOP_FILE_NAME} with the adapters and barcodes of Oxford Nanopore's kits that UniVec
 * lacks. They were taken once from the adapter list of the tool Porechop
 * (https://github.com/rrwick/Porechop, {@code porechop/adapters.py}), which is no longer developed,
 * and ship with Genestrip as the resource {@value #PORECHOP_RESOURCE}: 211 distinct sequences, each
 * named as in Porechop. Most of them, the 24-base barcodes among them, are shorter than 31 bases and
 * give no <i>k</i>-mer at the default <i>k</i>; at {@code kMerSize} 24 or less they do.</li>
 * </ul>
 * A file is provided only if {@code adapterFastas} or a line of {@code additional.txt} with
 * {@value AdditionalFastasGoal#ADAPTER_KEY} in place of the tax id names it, which by default {@code adapterFastas} does for both, and the project's fasta
 * directory does not hold a file of that name. It then goes to the common
 * fasta directory, where every project finds it.
 *
 * @param <P> the project type
 */
public class AdapterFastaGoal<P extends GSProject> extends FileListGoal<P> {
	/** The name of the adapter file derived from UniVec_Core. */
	public static final String UNIVEC_FILE_NAME = "UniVec_adapters.fa";

	/** The name of the adapter file derived from Porechop's adapter list. */
	public static final String PORECHOP_FILE_NAME = "Porechop_adapters.fa";

	/** The path of UniVec_Core below NCBI's HTTP base URL. */
	public static final String UNIVEC_PATH = "/pub/UniVec/UniVec_Core";

	/** The class path resource holding the adapters taken from Porechop. */
	public static final String PORECHOP_RESOURCE = "/org/metagene/genestrip/adapters/Porechop_adapters.fa";

	/** What the description of a kept UniVec entry contains. */
	public static final Pattern ADAPTER_DESCRIPTION = Pattern.compile("adapter|primer", Pattern.CASE_INSENSITIVE);

	private static final CSVFormat FORMAT = CSVFormat.DEFAULT.builder().setQuote(null).setCommentMarker('#')
			.setDelimiter(' ').setRecordSeparator('\n').build();

	/**
	 * Creates the goal.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param deps    the goals this goal depends on
	 */
	@SafeVarargs
	public AdapterFastaGoal(P project, GoalKey key, Goal<P>... deps) {
		super(project, key, (List<File>) null, deps);
	}

	/**
	 * Returns the names of the project's adapter fasta files: those {@code adapterFastas} names, then those
	 * the lines of {@code additional.txt} with {@value AdditionalFastasGoal#ADAPTER_KEY} in place of the tax id name, each
	 * once.
	 *
	 * @return the names or paths, as given
	 */
	public List<String> getAdapterFileNames() {
		GSProject project = getProject();
		Set<String> names = new LinkedHashSet<>();
		@SuppressWarnings("unchecked")
		List<String> configured = (List<String>) project.configValue(GSConfigKey.ADAPTER_FASTAS);
		if (configured != null) {
			names.addAll(configured);
		}
		File additionalFile = project.getAdditionalFile();
		if (additionalFile.exists()) {
			try (CSVParser parser = FORMAT.parse(new InputStreamReader(
					StreamProvider.getInputStreamForFile(additionalFile), StandardCharsets.UTF_8))) {
				for (CSVRecord record : parser) {
					if (record.size() >= 2 && AdditionalFastasGoal.ADAPTER_KEY.equals(record.get(0))) {
						names.add(record.get(1));
					}
				}
			} catch (IOException e) {
				throw new RuntimeException(e);
			}
		}
		return new ArrayList<>(names);
	}

	@Override
	protected void provideFiles() {
		for (String name : getAdapterFileNames()) {
			if ((UNIVEC_FILE_NAME.equals(name) || PORECHOP_FILE_NAME.equals(name))
					&& !new File(getProject().getFastaDir(), name).exists()) {
				addFile(new File(getProject().getCommon().getFastaDir(), name));
			}
		}
	}

	@Override
	protected void makeFile(File file) throws IOException {
		file.getParentFile().mkdirs();
		// Written aside and moved into place, so that a broken download leaves no file that would
		// count as made.
		File tmp = new File(file.getParentFile(), file.getName() + ".tmp");
		int kept;
		if (UNIVEC_FILE_NAME.equals(file.getName())) {
			URL url = new URL(stringConfigValue(GSConfigKey.HTTP_BASE_URL) + UNIVEC_PATH);
			if (getLogger().isInfoEnabled()) {
				getLogger().info("Deriving " + file + " from " + url);
			}
			try (InputStream in = url.openStream(); OutputStream out = StreamProvider.getOutputStreamForFile(tmp)) {
				kept = filterAdapters(in, out);
			}
		} else {
			try (InputStream in = AdapterFastaGoal.class.getResourceAsStream(PORECHOP_RESOURCE);
					OutputStream out = StreamProvider.getOutputStreamForFile(tmp)) {
				if (in == null) {
					throw new IOException("Missing resource " + PORECHOP_RESOURCE);
				}
				kept = copyEntries(in, out, null);
			}
		}
		Files.move(tmp.toPath(), file.toPath(), StandardCopyOption.REPLACE_EXISTING);
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Wrote " + kept + " adapter entries to " + file);
		}
	}

	/**
	 * Copies the entries of a fasta stream whose description names an adapter or a primer.
	 *
	 * @param in  the fasta, such as UniVec_Core
	 * @param out where the kept entries go
	 * @return the number of entries kept
	 * @throws IOException if reading or writing fails
	 */
	public int filterAdapters(InputStream in, OutputStream out) throws IOException {
		return copyEntries(in, out, ADAPTER_DESCRIPTION);
	}

	/**
	 * Copies the entries of a fasta stream whose description the pattern finds.
	 *
	 * @param in          the fasta
	 * @param out         where the copied entries go
	 * @param description what the description of a copied entry contains, or {@code null} to copy all
	 * @return the number of entries copied
	 * @throws IOException if reading or writing fails
	 */
	protected int copyEntries(InputStream in, OutputStream out, Pattern description) throws IOException {
		int kept = 0;
		BufferedReader reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.US_ASCII));
		PrintStream ps = new PrintStream(out, false, StandardCharsets.US_ASCII);
		boolean keep = false;
		for (String line = reader.readLine(); line != null; line = reader.readLine()) {
			if (line.startsWith(">")) {
				keep = description == null || description.matcher(line).find();
				if (keep) {
					kept++;
				}
			}
			if (keep) {
				ps.print(line);
				ps.print('\n');
			}
		}
		ps.flush();
		return kept;
	}
}
