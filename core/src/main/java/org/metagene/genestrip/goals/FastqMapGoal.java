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
import java.nio.charset.StandardCharsets;

import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.net.MalformedURLException;
import java.net.URL;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResource;
import org.metagene.genestrip.io.StreamingResourceListStream;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.io.StreamingURLResource;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

import static org.metagene.genestrip.fastq.AbstractLoggingFastqStreamer.FASTA_TYPE_HINT;
import static org.metagene.genestrip.fastq.AbstractLoggingFastqStreamer.FASTQ_TYPE_HINT;

/**
 * Produces the mapping from key to fastq (or fasta) streaming resources, assembled from the project's configured
 * input paths/URLs, an optional map CSV file, and any extra resources.
 *
 * @param <P> the project type
 */
public class FastqMapGoal<P extends GSProject> extends ObjectGoal<Map<String, StreamingResourceStream>, P> {
	private static final String[] FASTA_SUFFIXES = new String[] { "fasta", "fa", "fna", "fas", "fasta.gz", "fa.gz", "fna.gz", "fas.gz", "fasta.gzip", "fa.gzip", "fna.gzip", "fas.gzip" };
	private static final String[] FASTQ_SUFFIXES = new String[] { "fastq", "fq", "fq.gz", "fastq.gz", "fq.gzip", "fastq.gzip" };

	private static final CSVFormat FORMAT = CSVFormat.DEFAULT.builder().setQuote(null).setCommentMarker('#')
			.setDelimiter(' ').setRecordSeparator('\n').build();

	private final boolean fastqType;
	private final boolean alwaysAssumeGZIP;

	/**
	 * Creates the goal that derives the fastq/fasta resource map for the project.
	 *
	 * @param project   the project
	 * @param key       the key under which this goal is registered
	 * @param fastqType whether the goal handles fastq ({@code true}) or fasta ({@code false}) files
	 * @param deps      the goals this goal depends on
	 */
	@SafeVarargs
	public FastqMapGoal(P project, GoalKey key, boolean fastqType, Goal<P>... deps) {
		super(project, key, deps);
		this.fastqType = fastqType;
		this.alwaysAssumeGZIP = booleanConfigValue(GSConfigKey.ALWAYS_ASSUME_GZIP);
	}

	@Override
	protected void doMakeThis() {
		Map<String, StreamingResourceStream> map = createFastqMap(getProject().getKey(),
				getProject().getFastqResources(), getProject().getExtraResourcesKey(), getProject().getExtraResources(),
				getProject().getFastqMapFile());
		set(map);
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Derived fastq / fasta map: " + map);
		}
	}

	/**
	 * Assembles the key-to-resources map from the given input paths/URLs, the optional map CSV file and the extra
	 * resources, preserving insertion order of keys.
	 *
	 * @param key            the key for the input files, or {@code null} to derive it from the first file
	 * @param fastqs         the input fastq/fasta paths or URLs, or {@code null}
	 * @param orKey          the key under which the extra resources are added, or {@code null}
	 * @param otherResources the extra streaming resources to add, or {@code null}
	 * @param mapFilePath    the path to the mapping CSV file, or {@code null}
	 * @return the assembled key-to-resources map
	 */
	protected Map<String, StreamingResourceStream> createFastqMap(String key, String[] fastqs, String orKey,
			StreamingResourceStream otherResources, String mapFilePath) {
		// Linked hash map preserve order of keys as entered.
		Map<String, StreamingResourceStream> resMap = new LinkedHashMap<String, StreamingResourceStream>();

		if (fastqs != null && fastqs.length > 0) {
			StreamingResourceListStream resources = new StreamingResourceListStream();
			for (String pathOrURL : fastqs) {
				List<StreamingResource> res = getResources(pathOrURL);
				if (res != null) {
					resources.getList().addAll(res);
				} else if (getLogger().isWarnEnabled()) {
					getLogger().warn("Missing fastq or fasta resource: " + pathOrURL);
				}
			}
			if (!resources.getList().isEmpty()) {
				if (key == null) {
					key = getProject().getFileBaseName(resources.getList().get(0).getName());
				}
				resMap.put(key, resources);
			}
		}
		if (mapFilePath != null) {
			File csvFile = fastqType ? getProject().fastqFileFromPath(mapFilePath) : getProject().fastaFileFromPath(mapFilePath);
			if (csvFile != null) {
				try (CSVParser parser = FORMAT
						.parse(new InputStreamReader(StreamProvider.getInputStreamForFile(csvFile), StandardCharsets.UTF_8))) {
					for (CSVRecord record : parser) {
						key = record.get(0);
						List<StreamingResource> resources = getResources(record.get(1));
						if (resources != null) {
							StreamingResourceListStream ll = (StreamingResourceListStream) resMap.get(key);
							if (ll == null) {
								ll = new StreamingResourceListStream();
								resMap.put(key, ll);
							}
							ll.getList().addAll(resources);
						} else if (getLogger().isWarnEnabled()) {
							getLogger().warn("Missing fastq or fasta resource: " + record.get(1));
						}
					}
				} catch (IOException e) {
					throw new RuntimeException(e);
				}
			}
		}
		if (otherResources != null) {
			if (orKey == null) {
				getLogger().warn("Extra streaming resources key must not be null.");
			} else {
				if (resMap.containsKey(orKey)) {
					getLogger().warn("Extra streaming resource not under unique key: " + orKey);
				} else {
					resMap.put(orKey, otherResources);
				}
			}
		}
		return resMap;
	}

	/**
	 * Resolves a path or URL string to the corresponding streaming resources, or {@code null} if none exist.
	 *
	 * @param pathOrURL the path or URL to resolve
	 * @return the matching streaming resources, or {@code null} if none exist
	 */
	protected List<StreamingResource> getResources(String pathOrURL) {
		try {
			URL url = new URL(pathOrURL);
			String file = url.getFile();
			return Collections.singletonList(new StreamingURLResource(file, url,
					!(alwaysAssumeGZIP || StreamProvider.isGZIPFileName(file))));
		} catch (MalformedURLException e) {
			List<File> fastqs = getProject().fastqFilesFromPath(pathOrURL, fastqType);
			if (fastqs != null) {
				List<StreamingResource> res = new ArrayList<StreamingResource>();
				for (File file : fastqs) {
					res.add(new StreamingFileResource(file) {
						@Override
						public String getTypeHint() {
							String fileName = file.getName();
							for (String suffix : FASTA_SUFFIXES) {
								if (fileName.endsWith(suffix)) {
									return FASTA_TYPE_HINT;
								}
							}
							for (String suffix : FASTQ_SUFFIXES) {
								if (fileName.endsWith(suffix)) {
									return FASTQ_TYPE_HINT;
								}
							}
							return super.getTypeHint();
						}
					});
				}
				return res;
			}
			return null;
		}
	}
}
