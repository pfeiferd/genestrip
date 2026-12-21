/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Properties;

import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.gdist.GDistProject;
import org.metagene.genestrip.make.ConfigKey;

/**
 * A project of the read simulation: a gdist project with the configuration keys of rsimu.
 */
public class RSimuProject extends GDistProject {
    private ConfigKey[] configKeys;

    /**
     * Creates a project, with the arguments of {@link GDistProject}.
     *
     * @param config           the common configuration
     * @param name             the project name
     * @param key              the key of the fastq files
     * @param fastqFiles       the fastq files
     * @param csvFile          the CSV file mapping keys to fastq files
     * @param csvDir           the directory of the CSV results
     * @param fastqResDir      the directory of the fastq results
     * @param taxids           the tax ids
     * @param commandLineProps the properties given on the command line
     * @param forGoal          the goal the project is created for
     * @param dbPath           the path of the database
     * @param quietInit        whether to initialize without logging
     */
    public RSimuProject(GSCommon config, String name, String key, String[] fastqFiles, String csvFile, File csvDir,
                        File fastqResDir, String taxids, Properties commandLineProps, GSGoalKey forGoal,
                        String dbPath, boolean quietInit) {
        super(config, name, key, fastqFiles, csvFile, csvDir, fastqResDir, taxids, commandLineProps, forGoal, dbPath,
                quietInit);
    }

    /**
     * Returns the fastq map file of the samples of {@code rssamples}, in the format of a fastq map file
     * of Genestrip: per line a sample and its FASTQ file. It is named after the plan file
     * ({@code rs.plan}), so that each plan has a map of its own.
     *
     * @return the file
     */
    public File getSamplesMapFile() {
        String plan = new File(stringConfigValue(RSimuConfigKey.RS_PLAN)).getName();
        int dot = plan.lastIndexOf('.');
        return getOutputFile(getFastqDir(), RSimuGoalKey.RS_SAMPLES.getName(), dot > 0 ? plan.substring(0, dot) : plan,
                null, RSimuFileType.FASTQ_MAP, false);
    }

    /**
     * Returns the fastq map file given on the command line, or else that of the samples of
     * {@code rssamples}, so that the goals of Genestrip that read a fastq map read the samples.
     *
     * @return the path of the fastq map file
     */
    @Override
    public String getFastqMapFile() {
        String file = super.getFastqMapFile();
        return file != null ? file : getSamplesMapFile().getAbsolutePath();
    }

    @Override
    protected ConfigKey[] getConfigKeys() {
        if (configKeys == null) {
            List<ConfigKey> keys = new ArrayList<>(Arrays.asList(super.getConfigKeys()));
            keys.addAll(Arrays.asList(RSimuConfigKey.values()));
            configKeys = keys.toArray(new ConfigKey[keys.size()]);
        }
        return configKeys;
    }
}
