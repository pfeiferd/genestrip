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
package org.metagene.genestrip.gdist;

import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.make.ConfigKey;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Properties;

/**
 * An {@link FTProject} with the configuration keys of gdist.
 */
public class GDistProject extends FTProject {
    private ConfigKey[] configKeys;

    /**
     * Creates the project; see {@link FTProject#FTProject}.
     *
     * @param config           the common configuration
     * @param name             the project name
     * @param key              the key for result files of {@code -f}, may be {@code null}
     * @param fastqFiles       the fastq files of {@code -f}, may be {@code null}
     * @param csvFile          the fastq map file of {@code -m}, may be {@code null}
     * @param csvDir           the directory for CSV result files, may be {@code null}
     * @param fastqResDir      the directory for fastq result files, may be {@code null}
     * @param taxids           the tax ids of {@code -tx}, may be {@code null}
     * @param commandLineProps the configuration parameters of {@code -C}, may be {@code null}
     * @param forGoal          the goal the project is created for, may be {@code null}
     * @param dbPath           the database path of {@code -db}, may be {@code null}
     * @param quietInit        whether to log less while initializing
     */
    public GDistProject(GSCommon config, String name, String key, String[] fastqFiles, String csvFile, File csvDir,
                        File fastqResDir, String taxids, Properties commandLineProps, GSGoalKey forGoal,
                        String dbPath, boolean quietInit) {
        super(config, name, key, fastqFiles, csvFile, csvDir, fastqResDir, taxids, commandLineProps, forGoal, dbPath,
                quietInit);
    }

    @Override
    protected ConfigKey[] getConfigKeys() {
        if (configKeys == null) {
            List<ConfigKey> keys = new ArrayList<>(Arrays.asList(super.getConfigKeys()));
            keys.addAll(Arrays.asList(GDistConfigKey.values()));
            configKeys = keys.toArray(new ConfigKey[keys.size()]);
        }
        return configKeys;
    }
}
