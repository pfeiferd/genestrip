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
