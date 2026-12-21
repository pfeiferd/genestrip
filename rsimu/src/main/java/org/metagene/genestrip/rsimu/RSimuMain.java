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
import java.util.Properties;

import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.gdist.GDistMain;

/**
 * The command line of rsimu: that of gdist, with the goals of rsimu.
 *
 * @param <P> the project type
 */
public abstract class RSimuMain<P extends RSimuProject> extends GDistMain<P> {
    /**
     * Creates the command line.
     */
    protected RSimuMain() {
    }

    @Override
    protected RSimuMaker<P> createMaker(P project) {
        return new RSimuMaker<P>(project);
    }

    /**
     * Runs the command line.
     *
     * @param args the arguments
     */
    public static void main(String[] args) {
        new RSimuMain<RSimuProject>() {
            @Override
            protected RSimuProject createProject(GSCommon config, String name, String key, String[] fastqFiles,
                                                 String csvFile, File csvDir, File fastqResDir, String taxids,
                                                 Properties commandLineProps, GSGoalKey forGoal, String dbPath,
                                                 boolean quietInit) {
                return new RSimuProject(config, name, key, fastqFiles, csvFile, csvDir, fastqResDir, taxids,
                        commandLineProps, forGoal, dbPath, quietInit);
            }
        }.parseAndRun(args);
    }
}
