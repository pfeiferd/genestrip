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
import org.metagene.genestrip.finertree.FinerTreeMain;

import java.io.File;
import java.util.Properties;

/**
 * Command line entry point of gdist: behaves like {@link FinerTreeMain} and adds the gdist goals.
 *
 * @param <P> the project type
 */
public abstract class GDistMain<P extends GDistProject> extends FinerTreeMain<P> {
    /** Creates the entry point; a subclass creates the project. */
    protected GDistMain() {
    }

    @Override
    protected GDistMaker<P> createMaker(P project) {
        return new GDistMaker<P>(project);
    }

    /**
     * Runs gdist on the default {@link GDistProject} type from the command line.
     *
     * @param args the command line arguments
     */
    public static void main(String[] args) {
        new GDistMain<GDistProject>() {
            @Override
            protected GDistProject createProject(GSCommon config, String name, String key, String[] fastqFiles,
                                                 String csvFile, File csvDir, File fastqResDir, String taxids,
                                                 Properties commandLineProps, GSGoalKey forGoal, String dbPath,
                                                 boolean quietInit) {
                return new GDistProject(config, name, key, fastqFiles, csvFile, csvDir, fastqResDir, taxids,
                        commandLineProps, forGoal, dbPath, quietInit);
            }
        }.parseAndRun(args);
    }
}
