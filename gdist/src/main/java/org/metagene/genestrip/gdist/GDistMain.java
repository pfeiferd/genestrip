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
package org.metagene.genestrip.gdist;

import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.finertree.FinerTreeMain;

import java.io.File;
import java.util.Properties;

/**
 * Command line entry point of gdist: behaves like {@link FinerTreeMain} and adds the gdist goals.
 */
public abstract class GDistMain<P extends GDistProject> extends FinerTreeMain<P> {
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
