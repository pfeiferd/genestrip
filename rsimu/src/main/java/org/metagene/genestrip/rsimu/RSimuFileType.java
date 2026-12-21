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

import org.metagene.genestrip.GSProject;

/**
 * The file types of rsimu beside those of Genestrip.
 */
public enum RSimuFileType implements GSProject.FileType {
    /** A fastq map file: per line a key and a fastq file, as Genestrip reads it. */
    FASTQ_MAP(".txt");

    private final String suffix;

    RSimuFileType(String suffix) {
        this.suffix = suffix;
    }

    @Override
    public String getSuffix() {
        return suffix;
    }
}
