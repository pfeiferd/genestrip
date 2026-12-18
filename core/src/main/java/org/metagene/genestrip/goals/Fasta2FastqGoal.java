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

import me.tongfei.progressbar.ProgressBar;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.fasta.AbstractFastaReader;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.io.StreamingResource;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.util.progressbar.GSProgressBarCreator;

import java.io.*;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Converts the FASTA resources for each key into a FASTQ output file, emitting a synthetic maximal-quality line
 * for every sequence.
 *
 * @param <P> the project type
 */
public class Fasta2FastqGoal<P extends GSProject> extends FileListGoal<P> {
    private final ObjectGoal<Map<String, StreamingResourceStream>, P> fastaMapGoal;
    private final Map<File, String> fileToKeyMap;

    /**
     * Creates the goal, wiring the FASTA-map goal whose resources are converted to FASTQ.
     *
     * @param project the project
     * @param key the goal key
     * @param fastaMapGoal goal providing the FASTA resources per key
     * @param deps additional goal dependencies
     */
    public Fasta2FastqGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastaMapGoal, Goal<P>... deps) {
        super(project, key, (List<File>) null, append(deps, fastaMapGoal));

        this.fastaMapGoal = fastaMapGoal;
        this.fileToKeyMap = new HashMap<>();
    }

    @Override
    protected void provideFiles() {
        for (String key : fastaMapGoal.get().keySet()) {
            File fastqFile = getProject().getOutputFile(getKey().getName(), key, null, GSProject.GSFileType.FASTQ, booleanConfigValue(GSConfigKey.GZIP_FASTQ_OUTPUT));
            addFile(fastqFile);
            fileToKeyMap.put(fastqFile, key);
        }
    }

    /**
     * Returns the FASTA resources feeding the given output file.
     *
     * @param file the FASTQ output file
     * @return the FASTA resources mapped to that file
     */
    protected StreamingResourceStream getFastasForFile(File file) {
        return fastaMapGoal.get().get(fileToKeyMap.get(file));
    }

    @Override
    protected void makeFile(File file) throws IOException {
        StreamingResourceStream fastas = getFastasForFile(file);
        try (OutputStream out = StreamProvider.getOutputStreamForFile(file)) {
            FastqWriter writer = new FastqWriter(out, 65535);
            for (StreamingResource rs : fastas) {
                try (StreamingResource.StreamAccess byteCountAccess = rs.openStream()) {
                    try (ProgressBar pb = isProgressBar() ? GSProgressBarCreator.newGSProgressBar(getKey().getName(), byteCountAccess, null, true) : null) {
                        writer.readFasta(byteCountAccess.getInputStream());
                    }
                }
            }
        }
    }

    /**
     * Indicates whether a progress bar should be shown while processing.
     *
     * @return whether a progress bar should be shown
     */
    protected boolean isProgressBar() {
        return getProject().booleanConfigValue(GSConfigKey.PROGRESS_BAR);
    }

    /**
     * Reads FASTA input and writes it out as FASTQ, using {@code '~'} (maximal quality) for every base.
     */
    protected static class FastqWriter extends AbstractFastaReader {
        // The quality line is written from this block of '~' rather than character by character.
        private static final byte[] QUALITIES = new byte[8192];

        static {
            Arrays.fill(QUALITIES, (byte) '~');
        }

        private static final byte[] LINE_3 = new byte[]{'\n', '+', '\n'};

        private int dataSize;
        private final OutputStream out;

        /**
         * Creates a FASTQ writer over the given output stream.
         *
         * @param out the stream to write FASTQ output to
         * @param bufferSize the read buffer size in bytes
         */
        public FastqWriter(OutputStream out, int bufferSize) {
            super(bufferSize);
            this.out = out;
        }

        @Override
        protected void infoLine() {
            try {
                out.write('@');
                write(target, (size > 0 && target[0] == '>') ? 1 : 0, size - 1);
                out.write('\n');
            } catch (IOException e) {
                throw new UncheckedIOException(e);
            }
        }

        @Override
        protected void startContig() {
            dataSize = 0;
        }

        // A FASTQ input is copied read by read, each with qualities of its own length.
        @Override
        protected void startRead() {
            endContig();
            startContig();
            infoLine();
        }

        @Override
        protected void dataLine() {
            // Strip the trailing line terminator(s) ('\n', or '\r\n' for CRLF); a final line without
            // a newline keeps all bytes. Sequence and the matching quality count (dataSize) stay in sync.
            int end = size;
            while (end > 0 && (target[end - 1] == '\n' || target[end - 1] == '\r')) {
                end--;
            }
            try {
                write(target, 0, end);
            } catch (IOException e) {
                throw new UncheckedIOException(e);
            }
            dataSize += end;
        }

        @Override
        protected void endContig() {
            try {
                out.write(LINE_3);
                for (int rest = dataSize; rest > 0; rest -= QUALITIES.length) {
                    out.write(QUALITIES, 0, Math.min(rest, QUALITIES.length));
                }
                out.write('\n');
            } catch (IOException e) {
                throw new UncheckedIOException(e);
            }
        }

        // Writes the bytes in [start, end) up to the first null byte, as ByteArrayUtil.print did.
        private void write(byte[] array, int start, int end) throws IOException {
            int stop = Math.min(end, array.length);
            for (int i = start; i < stop; i++) {
                if (array[i] == 0) {
                    stop = i;
                    break;
                }
            }
            if (stop > start) {
                out.write(array, start, stop - start);
            }
        }
    }
}
