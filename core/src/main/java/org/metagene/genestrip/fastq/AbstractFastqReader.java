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
package org.metagene.genestrip.fastq;

import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.BlockingQueue;

import org.apache.commons.logging.Log;
import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.io.BufferedLineReader;
import org.metagene.genestrip.util.ByteArrayUtil;
import org.metagene.genestrip.util.GSLogFactory;
import org.metagene.genestrip.util.SimpleBlockingQueue;

/**
 * Abstract multi-threaded FASTQ/FASTA reader. It parses reads into a pool of reusable
 * {@link ReadEntry} buffers and either processes them inline or hands them to a configurable number
 * of consumer threads via a blocking queue, calling {@link #nextEntry(ReadEntry, ConsumerRunnable)} for each.
 */
public abstract class AbstractFastqReader {
    private static final byte[] LINE_3 = new byte[]{'+', '\n'};

    // The quality line of a read without qualities is written from this block of '~'.
    private static final byte[] QUALITIES = new byte[1024];

    static {
        Arrays.fill(QUALITIES, (byte) '~');
    }

    /** The logger used by this reader. */
    protected final Log logger = GSLogFactory.getLog("fastqreader");

    /** Number of reads processed so far. */
    protected long reads;
    /** Number of k-mers counted across all reads processed so far. */
    protected long kMers;
    /** Total number of base pairs across all reads processed so far. */
    protected long readBPs;

    private final BufferedLineReader bufferedLineReaderFastQ;
    private final ReadEntry[] readStructPool;
    private final BlockingQueue<ReadEntry> blockingQueue;
    private final byte[] plusLine;
    /** The k-mer length used when counting k-mers per read. */
    protected final int k;

    // volatile: written by dump() and read by the producer loop on a different thread.
    private volatile boolean dump;

    /** The execution context providing the consumer threads and error handling. */
    protected final ExecutionContext bundle;

    /** The consumers, one per consumer thread (or a single one when reads are processed inline). */
    private final ConsumerRunnable[] consumerRunnables;

    /**
     * Creates a reader for k-mers of length {@code k}, allocating read buffers of
     * {@code initialSizeBytes} and starting the number of consumer threads given by the execution
     * context (or processing inline if that number is zero).
     *
     * @param k the k-mer length used when counting k-mers per read.
     * @param initialSizeBytes the initial size in bytes of each allocated read buffer.
     * @param maxQueueSize the maximum number of read entries buffered in the blocking queue.
     * @param bundle the execution context providing the consumer threads and error handling.
     * @param withProbs whether reads carry per-base quality (probability) values.
     * @param config optional configuration passed on to the read-entry and runnable factories.
     */
    public AbstractFastqReader(int k, int initialSizeBytes, int maxQueueSize, ExecutionContext bundle,
                               boolean withProbs, Object... config) {
        this.k = k;
        this.bundle = bundle;
        bufferedLineReaderFastQ = new BufferedLineReader();
        int consumerNumber = bundle.getThreads();
        plusLine = new byte[initialSizeBytes];
        readStructPool = new ReadEntry[consumerNumber == 0 ? 2 : (maxQueueSize + consumerNumber + 2)];
        for (int i = 0; i < readStructPool.length; i++) {
            readStructPool[i] = createReadEntry(initialSizeBytes, withProbs, config);
        }
        blockingQueue = consumerNumber == 0 ? null
                : createBlockingQueue(maxQueueSize);

        // One consumer object per consumer thread - and one even when reads are processed inline
        // (consumerNumber == 0), so that nextEntry() always has a consumer to work with. Subclasses
        // hang their per-thread scratch off these objects, which is what makes that state private to
        // a thread by construction rather than by convention.
        consumerRunnables = new ConsumerRunnable[consumerNumber == 0 ? 1 : consumerNumber];
        for (int i = 0; i < consumerRunnables.length; i++) {
            consumerRunnables[i] = createRunnable(i, config);
        }
        if (blockingQueue != null) {
            for (ConsumerRunnable consumer : consumerRunnables) {
                bundle.execute(consumer);
            }
        }
    }

    /**
     * Returns the consumer belonging to the given consumer index. Subclasses that keep per-thread
     * state on their own {@link ConsumerRunnable} subclass use this to reach it - typically right
     * after their own constructor has computed what that state needs.
     *
     * @param index the consumer index.
     * @return the consumer for that index.
     */
    protected final ConsumerRunnable getConsumer(int index) {
        return consumerRunnables[index];
    }

    /**
     * Creates the blocking queue used to hand read entries to the consumer threads.
     *
     * @param maxQueueSize the maximum number of read entries the queue may hold.
     * @return the blocking queue used to pass read entries to the consumer threads.
     */
    protected BlockingQueue<ReadEntry> createBlockingQueue(int maxQueueSize) {
        // This simple blocking queue gives about 5% to 10% performance boost (on my Mac)
        // over the ArrayBlockingQueue. Also, it does not cause any memory churn
        // (unlike ArrayBlockingQueue).
        return new SimpleBlockingQueue<>(maxQueueSize);
        // return new ArrayBlockingQueue<>(maxQueueSize);
    }

    /**
     * Logs any exceptions raised on consumer threads and rethrows the first as a runtime exception.
     */
    // Made final for potential inlining by JVM
    protected final void checkAndLogConsumerThreadProblem() {
        synchronized (bundle) {
            if (bundle.hasThrowables()) {
                // To avoid co modification exception due to mo
                List<Throwable> b = new ArrayList<>(bundle.getThrowableList());
                for (Throwable t : b) {
                    if (getLogger().isErrorEnabled()) {
                        getLogger().error("Error in consumer thread: ", t);
                    }
                }
                bundle.clearThrowableList();
                if (b.size() > 0) {
                    // Let's take the first one of the potentially  many exceptions and wrap it.
                    throw new RuntimeException("Error(s) in consumer thread(s).", b.get(0));
                } else {
                    throw new RuntimeException("Error(s) in consumer thread(s).");
                }
            }
        }
    }

    /**
     * Creates the consumer for the given index, which takes read entries from the queue, processes
     * them via {@link #nextEntry(ReadEntry, ConsumerRunnable)} and returns them to the pool.
     * Subclasses override this to supply their own {@link ConsumerRunnable} subclass carrying their
     * per-thread state.
     *
     * @param rindex the index identifying this consumer thread.
     * @param config optional configuration for the consumer thread.
     * @return the runnable executed by the consumer thread.
     */
    protected ConsumerRunnable createRunnable(int rindex, Object... config) {
        return new ConsumerRunnable(this, rindex);
    }

    /**
     * One consumer thread of the reader: it takes read entries from the queue and hands them to
     * {@link #nextEntry(ReadEntry, ConsumerRunnable)} until the reader is dumped.
     * <p>
     * It is a named (and static) class rather than an anonymous runnable so that subclasses can
     * extend it and keep their per-thread scratch - counters, buffers, prefetch arrays - in its
     * fields. That makes the ownership structural: a consumer can only reach its own state, so no
     * two threads can end up writing neighbouring slots of one shared array.
     * <p>
     * Note it is created from the reader's constructor, i.e. before a subclass constructor has run.
     * A subclass therefore fills in its state afterwards, via {@link #getConsumer(int)}; the queue's
     * handoff establishes the happens-before edge that publishes it to the consumer thread.
     */
    protected static class ConsumerRunnable implements Runnable {
        /** The reader this consumer belongs to. */
        protected final AbstractFastqReader reader;
        /** The index of this consumer among the reader's consumers. */
        protected final int index;

        /**
         * Creates the consumer for the given reader and index.
         *
         * @param reader the reader this consumer belongs to.
         * @param index the index of this consumer among the reader's consumers.
         */
        public ConsumerRunnable(AbstractFastqReader reader, int index) {
            this.reader = reader;
            this.index = index;
        }

        /**
         * Returns the index of this consumer among the reader's consumers.
         *
         * @return the consumer index.
         */
        public final int getIndex() {
            return index;
        }

        @Override
        public void run() {
            while (!reader.dump) {
                try {
                    ReadEntry readStruct = reader.blockingQueue.take();
                    reader.nextEntry(readStruct, this);
                    readStruct.pooled = true;
                } catch (IOException e) {
                    throw new RuntimeException(e);
                } catch (InterruptedException e) {
                    if (!reader.dump) {
                        throw new RuntimeException(e);
                    }
                }
            }
        }
    }

    /**
     * Creates a pooled read-entry buffer; subclasses may override to use a specialized entry.
     *
     * @param initialReadSizeBytes the initial size in bytes of the entry's buffers.
     * @param withProbs whether the entry carries per-base quality (probability) values.
     * @param config optional configuration for the created entry.
     * @return the newly created read entry.
     */
    protected ReadEntry createReadEntry(int initialReadSizeBytes, boolean withProbs, Object... config) {
        return new ReadEntry(initialReadSizeBytes, withProbs);
    }

    /**
     * Signals the reader to stop and interrupts all consumer threads.
     */
    public void dump() {
        dump = true;
        bundle.interruptAll();
    }

    /**
     * Returns the logger used by this reader.
     *
     * @return the logger used by this reader.
     */
    protected Log getLogger() {
        return logger;
    }

    /**
     * Reads all reads from the given stream (as FASTA if {@code fasta} is true, otherwise FASTQ),
     * dispatching them and waiting for all consumer threads to finish.
     *
     * @param inputStream the stream to read reads from.
     * @param fasta if {@code true} the input is parsed as FASTA, otherwise as FASTQ.
     * @throws IOException if the stream cannot be read.
     */
    protected void readFastq(InputStream inputStream, boolean fasta) throws IOException {
        start();
        reads = 0;
        kMers = 0;
        readBPs = 0;
        bufferedLineReaderFastQ.setInputStream(inputStream);

        if (fasta) {
            doReadFasta();
        } else {
            doReadFastq();
        }
// This newer approach caused the threads to hang at the end of the reading process.
// I can't be bothered to find out why, so I use the older (ugly) polling approach which works well...		
//		readsDone = true;
//		if (blockingQueue != null) {
//			readStruct.pooled = true;
//			boolean stillWorking = true;
//			while (stillWorking) {
//				checkAndLogConsumerThreadProblem();
//				stillWorking = false;
//				for (int i = 0; i < readStructPool.length; i++) {
//					synchronized (mainThread) {
//						if (!readStructPool[i].pooled) {
//							stillWorking = true;
//							try {
//								mainThread.wait();
//							} catch (InterruptedException e) {
//								// Ignore.
//							}
//							break;
//						}
//					}
//				}
//			}
//		}
        if (blockingQueue != null) {
            // Gentle polling and waiting until all consumers are done.
            boolean stillWorking = true;
            while (stillWorking) {
                checkAndLogConsumerThreadProblem();
                stillWorking = false;
                for (int i = 0; i < readStructPool.length; i++) {
                    if (!readStructPool[i].pooled) {
                        stillWorking = true;
                        try {
                            Thread.sleep(100);
                        } catch (InterruptedException e) {
                            // Ignore.
                        }
                        break;
                    }
                }
            }
        }

        done();
    }

    // The input ended before the '+' line of a read, as it does when a file that is not fastq is
    // read as fastq - for instance a mapping file given via -f instead of -m.
    private IOException missingPlusLine(ReadEntry readStruct) {
        int size = Math.max(0, Math.min(readStruct.readDescriptorSize, 100));
        String header = new String(readStruct.readDescriptor, 0, size, StandardCharsets.UTF_8);
        return new IOException("Not a fastq file or truncated: the input ended without the '+' line of read "
                + (reads + 1) + " (header line '" + header + "'). A mapping file of fastq files is given via -m, not -f.");
    }

    /**
     * Returns the size of a line without a trailing carriage return, so that files with Windows line
     * ends (CRLF) give the same reads as files with LF.
     */
    private static int stripCR(byte[] line, int size) {
        return size > 0 && line[size - 1] == '\r' ? size - 1 : size;
    }

    /**
     * Turns the result {@code end} of {@link BufferedLineReader#nextLine(byte[], int)} into the end of
     * the line without its '\n': {@code start - 1} at the end of the input, {@code target.length} if the
     * line did not fit. The last line of an input need not end with '\n'; it then keeps all its bytes.
     */
    static int lineSize(byte[] target, int start, int end) {
        if (end > start && end <= target.length && target[end - 1] != '\n') {
            return end;
        }
        return end - 1;
    }

    private int nextLine(byte[] target, int start) throws IOException {
        return lineSize(target, start, bufferedLineReaderFastQ.nextLine(target, start));
    }

    /**
     * Parses the input as FASTQ, dispatching one {@link ReadEntry} per read.
     *
     * @throws IOException if the input cannot be read.
     */
    protected void doReadFastq() throws IOException {
        ReadEntry readStruct = nextFreeReadStruct();
        for (readStruct.readDescriptorSize = nextLine(readStruct.readDescriptor, 0); readStruct.readDescriptorSize >= 0;
             readStruct.readDescriptorSize = nextLine(readStruct.readDescriptor, 0)) {
            readStruct.readDescriptorSize = stripCR(readStruct.readDescriptor, readStruct.readDescriptorSize);
            // Blank lines (e.g. at the end of the input) are not reads.
            if (readStruct.readDescriptorSize == 0) {
                continue;
            }
            readStruct.readDescriptor[readStruct.readDescriptorSize] = 0;
            readStruct.readSize = nextLine(readStruct.read, 0);
            if (readStruct.readSize == readStruct.read.length) {
                readStruct.growReadBuffer(bufferedLineReaderFastQ);
            }
            boolean crlf = readStruct.readSize > 0 && readStruct.read[readStruct.readSize - 1] == '\r';
            readStruct.readSize = stripCR(readStruct.read, readStruct.readSize);

            int newSize = nextLine(readStruct.read, readStruct.readSize);
            // If there is no '+' then the line still belongs to the read.
            // At the end of the input, nextLine adds nothing and newSize falls below readSize; the byte
            // at readSize is then left over from an earlier read and must not be tested.
            while (newSize < readStruct.readSize || readStruct.read[readStruct.readSize] != '+') {
                if (newSize < readStruct.readSize) {
                    throw missingPlusLine(readStruct);
                }
                readStruct.readSize = newSize;
                if (newSize == readStruct.read.length) {
                    readStruct.growReadBuffer(bufferedLineReaderFastQ);
                }
                readStruct.readSize = stripCR(readStruct.read, readStruct.readSize);
                newSize = nextLine(readStruct.read, readStruct.readSize);
            }
            readStruct.read[readStruct.readSize] = 0;
            // This means the buffer (i.e. readStruct.read) was full but we found the '+',
            // but still not passed the plus line
            // as not read passed the buffer
            if (newSize == readStruct.read.length) {
                // Dump the rest of the plus line here (until eol reached).
                bufferedLineReaderFastQ.nextLine(plusLine);
            }

            // We got passed the '+' line...
            if (readStruct.readProbs != null) {
                int readProbsSize = stripCR(readStruct.readProbs, nextLine(readStruct.readProbs, 0));
                while (readProbsSize < readStruct.readSize) {
                    int oldSize = readProbsSize;
                    readProbsSize = nextLine(readStruct.readProbs, readProbsSize);
                    // The means we reached EOF:
                    if (readProbsSize == oldSize - 1) {
                        break;
                    }
                    readProbsSize = stripCR(readStruct.readProbs, readProbsSize);
                }
                readStruct.readProbsSize = readProbsSize;
                readStruct.readProbs[readProbsSize] = 0;
            } else {
                // skipLine does not see the bytes, so a CRLF sequence line stands for CRLF quality lines.
                int lineEnd = crlf ? 2 : 1;
                int readProbsSize = bufferedLineReaderFastQ.skipLine() - lineEnd;
                while (readProbsSize < readStruct.readSize) {
                    int skipped = bufferedLineReaderFastQ.skipLine();
                    // The means we reached EOF:
                    if (skipped == 0) {
                        // The last line had no line end, but one was taken off for it.
                        if (readProbsSize + lineEnd >= readStruct.readSize) {
                            readProbsSize = Math.min(readProbsSize + lineEnd, readStruct.readSize);
                        }
                        break;
                    }
                    readProbsSize += skipped - lineEnd;
                }
                readStruct.readProbsSize = readProbsSize;
            }

            readStruct.readNo = reads;

            reads++;
            if (readStruct.readSize >= k) {
                kMers += readStruct.readSize - k + 1;
            }
            readBPs += readStruct.readSize;
            if (blockingQueue == null) {
                nextEntry(readStruct, consumerRunnables[0]);
                readStruct.pooled = true;
                if (dump) {
                    throw new FastqReaderInterruptedException();
                }
            } else {
                try {
                    blockingQueue.put(readStruct);
                } catch (InterruptedException e) {
                    // A consumer that dies records its throwable and calls interruptAll(), which
                    // interrupts this thread too - so an interrupt here is usually the symptom and
                    // never the cause. Reporting the cause first keeps the real stack trace from
                    // being replaced by a FastqReaderInterruptedException, which reads as "the reader
                    // was asked to stop" and would file a genuine failure as an orderly abort. With
                    // no consumer problem the interrupt stands on its own and is exactly that.
                    checkAndLogConsumerThreadProblem();
                    throw new FastqReaderInterruptedException(e);
                }
            }
            checkAndLogConsumerThreadProblem();
            readStruct = nextFreeReadStruct();
            updateProgress();
        }
        readStruct.pooled = true;
    }

    /**
     * Parses the input as FASTA, dispatching one {@link ReadEntry} per sequence.
     *
     * @throws IOException if the input cannot be read.
     */
    protected void doReadFasta() throws IOException {
        ReadEntry readStruct = nextFreeReadStruct();
        for (readStruct.readDescriptorSize = nextLine(readStruct.readDescriptor, 0);
             readStruct != null && readStruct.readDescriptorSize >= 0; ) {
            readStruct.readDescriptorSize = stripCR(readStruct.readDescriptor, readStruct.readDescriptorSize);
            readStruct.readDescriptor[readStruct.readDescriptorSize] = 0;
            readStruct.readDescriptor[0] = '@';

            // ByteArrayUtil.println(readStruct.readDescriptor, System.out);

            readStruct.readSize = 0;
            int newSize = nextLine(readStruct.read, readStruct.readSize);
            // If there is no '>' then the line still belongs to the read.
            while (readStruct.read[readStruct.readSize] != '>' && newSize > readStruct.readSize - 1) {
                readStruct.readSize = newSize;
                if (newSize == readStruct.read.length) {
                    readStruct.growReadBuffer(bufferedLineReaderFastQ);
                }
                readStruct.readSize = stripCR(readStruct.read, readStruct.readSize);
                newSize = nextLine(readStruct.read, readStruct.readSize);
            }

            ReadEntry readStruct2 = null;
            // Not reached EOF?
            if (newSize != readStruct.readSize - 1) {
                readStruct2 = nextFreeReadStruct();
                int len = newSize - readStruct.readSize;
                System.arraycopy(readStruct.read, readStruct.readSize, readStruct2.readDescriptor, 0, len);
                if (newSize == readStruct.read.length) {
                    readStruct2.readDescriptorSize = nextLine(readStruct2.readDescriptor, len);
                } else {
                    readStruct2.readDescriptorSize = len;
                }
            }

            readStruct.read[readStruct.readSize] = 0;
//			ByteArrayUtil.println(readStruct.read, System.out);

            readStruct.readNo = reads;
            reads++;
            if (readStruct.readSize >= k) {
                kMers += readStruct.readSize - k + 1;
            }
            readBPs += readStruct.readSize;
            readStruct.readProbsSize = -1; // Indicate no probs available.
            if (blockingQueue == null) {
                nextEntry(readStruct, consumerRunnables[0]);
                readStruct.pooled = true;
                if (dump) {
                    throw new FastqReaderInterruptedException();
                }
            } else {
                try {
                    blockingQueue.put(readStruct);
                } catch (InterruptedException e) {
                    // A consumer that dies records its throwable and calls interruptAll(), which
                    // interrupts this thread too - so an interrupt here is usually the symptom and
                    // never the cause. Reporting the cause first keeps the real stack trace from
                    // being replaced by a FastqReaderInterruptedException, which reads as "the reader
                    // was asked to stop" and would file a genuine failure as an orderly abort. With
                    // no consumer problem the interrupt stands on its own and is exactly that.
                    checkAndLogConsumerThreadProblem();
                    throw new FastqReaderInterruptedException(e);
                }
            }
            checkAndLogConsumerThreadProblem();
            updateProgress();
            readStruct = readStruct2;
        }
        if (readStruct != null) {
            readStruct.pooled = true;
        }
    }

    /**
     * Hook called after each read is dispatched so subclasses can report progress; does nothing by
     * default.
     */
    protected void updateProgress() {
    }

    private ReadEntry nextFreeReadStruct() {
        for (int i = 0; i < readStructPool.length; i++) {
            if (readStructPool[i].pooled) {
                readStructPool[i].pooled = false;
                return readStructPool[i];
            }
        }
        throw new IllegalStateException("There should always be a read structs available...");
    }

    /**
     * Writes the given read entry to the output stream in a thread-safe manner and updates the write
     * statistics.
     *
     * @param readStruct the read entry to write.
     * @param out the output stream to write to.
     * @throws IOException if writing to the stream fails.
     */
    protected void rewriteInput(ReadEntry readStruct, OutputStream out) throws IOException {
        synchronized (out) {
            readStruct.write(out);
            updateWriteStats();
        }
    }

    /**
     * Hook called after a read entry is written out so subclasses can update write statistics; does
     * nothing by default.
     */
    protected void updateWriteStats() {
    }

    /**
     * Processes a single read entry. Called on consumer threads, so it must be thread-safe; it may
     * freely operate on the given read entry.
     *
     * @param readStruct the read entry to process.
     * @param consumer the consumer invoking this method, carrying its per-thread state.
     * @throws IOException if processing the read entry fails.
     */
    // Must be thread safe. Can freely operate on readStruct.
    protected abstract void nextEntry(ReadEntry readStruct, ConsumerRunnable consumer) throws IOException;

    /**
     * Hook called after all reads have been processed; does nothing by default.
     *
     * @throws IOException if the subclass fails to finalize processing.
     */
    protected void done() throws IOException {
    }

    /**
     * Hook called before reading begins; does nothing by default.
     *
     * @throws IOException if the subclass fails to initialize.
     */
    protected void start() throws IOException {
    }

    /**
     * A reusable, pooled buffer holding one read's descriptor, sequence and (optional) quality
     * bytes.
     */
    protected static class ReadEntry {
        /** The zero-based sequential number of this read. */
        public long readNo;
        /** Whether this entry is currently free in the pool and available for reuse. */
        // volatile: written by consumer threads, read by the producer's pool/poll loop.
        public volatile boolean pooled;

        /** The buffer holding the read's descriptor (header) bytes. */
        public final byte[] readDescriptor;
        /** The number of valid bytes in {@link #readDescriptor}. */
        public int readDescriptorSize;

        /** The buffer holding the read's sequence bytes. */
        public byte[] read;
        /** The number of valid bytes in {@link #read}. */
        public int readSize;

        /** The buffer holding the read's per-base quality bytes, or {@code null} if none. */
        public byte[] readProbs;
        /** The number of valid bytes in {@link #readProbs}, or {@code -1} if none. */
        public int readProbsSize;

        /**
         * Creates a read entry with buffers of the given size.
         *
         * @param maxReadSizeBytes the initial size in bytes of the entry's buffers.
         * @param withProbs whether a per-base quality buffer is allocated.
         */
        protected ReadEntry(int maxReadSizeBytes, boolean withProbs) {
            readDescriptor = new byte[maxReadSizeBytes];
            read = new byte[maxReadSizeBytes];
            readProbs = withProbs ? new byte[maxReadSizeBytes] : null;

            pooled = true;
        }

		/*
		public void print(PrintStream printStream) {
			ByteArrayUtil.println(readDescriptor, printStream);
			ByteArrayUtil.println(read, printStream);
			printStream.println('+');
			if (readProbs != null && readProbsSize >= 0) {
				ByteArrayUtil.println(readProbs, printStream);
			}
			else {
				for (int i = 0; i < readProbsSize; i++) {
					printStream.print('~');
				}
				printStream.println();
			}
		}
		 */

        /**
         * Writes this read to the stream in FASTQ format, synthesizing '~' quality values when none
         * are present.
         *
         * @param out the output stream to write to.
         * @throws IOException if writing to the stream fails.
         */
        public void write(OutputStream out) throws IOException {
            out.write(readDescriptor, 0, readDescriptorSize);
            out.write('\n');
            out.write(read, 0, readSize);
            out.write('\n');
            out.write(LINE_3);
            if (readProbs != null && readProbsSize >= 0) {
                out.write(readProbs, 0, readProbsSize);
            } else {
                for (int rest = readSize; rest > 0; rest -= QUALITIES.length) {
                    out.write(QUALITIES, 0, Math.min(rest, QUALITIES.length));
                }
            }
            out.write('\n');
        }

        /**
         * Doubles the read buffer (and the probability buffer, if present) until the current line
         * fits, continuing to read the line from the given reader.
         *
         * @param lineReader the reader to continue reading the current line from.
         * @throws IOException if reading from the reader fails.
         */
        protected final void growReadBuffer(BufferedLineReader lineReader) throws IOException {
            while (readSize == read.length) {
                byte[] newBuffer = new byte[read.length * 2];
                System.arraycopy(read, 0, newBuffer, 0, read.length);
                int end = lineReader.nextLine(newBuffer, read.length);
                // Nothing more at the end of the input: the line filled the old buffer exactly.
                readSize = end == read.length ? end : lineSize(newBuffer, read.length, end);
                read = newBuffer;
            }
            if (readProbs != null) {
                // Probs must grow in the same way.
                readProbs = new byte[read.length];
            }
        }
    }
}
