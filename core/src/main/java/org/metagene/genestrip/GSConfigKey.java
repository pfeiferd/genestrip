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
package org.metagene.genestrip;

import java.io.PrintStream;
import java.lang.annotation.Annotation;
import java.util.*;

import org.metagene.genestrip.probfilter.BlockedBloomFilter;
import org.metagene.genestrip.store.RadixKMerStore;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;
import org.metagene.genestrip.make.*;
import org.metagene.genestrip.make.ConfigParamInfo.BooleanConfigParamInfo;
import org.metagene.genestrip.make.ConfigParamInfo.DoubleConfigParamInfo;
import org.metagene.genestrip.make.ConfigParamInfo.IntConfigParamInfo;
import org.metagene.genestrip.make.ConfigParamInfo.ListConfigParamInfo;
import org.metagene.genestrip.make.ConfigParamInfo.LongConfigParamInfo;
import org.metagene.genestrip.make.ConfigParamInfo.StringConfigParamInfo;
import org.metagene.genestrip.goals.AdapterFastaGoal;
import org.metagene.genestrip.goals.AdditionalFastasGoal;
import org.metagene.genestrip.refseq.ReferenceGenomes;
import org.metagene.genestrip.tax.Rank;

/**
 * Enumeration of all Genestrip configuration parameters. Each constant binds a configuration name
 * to its {@link ConfigParamInfo} (type, value range and default) and to the goals it applies to.
 * Constants annotated with {@link MDDescription} contribute to the generated documentation.
 */
public enum GSConfigKey implements ConfigKey {
	// General
	/** The log level used by Genestrip. */
	@MDDescription("Only the log levels `error`, `warn`, `info` and `trace` are used by Genestrip.")
	LOG_LEVEL("logLevel", new LogLevelConfigParamInfo("info")),
	/** Number of consumer threads used for matching, filtering and the database update phase. */
	@MDDescription("The number of consumer threads *n* when processing data with respect to the goals `match`, `filter` and also so during the update phase of the `db` goal. "
			+ "There is always one additional thread that reads and uncompresses a corresponding fastq or fasta file (so it is *n + 1* threads in total). "
			+ "When negative, the number of available processors *- 1* is used as *n*. When 0, then the corresponding goals run in single-threaded mode.")
	THREADS("threads", new IntConfigParamInfo(-1, 64, -1), GSGoalKey.DB, GSGoalKey.MATCH, GSGoalKey.MATCHLR, GSGoalKey.FILTER),
	/** Whether to show a progress bar for longer running steps. */
	@MDDescription("Whether to show a progress bar on the command line for longer taking process steps.")
	PROGRESS_BAR("progressBar", new BooleanConfigParamInfo(true), GSGoalKey.DB, GSGoalKey.MATCH, GSGoalKey.MATCHLR, GSGoalKey.FILTER,
			GSGoalKey.DB2FASTQ, GSGoalKey.PRIMER_PAIRS, GSGoalKey.FASTA2FASTQ),
	/** Update period in milliseconds for the progress bar. */
	@MDDescription("Update period in ms for progress bar (if shown).")
	PROGRESS_BAR_UPDATE("progressBarUpdateMs", new IntConfigParamInfo(100, Integer.MAX_VALUE, 1000), GSGoalKey.DB, GSGoalKey.MATCH, GSGoalKey.MATCHLR, GSGoalKey.FILTER),
	/** The k-mer length k in base pairs. */
	@MDDescription("The number of base pairs *k* for *k*-mers. "
			+ "Changes to this values do *not* affect the memory usage of a database.")
	// Max is 31, not 32: at k=32 a k-mer fills all 64 bits, so the all-T k-mer equals the -1L
	// "invalid k-mer" sentinel used throughout CGAT/the matcher (causing a hang) and longToKMer
	// would see negative values. k<=31 keeps the top bits free for the sentinel.
	KMER_SIZE("kMerSize", new IntConfigParamInfo(15, 31, 31), GSGoalKey.DB, GSGoalKey.FILTER, GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Extract key that read descriptors must match for extraction. */
	@MDDescription("Extract key for read descriptors. The beginning of a descriptor must match this key after the '@' for the read to be written.")
	EXTRACT_KEY("extractKey", new StringConfigParamInfo(""), GSGoalKey.EXTRACT),

	// Genomic data download
	/** Base URL for downloading the taxonomy and Genbank files. */
	@MDDescription("This base URL will be extended by `/pub/taxonomy/` in order to download the taxonomy file `taxdmp.zip` and by `/genomes/genbank` for files from Genbank.")
	HTTP_BASE_URL("httpBaseURL", new StringConfigParamInfo("https://ftp.ncbi.nlm.nih.gov"), GSGoalKey.DB),
	/** FTP base URL for NCBI downloads. */
	FTP_BASE_URL("ftpBaseURL", new StringConfigParamInfo("ftp.ncbi.nih.gov"), GSGoalKey.DB),
	/** HTTP base URL for downloading RefSeq data. */
	@MDDescription("This [mirror](https://www.funet.fi/pub/mirrors/ftp.ncbi.nlm.nih.gov/refseq/) might be considered as an alternative. (No other mirror sites are known.)")
	REF_SEQ_HTTP_BASE_URL("refseq.httpBaseURL", new StringConfigParamInfo("https://ftp.ncbi.nlm.nih.gov/refseq"),
			GSGoalKey.DB),
	/** FTP base URL for downloading RefSeq data. */
	REF_SEQ_FTP_BASE_URL("refseq.ftpBaseURL", new StringConfigParamInfo("ftp.ncbi.nih.gov"), GSGoalKey.DB),
	/** Whether to download NCBI data over HTTP(S) rather than FTP. */
	@MDDescription("Use http(s) to download data from NCBI. If `false`, then Genestrip will do anonymous FTP instead (with login and password set to `anonymous`).")
	USE_HTTP("useHttp", new BooleanConfigParamInfo(true), GSGoalKey.DB),
	/** Whether to continue downloading when a file is missing on the server. */
	@MDDescription("If `true`, then a download of files from NCBI will not stop in case a file is missing on the server.")
	IGNORE_MISSING_FASTAS("ignoreMissingFastas", new BooleanConfigParamInfo(false), GSGoalKey.DB),
	/** Whether an unknown key, or a value its key cannot take, ends the run instead of being warned about. */
	@MDDescription("Whether an unknown configuration key, or a value that its key cannot take, ends the run. If `false` (the default), it is reported as a warning and the key keeps its default, which lets a run proceed with a configuration that says something else than it does: a value a *newer* Genestrip understands and the running one does not is silently ignored this way, and so is a key that a *newer* Genestrip no longer has. Set it to `true` for runs long enough that one wants to hear about that at the start rather than at the end. A key belonging to another goal stays a warning either way, since one configuration file serves every goal of a project. Note that the `ft.` keys only count as known when the run is an `ft` one.")
	STRICT_CONFIG_CHECK("strictConfigCheck", new BooleanConfigParamInfo(false)),
	/** Number of download attempts per file before giving up. */
	@MDDescription("The number of download attempts for a file before giving up.")
	MAX_DOWNLOAD_TRIES("maxDownloadTries", new IntConfigParamInfo(1, 1024, 5), GSGoalKey.DB),
	/** Which type of RefSeq sequence files to include. */
	@MDDescription("Which type of sequence files to include from the RefSeq. RNA files from the RefSeq end with `rna.fna.gz`, whereas genomes end with `genomic.fna.gz`.")
	SEQ_TYPE("seqType", new SeqTypeConfigParamInfo(SeqType.GENOMIC), GSGoalKey.DB),
	/** Rank up to which requested tax ids are completed by taxonomy descendants. */
	@MDDescription("The rank up to which tax ids from `taxids.txt` will be completed by descendants of the taxonomy tree (the set rank included). "
			+ "If not set, the completion will traverse down to the lowest possible levels of the [taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip). "
			+ "Typical values could be `species` or `strain`, but  all values used for assigning ranks in the taxonomy are possible.")
	RANK_COMPLETION_DEPTH("rankCompletionDepth", new RankConfigParamInfo(null), GSGoalKey.DB),
	/** Rank at which a genome is filed, taxa below it being folded into it. */
	@MDDescription("The rank at which a genome is filed in the taxonomy tree: a genome whose accession resolves to a taxon *below* this rank is attached to its ancestor at this rank instead, "
			+ "and the taxa in between, having nothing left that requires them, drop out of the tree. If not set, every genome is filed where the taxonomy puts it. "
			+ "Typical value is `species`. "
			+ "WHY: the NCBI taxonomy carries a strain node for a small and arbitrary minority of the genomes of a well-sequenced species -- the reference strains -- and none for the rest. "
			+ "Those strain nodes become children of the species beside the node holding everything else, which costs twice. "
			+ "A *k*-mer shared between a reference strain and the bulk then has its lowest common ancestor at the species and is stranded there, and the genomes under a strain node are invisible to a refinement of the species' children, so no clustering can ever place them beside their relatives. "
			+ "Folding them into the species removes both effects at once. "
			+ "TWO USES, told apart by `fileNodes` / `genomeNodes`. WITH either of them each genome keeps a node of its own and stays "
			+ "the data taxon: the fold only lifts the genomes onto one level, so that a refinement below the fold rank sees all of "
			+ "them and can cluster strains. WITHOUT them every genome of a taxon is filed at the fold rank, which then is the data "
			+ "taxon itself -- nothing below it is left to refine, and the quality measures count that rank rather than the genomes "
			+ "under it. With `species` that is what makes *prec(a)* speak of species: a *k*-mer naming one species and nothing else "
			+ "then scores 1 rather than one over however many strain nodes the taxonomy happens to carry. "
			+ "A rank that no ancestor of a genome carries leaves that genome where it is.")
	FOLD_TAXA_BELOW("foldTaxaBelow", new RankConfigParamInfo(null), GSGoalKey.DB, GSGoalKey.FILL_DB, GSGoalKey.TEMPINDEX),
	/** Whether md5 checksums may be skipped via a cached {@code .md5ok} marker file. */
	@MDDescription("If true, then md5 check sums may be skipped by creating and accessing a file named `<file>.md5ok` " +
			"that marks whether the md5 check sum of `<file>` was found to be ok after a previous download of `<file>`.")
	CHECK_SUM_CACHE_FILE(FileDownloadGoal.CHECK_SUM_CACHE_FILE.getName(), FileDownloadGoal.CHECK_SUM_CACHE_FILE.getInfo(), GSGoalKey.DB),

	// Limit database size
	/** Maximum number of genomes per tax id included in the database. */
	@MDDescription("The maximum number of genomes per tax id to be included in the database. It counts assemblies rather than fasta entries, so a species "
			+ "held as draft assemblies of three hundred contigs each is treated like one held as single chromosomes. "
			+ "Only the accession kinds an assembly is made of are counted -- `AC_`, `NC_` and `NZ_`. A region record "
			+ "(`NG_`, `NT_`, `NW_`) is a few kilobases out of a genome and never an assembly of one, so it takes no "
			+ "genome's place however many of them a taxon has; whether such records enter the database at all is what "
			+ "`refseq.assemblyAccessionsOnly` decides, and the two questions are separate. "
			+ "A genome is recognised from the accession alone. A WGS accession is a letter prefix naming the sequencing project, a "
			+ "two-digit assembly version and a contig number - `NZ_CABEIU010000001` - so all contigs of one draft assembly share the "
			+ "letters and are counted as one genome, across assembly versions too. Anything else, a finished replicon such as "
			+ "`NZ_CP012345`, stands for itself, which counts the chromosome and each plasmid of a finished genome separately - and "
			+ "likewise every segment of a segmented virus, so a limit below the segment count takes such a virus apart. That is an error "
			+ "of one to three per assembly, where a contig count is out by seventy. It is corrected where "
			+ "`refseq.genomesOnly` is not `off`: there the sequences of an assembly have been matched against NCBI's assembly "
			+ "summary and are known, so they are counted as the one genome they are. Without that switch the error stands, and it is "
			+ "small because the genomes a release is mostly made of are draft assemblies, whose contigs the accession does group. "
			+ "Measured against one RefSeq release this recovers 8,919 "
			+ "genomes for *S. pneumoniae* where `assembly_summary_refseq.txt` lists 9,263, and 88 to 92 per cent for its neighbours. "
			+ "A genome enters whole: once its first contig is admitted the rest follow, since half an assembly is not what anybody asks for - "
			+ "the contigs of one assembly are scattered through the release files rather than gathered, and the genomes admitted are held "
			+ "as a set for that reason, once, by the pass that sizes the database - every pass after it follows that selection rather than "
			+ "making one of its own, which two passes over the same release would not make alike. "
			+ "It applies to the RefSeq release, which is what needs taming; a fasta a project supplies itself has no accession to group "
			+ "by and is there because somebody chose it. The limit is approximate: several reader threads admit against a "
			+ "count each sees for itself, and *which* genomes get in depends on the order the threads read them, the more so as the "
			+ "contigs of one assembly are scattered rather than gathered. There is no value "
			+ "meaning \"no limit\"; the limit is switched off by leaving it at its default, and while it is off none of this is "
			+ "computed and the genome count stays at zero.")
	MAX_GENOMES_PER_TAXID("maxGenomesPerTaxid", new IntConfigParamInfo(1, Integer.MAX_VALUE, Integer.MAX_VALUE),
			GSGoalKey.DB),
	/** Rank at which the per-tax-id genome limit applies. */
	@MDDescription("The rank for which to consider the parameter `maxGenomesPerTaxid`. If `null`, then the limit is counted at the direct tax id under which a contig is stored. "
			+ "A lineage that has no ancestor of the given rank - and the taxonomy is full of them - is counted at the tax id under which the contig is stored, so that setting a rank never leaves part of the tree without a limit.")
	MAX_PER_TAXID_RANK("maxPerTaxidRank", new RankConfigParamInfo(null)),

	// DB info report
	/** Whether the DB info CSV carries the evolutionary distance columns. */
	@MDDescription("Whether the `dbinfo` and `ftdbinfo` CSV files carry the two columns `distance` and `distance portion`, "
			+ "the per-node evolutionary distance `EvoDistanceEstimator` derives from the distribution of stored *k*-mers. "
			+ "It is off by default because the estimate is not settled: it is reported here to be looked at, not to be relied on, "
			+ "and a column in a result file invites the second. Turning it off also spares the pass that computes it.")
	DB_INFO_WITH_DISTANCE("dbInfoWithDistance", new BooleanConfigParamInfo(false)),
	/** Whether downloaded fastq/fasta files are always assumed to be gzipped. */
	@MDDescription("If `true`, a fastq or fasta file which is downloaded via a URL is always assumed to be g-zipped. Otherwise, it will be considered g-zipped only if the" +
			" file part of the URL ends with `.gz` or `.gzip`.")
	ALWAYS_ASSUME_GZIP("alwaysAssumeGzip", new BooleanConfigParamInfo(true), GSGoalKey.FASTA_MAP, GSGoalKey.FASTQ_MAP),

	// Refseq data selection
	/** Whether the RefSeq is used as the basis for filling the database. */
	@MDDescription("Whether the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/) should be used as the basis for filling the database.")
	REF_SEQ_DB("refseq.filldb", new BooleanConfigParamInfo(true), false, GSGoalKey.FILL_DB),
	/** Whether to keep only the accession prefixes a genome assembly uses when filling the database. */
	@MDDescription("If `true`, then of the genomic accessions only those with the prefixes `AC_`, `NC_` and `NZ_` are considered "
			+ "when filling the database, which drops `NG_`, `NT_` and `NW_`. Otherwise all genomic accessions are considered. "
			+ "Note that this is not an assembly-level filter and does not select finished genomes: `NZ_` is RefSeq's prefix for "
			+ "every non-curated genomic sequence, whole-genome shotgun contigs of draft assemblies included, and those usually "
			+ "make up the bulk of a species' accessions. Restricting a database to finished genomes is done through "
			+ "`genbank.fastaQualities`. RNA and mRNA accessions pass this filter unchanged, so that setting it cannot empty a "
			+ "database of those, and it has no effect while `refseq.filldb=false`. "
			+ "See [RefSeq accession numbers and molecule types](https://www.ncbi.nlm.nih.gov/books/NBK21091/table/ch18.T.refseq_accession_numbers_and_mole/) for details.")
	ASSEMBLY_ACCESSIONS_ONLY("refseq.assemblyAccessionsOnly", new BooleanConfigParamInfo(false), GSGoalKey.FILL_DB),
	/** How finished an assembly must be for its sequences to enter the database. */
	@MDDescription("How finished an assembly must be for its sequences to enter the database. At `off` there is no "
			+ "restriction and every genomic accession of the release enters, drafts included. Otherwise a genomic "
			+ "accession is kept only where it belongs to an assembly of the required level, and everything belonging to a "
			+ "draft is dropped; either such setting implies `refseq.assemblyAccessionsOnly` and is strictly stronger than "
			+ "it, so the two need not be combined. "
			+ "The accession catalog names sequences and carries no assembly accession, so which sequences make up an "
			+ "assembly is read off NCBI's assembly report of that assembly, which the goal `assemblyreports` fetches once "
			+ "and keeps in the common RefSeq directory. Every sequence of an assembly is then filed under one key, so that a "
			+ "chromosome and its plasmids count as one genome against `maxGenomesPerTaxid` rather than as three. This costs "
			+ "the assembly summary and the reports being read and one pass over the catalog; a build that leaves this "
			+ "`off` pays none of it. An assembly whose report NCBI does not have counts as unknown, like a draft. "
			+ "At `complete` only complete assemblies are admitted. A complete assembly is gapless by definition, and the "
			+ "summary bears that out: in the release measured, not one of its 73,778 complete assemblies had a `genome_size` "
			+ "differing from its `genome_size_ungapped`, so such an assembly's sequence is the organism's genome entire. "
			+ "At `chromosome` chromosome-level assemblies are admitted as well, which are the levels "
			+ "`genbank.fastaQualities` admits by default. 8,433 of those are in the release and nine in ten of them carry "
			+ "declared gaps. How short they really are is about 1 per cent, measured by comparing them against the complete "
			+ "genomes of their own species, and that is small enough to admit them: they buy the 3,330 taxa that have a "
			+ "chromosome-level assembly and no complete one, 10.2 per cent on top of the 32,545 that have one. "
			+ "That 1 per cent was measured on bacteria and does not carry to an organism with a karyotype. `Chromosome' "
			+ "means some chromosomes were assembled, not necessarily all, so two such assemblies of related organisms may "
			+ "be missing different chromosomes and share far less than their sizes suggest -- and there is no expected "
			+ "count to check them against, protozoan karyotypes running from 2 to 36 and invertebrate ones from 1 to 100. "
			+ "Use this setting for bacteria and archaea, where a genome is one chromosome and its plasmids; prefer "
			+ "`complete` wherever the distances between the admitted genomes have to be right. "
			+ "The two size columns do not state that 1 per cent and should not be read as if they did. Their ratio counts "
			+ "only the gaps the assembler declared, whose median is 0.02 per cent against the 1.18 per cent implied by the "
			+ "same-species comparison, and for a third of these assemblies it overstates completeness by more than two "
			+ "points. The level is a dependable category; it is not a measurement of completeness. "
			+ "Scaffold and contig assemblies are admitted by neither setting: what they are missing is not represented at "
			+ "all, so nothing in the summary says how much of the organism they hold. "
			+ "RNA and mRNA accessions pass unchanged, so that setting this cannot empty a database of transcripts. "
			+ "`refOnly` keeps the genomic sequences of the assemblies NCBI marks as a reference genome and nothing else, "
			+ "drafts among them: a species without a marked assembly is left without genome. "
			+ "`completeOrRef` keeps both, the complete assemblies and the marked reference genomes at whatever level, "
			+ "so that a species without a complete assembly is still represented by its reference genome. "
			+ "This setting only filters. Which of the admitted genomes `maxGenomesPerTaxid` lets in first is decided "
			+ "by `refseq.preferReference` and `refseq.preferComplete`. The former values `preferRefFirst` and "
			+ "`prefRef` are refused: `preferRefFirst` is `off` with `refseq.preferReference=true`, and `prefRef` is, "
			+ "near enough, `complete` with `refseq.preferReference=true` and `maxGenomesPerTaxid=1`. "
			+ "It has no effect while `refseq.filldb=false`.")
	GENOMES_ONLY("refseq.genomesOnly", new GenomesOnlyConfigParamInfo(GenomesOnly.OFF), GSGoalKey.FILL_DB),
	/** Whether the per-taxon genome limit keeps a place for the taxon's reference genome. */
	@MDDescription("Whether `maxGenomesPerTaxid` keeps one of a taxon's places for the assembly NCBI marks as its reference "
			+ "genome, so that which genomes a limit lets in stops depending on the order the catalog lists them. Where a "
			+ "taxon has a marked assembly that `refseq.genomesOnly` admits, one place is held back until it arrives; the "
			+ "limit stays what it was and only the choice of which genomes fill it changes. A marked assembly is usually a "
			+ "draft, so it is recognised both through the assembly metadata, for a finished one, and through the WGS "
			+ "master's prefix, for a draft. A taxon whose marked assembly the release does not carry keeps one place "
			+ "empty, which is the price of holding the limit exactly. It only orders and filters nothing; it has an effect "
			+ "only while `maxGenomesPerTaxid` is set. With `refseq.preferComplete` the order is: the reference genome, "
			+ "then the complete genomes, then the rest.")
	PREFER_REFERENCE("refseq.preferReference", new BooleanConfigParamInfo(false), GSGoalKey.FILL_DB),
	/** Whether the per-taxon genome limit fills its places with complete genomes before the rest. */
	@MDDescription("Whether `maxGenomesPerTaxid` fills a taxon's places with its complete genomes before it admits any "
			+ "other genome that `refseq.genomesOnly` lets through - a draft, or a chromosome-level assembly. Without it "
			+ "the places go to the genomes in the order the catalog lists them, so a draft can take the place of a "
			+ "complete genome. With it, as many places as the taxon still has complete genomes to come are held back "
			+ "from the rest; the complete genomes are counted beforehand, as the assembly metadata recognises them. "
			+ "A taxon with more complete genomes than places gets nothing else. It only orders and filters nothing; it "
			+ "has an effect only while `maxGenomesPerTaxid` is set, and none where `refseq.genomesOnly=complete` admits "
			+ "complete genomes only anyway. With `refseq.preferReference` the order is: the reference genome, then the "
			+ "complete genomes, then the rest.")
	PREFER_COMPLETE("refseq.preferComplete", new BooleanConfigParamInfo(false), GSGoalKey.FILL_DB),
	/** Threshold below which Genbank is consulted for additional genomes. */
	@MDDescription("Determines whether Genestrip should try to lookup genomic fasta files from Genbank, "
			+ "if the number of RefSeq **contigs** for a requested tax id, its descendants included, is below the given limit. "
			+ "Contigs, not genomes: what is counted is the accessions the RefSeq catalog lists for the taxon, and a draft assembly "
			+ "contributes one per contig while a finished one contributes one per replicon, so a single draft genome can already "
			+ "carry a taxon past a limit of a hundred. Where the intent is *genomes*, set the limit high and let "
			+ "`genbank.maxPerTaxid` bound what comes back. "
			+ "E.g. `refseq.limitForGenbankAccess=1` would imply that Genbank is consulted if the RefSeq lists no contig at all for a requested tax id. "
			+ "The default `refseq.limitForGenbankAccess=0` essentially inactivates this feature. "
			+ "In addition, Genbank access is also influenced by the keys `genbank.fastaQualities`, `genbank.maxPerTaxid` and `genbank.referenceOnly` (see below). "
			+ "Note that `refseq.limitForGenbankAccess` is disregarded if `refseq.filldb=false`.")
	REQ_SEQ_LIMIT_FOR_GENBANK("refseq.limitForGenbankAccess", new IntConfigParamInfo(0, Integer.MAX_VALUE, 0),
			GSGoalKey.DB),
	/** Rank at which the Genbank access limit is checked. */
	@MDDescription("The rank for which to check the limit `refseq.limitForGenbankAccess`. If `null`, then the limit applies to all requested tax ids and its descendants.")
	REQ_SEQ_LIMIT_FOR_GENBANK_RANK("refseq.limitForGenbankRank", new RankConfigParamInfo(Rank.SPECIES), GSGoalKey.DB),
	/** RefSeq status values that restrict the considered genomic accessions. */
	@MDDescription("The refseq status values restrict the considered genomic accessions with respect to the given values. By default all values are allowed / included.")
	RES_SEQ_STATUS("refseq.status", new RefSeqStatusConfigInfo(Arrays.asList(RefSeqStatus.values())), GSGoalKey.DB),
	/** Whether extracted fasta files are gzipped. */
	@MDDescription("Whether to create gzipped extracted fasta files in goal `extractrefseqfasta`.")
	EXTRACT_REFSEQ_GZIP("refseq.extract.gzip", new BooleanConfigParamInfo(false)),
	/** Whether fastq output of the filter and match goals is gzipped. */
	@MDDescription("Gzip fastq output from goals `filter` and `match`.")
	GZIP_FASTQ_OUTPUT("gzipFastqOutput", new BooleanConfigParamInfo(true), GSGoalKey.FILTER, GSGoalKey.MATCH, GSGoalKey.FASTA2FASTQ, GSGoalKey.DB2FASTQ),

	// Genbank data selection
	/** Maximum number of Genbank fasta files used per tax id. */
	@MDDescription("Determines the maximum number of fasta files used from Genbank per requested tax id. "
			+ "If this value equals -1 then all fasta files will be used. "
			+ "Otherwise, if more files qualify than `genbank.maxPerTaxid`, the ones kept are chosen by `genbank.preferReference` "
			+ "and `genbank.preferComplete`.")
	MAX_FROM_GENBANK("genbank.maxPerTaxid", new IntConfigParamInfo(-1, Integer.MAX_VALUE, 1), GSGoalKey.DB),
	/** Allowed quality levels of Genbank fasta files. */
	@MDDescription("Determines the allowed quality levels of fasta files from Genbank. "
			+ "The values must be comma-separated. If a corresponding value is included in the list, "
			+ "then a fasta file for a requested tax id on that quality level will be included, "
			+ "otherwise not (while also respecting the conditions exerted via the keys `refseq.limitForGenbankAccess` and `genbank.maxPerTaxid`). "
			+ "The quality levels are based on Genbank's [Assembly Summary File](https://ftp.ncbi.nlm.nih.gov/genomes/genbank/assembly_summary_genbank.txt) (columns `version_status` and `assembly_level`). "
			+ "If the list is empty then no fasta files from Genbank will qualify. "
			+ "This key only filters; which of the qualifying files `genbank.maxPerTaxid` keeps is decided by "
			+ "`genbank.preferReference` and `genbank.preferComplete`.")
	FASTA_QUALITIES("genbank.fastaQualities", new FastaQualitiesConfigInfo(Arrays.asList(AssemblyQuality.COMPLETE_LATEST, AssemblyQuality.CHROMOSOME_LATEST)), GSGoalKey.DB),
	/** Whether only reference genomes are accepted. */
	@MDDescription("Whether only reference genomes are accepted or not. (Reference Genomes must be fetched from GenBank.)")
	REF_GEN_ONLY("genbank.referenceOnly", new BooleanConfigParamInfo(false), false, GSGoalKey.DB),
	/** Whether the Genbank limit keeps the reference genome first. */
	@MDDescription("Whether `genbank.maxPerTaxid` keeps a tax id's reference genome before any other qualifying file. "
			+ "It only orders and filters nothing; it has an effect only where more files qualify than the limit admits. "
			+ "With `genbank.preferComplete` the order is: the reference genome, then the files by quality level.")
	GENBANK_PREFER_REFERENCE("genbank.preferReference", new BooleanConfigParamInfo(false), GSGoalKey.DB),
	/** Whether the Genbank limit keeps the files of better quality level first. */
	@MDDescription("Whether `genbank.maxPerTaxid` keeps the qualifying files of better quality level first: complete before "
			+ "chromosome before scaffold before contig, and the latest version of a level before an older one. Without it "
			+ "the files are kept in the order of Genbank's assembly summary. Unlike `refseq.preferComplete` it orders by every "
			+ "level, since the summary states each file's level. It only orders and filters nothing; it has an effect only "
			+ "where more files qualify than the limit admits.")
	GENBANK_PREFER_COMPLETE("genbank.preferComplete", new BooleanConfigParamInfo(true), GSGoalKey.DB),

	// Database generation
	/** Maximum dust value above which low-complexity k-mers are dropped. */
	@MDDescription("When generating a database via the goal `db`, any low-complexity *k*-mer with too many "
			+ "repetitive sequences of base pairs may be omitted for storing. To do so, Genestrip employs a simple "
			+ "[genetic dust-filter](https://pubmed.ncbi.nlm.nih.gov/16796549/) for *k*-mers: "
			+ "It assigns a dust value *d* to each *k*-mer, and if *d* >  `maxDust`, then the *k*-mer will not be stored. "
			+ "Let *k(i)* be length of a *k*-mer's *i*-th substring s<sub>i</sub> of maximum length such that *s<sub>i</sub>(j) = s<sub>i</sub>(j-1)* holds for all bases in *s*. "
			+ "Given a *k*-mer with *n* such non-overlapping substrings and their lengths *k(1), ..., k(n)*, "
			+ "then *d = fib(k(1)) + ... + fib(k(n))*, where *fib(k(i))* is the Fibonacci number of *k(i)*. "
			+ "(The Fibonachi numbers are *fib(1) = 0*, *fib(2) = 1*, *fib(n) = fib(n-1) + fib(n-2)*.) "
			+ "E.g., for the *8*-mer `TTTCGCGA`, we have *n = 3* with *k(1) = 3* for `TTT`, *k(2) = 4* for `CGCG` and *k(3) = 1* for `A` which gives *d = fib(3) + fib(4) + fib(1) = 1 + 2 + 0 = 3*. "
			+ "For practical concerns `maxDust = 500` may be suitable. In this case, if *31*-mers were uniformly, randomly generated, "
			+ "then less than 0.00002 % of them would be dropped. If `maxDust = -1`, then dust-filtering is inactive.")
	MAX_DUST("maxDust", new IntConfigParamInfo(-1, Integer.MAX_VALUE, -1), GSGoalKey.DB),
	/** The fasta files of adapters whose k-mers a database leaves out. */
	@MDDescription("Fasta files of adapters, separated by `,`, whose *k*-mers are left out of the database, as dusty ones are, "
			+ "whatever genome also carries them. A read with an adapter in it then does not count for the taxon of a genome "
			+ "contaminated with that adapter; at matching, such a *k*-mer is not found, like any other missing one. "
			+ "A file is looked up as a path, then in the project's and then in the common fasta directory. "
			+ "Two files the goal `adapterfasta` provides itself in the common fasta directory: `" + AdapterFastaGoal.UNIVEC_FILE_NAME
			+ "`, the adapters and primers of NCBI's UniVec_Core, and `" + AdapterFastaGoal.PORECHOP_FILE_NAME
			+ "`, the adapters and barcodes of Oxford Nanopore's kits, taken from the tool Porechop and shipped with Genestrip. "
			+ "Further adapter files may be named in `additional.txt`, with `" + AdditionalFastasGoal.ADAPTER_KEY
			+ "` in place of the tax id. "
			+ "If the value is empty and `additional.txt` names none, no *k*-mer is left out as an adapter's.")
	ADAPTER_FASTAS("adapterFastas", new ListConfigParamInfo<String>(
			Arrays.asList(AdapterFastaGoal.UNIVEC_FILE_NAME, AdapterFastaGoal.PORECHOP_FILE_NAME)) {
		@Override
		protected List<String> fromString(String s) {
			List<String> res = new ArrayList<>();
			if (s != null && !s.isEmpty()) {
				for (String t : s.split(",")) {
					t = t.trim();
					if (!t.isEmpty()) {
						res.add(t);
					}
				}
			}
			return res;
		}

		@Override
		public String getTypeDescriptor() {
			return "list of Strings";
		}
	}, GSGoalKey.DB),
	/** Names of adapter entries whose k-mers are not left out after all. */
	@MDDescription("Names of entries of the adapter files, separated by `,`, that are not treated as adapters, so that a single adapter "
			+ "can be switched off without editing its file. An entry's name is the first word of its fasta header; for UniVec's "
			+ "headers such as `gnl|uv|NGB00007.1:1-45` the accession `NGB00007.1` names it too. A name that no adapter file has "
			+ "is reported with a warning. An example is `Rapid_adapter`, the Porechop entry that is a piece of the end of phage Mu "
			+ "and therefore also occurs in the genome of that phage.")
	ADAPTER_EXCLUDES("adapterExcludes", new ListConfigParamInfo<String>(Collections.emptyList()) {
		@Override
		protected List<String> fromString(String s) {
			List<String> res = new ArrayList<>();
			if (s != null && !s.isEmpty()) {
				for (String t : s.split(",")) {
					t = t.trim();
					if (!t.isEmpty()) {
						res.add(t);
					}
				}
			}
			return res;
		}

		@Override
		public String getTypeDescriptor() {
			return "list of Strings";
		}
	}, GSGoalKey.DB),
	/** False positive probability of the temporary Bloom filter used by the tempindex goal. */
	TEMP_BLOOM_FILTER_FPP("tempBloomFilterFpp", new DoubleConfigParamInfo(0, 1, 0.001d, true), true, GSGoalKey.TEMPINDEX),
	/** Which of the two k-mer counts the temporary Bloom filter is sized from. */
	@MDDescription("Which of the two counts reported by `fillsize` the temporary Bloom filter of `tempindex` is "
			+ "sized from. The difference between them is the duplication factor of the reference data, and it can "
			+ "be enormous: a database of many near-identical genomes of one species reaches a factor of 256, where "
			+ "sizing from the count with duplicates asks for a filter of 25 GB in place of 100 MB. `distinct` uses "
			+ "the HyperLogLog estimate, `upperBound` the exact count, and `auto` uses the estimate but reads "
			+ "the sequences a second time with the exact count should the estimate turn out to have fallen short.")
	BLOOM_FILTER_SIZING("bloomFilterSizing", new BloomFilterSizingConfigParamInfo(BloomFilterSizing.AUTO), GSGoalKey.TEMPINDEX),
	/** Scaling factor applied to the estimated k-mer count when sizing the store. */
	@MDDescription("A scaling factor applied to the pre-computed *k*-mer count estimate (from the goal `fillsize`) to determine the allocated size of the *k*-mer store before filling it. "
			+ "A value greater than `1.0` reserves more space than the estimate; a value less than `1.0` reserves less. "
			+ "The default `1.0` uses the estimate as-is. Adjusting this value can be useful if the estimate from `fillsize` is slightly off.")
	// Exclusive lower bound: a factor of 0 would size the store to 0 -> a silently empty DB.
	DB_RESIZING_FACTOR("dbResizingFactor", new DoubleConfigParamInfo(0, Double.MAX_VALUE, 1.001, true), GSGoalKey.DB),
	/** False positive probability of the filtering database's Bloom filter. */
	@MDDescription("False positive probability (FPP) of the Bloom filter embedded in the filtering database (used by the goal `filter`). "
			+ "A lower value reduces false positives during filtering at the cost of a larger filter.")
	INDEX_BLOOM_FILTER_FPP("indexBloomFilterFpp", new DoubleConfigParamInfo(0, 1, GSConfigKey.INDEX_BLOOM_FILTER_FPP_DEFAULT, true), true, GSGoalKey.FILL_DB),
	/** False positive probability of the temporary Bloom filter used during the fill phase. */
	@MDDescription("False positive probability (FPP) of the temporary Bloom filter used inside the *k*-mer store during the database fill phase. "
			+ "This filter is discarded after sorting and replaced by the one governed by `optBloomFilterFpp`.")
	FILL_BLOOM_FILTER_FPP("fillBloomFilterFpp", new DoubleConfigParamInfo(0, 1, GSConfigKey.FILL_BLOOM_FILTER_FPP_DEFAULT, true), true, GSGoalKey.FILL_DB),
	/** False positive probability of the final matching database's Bloom filter. */
	@MDDescription("False positive probability (FPP) of the Bloom filter embedded in the final matching database after the *k*-mer store has been sorted and optimized. "
			+ "This is the filter used during matching when `useBloomFilterForMatch=true`.")
	OPT_BLOOM_FILTER_FPP("optBloomFilterFpp", new DoubleConfigParamInfo(0, 1, BlockedBloomFilter.DEFAULT_FPP, true), true, GSGoalKey.FILL_DB),
	/** Number of low k-mer bits used as the radix index of the RadixKMerStore. */
	@MDDescription("Number of low *k*-mer bits used as the radix index of the `RadixKMerStore`, which every database uses. "
			+ "The store has `2^radixStoreBits` buckets; more bits give smaller, more cache-friendly buckets at the cost of a larger radix table. "
			+ "It also raises the store's value capacity (`MAX_VALUES`, the number of distinct values it can hold): each *k*-mer entry reserves `62 - radixStoreBits` low bits for the remaining *k*-mer bits (sized for the worst-case `k=31`), one high bit marks a *k*-mer as matched while a sample is classified, and the bits in between (capped at 30) hold the value index, so a wider radix leaves more bits for values. "
			+ "Because the value capacity grows with `radixStoreBits`, so does the memory of the store's value-index array; this scales with the larger databases that warrant a wider radix.")
	RADIX_STORE_BITS("radixStoreBits", new IntConfigParamInfo(RadixKMerStore.MIN_RADIX_BITS, 24, RadixKMerStore.DEFAULT_RADIX_BITS), false, GSGoalKey.TEMPINDEX, GSGoalKey.FILL_DB),
	/** Whether to fill the database into the binary-search {@code KMerSortedArray} instead of the {@code RadixKMerStore}. */
	@MDDescription("Whether `dbinfo` and every goal built on it store the database in `KMerSortedArray` instead of the default `RadixKMerStore`. "
			+ "`KMerSortedArray` keeps its *k*-mers in one sorted array and looks them up by binary search, which is what Genestrip used before the radix store; "
			+ "it exists so that the two lookup paths can be measured against each other on the same database. "
			+ "It also holds fewer distinct values (65,535 against the radix store's `2^radixStoreBits`) and marks visited *k*-mers in a bit vector of its own, "
			+ "so a database of more taxa than that cannot be filled with it. A database carries the store it was filled with, so this affects generation, not classification.")
	SORTED_ARRAY_STORE("sortedArrayStore", new BooleanConfigParamInfo(false), false, GSGoalKey.FILL_DB),
	/** Whether to XOR-combine the Bloom filter hash functions. */
	XOR_BLOOM_HASH("xorBloomHash", new BooleanConfigParamInfo(true)),
	/** Line length in bytes for generated fasta files. */
	FASTA_LINE_SIZE_BYTES("fastaLineSizeBytes", new IntConfigParamInfo(4096, 65536, 4096), true, GSGoalKey.DB),
	/** Which contigs of the RefSeq release the least-common-ancestor update of {@code updatedb} takes into account. */
	@MDDescription("Which contigs **of the RefSeq release** the least common ancestor update takes into account. "
			+ "It restricts the release and nothing else: the fasta files a project supplies itself - the entries of "
			+ "its `additional.txt` and the genomes downloaded from Genbank - always take part in the update, "
			+ "whatever this is set to. "
			+ "`all` uses every contig of the release, which is what the update exists for: a *k*-mer that a genome "
			+ "of some other taxon also carries is raised to the common ancestor of both and thus stops being "
			+ "claimed for the requested taxon. `ownTaxaOnly` uses only the release's contigs of the tax ids "
			+ "selected for the database - that is more than what the database holds but far less than the entire "
			+ "release, and it leaves *k*-mers of other taxa claimed. `otherTaxaOnly` is the complement: every "
			+ "contig of the release *except* those of the selected tax ids. "
			+ "It exists for databases that already hold the genomes of the requested taxon under their own "
			+ "identity, e.g. one fasta file per assembly. There the release presents the very same genome a second "
			+ "time under a different identity, and the update would raise a genome's *k*-mers with its own copy - "
			+ "`LCA(FILE(A), DATA(t)) = DATA(t)` - which leaves nothing below the data node. Skipping those contigs "
			+ "keeps what the update is for and drops what it would destroy, while the project's own fastas still "
			+ "settle a *k*-mer that several of them share on the common ancestor of those. It is only correct if "
			+ "the database holds the genomes of the selected tax ids *completely*: a *k*-mer of a genome that is in "
			+ "the release but not in the database keeps a specificity it has not got."
			+ " `allButExcluded` is `all` minus the contigs of the tax ids that `taxids.txt` excluded with a leading `-`: "
			+ "those genomes then neither enter the database nor raise anything in it. It has the same caveat as `ownTaxaOnly`, in the small: "
			+ "a *k*-mer that only an excluded genome carries besides the requested taxon stays claimed for that taxon.")
	UPDATE_SCOPE("refseq.updateScope", new UpdateScopeConfigParamInfo(UpdateScope.ALL), false, GSGoalKey.UPDATE_DB),
	/** Whether to keep only the accession prefixes a genome assembly uses when updating the database. */
	@MDDescription("The same restriction as `refseq.assemblyAccessionsOnly`, applied to the update phase instead of the fill: "
			+ "if `true`, then of the genomic accessions only those with the prefixes `AC_`, `NC_` and `NZ_` are considered, "
			+ "which drops `NG_`, `NT_` and `NW_`. Otherwise all genomic accessions are considered. Note that this is not an "
			+ "assembly-level filter and does not select finished genomes; see `refseq.assemblyAccessionsOnly`. "
			+ "See [RefSeq accession numbers and molecule types](https://www.ncbi.nlm.nih.gov/books/NBK21091/table/ch18.T.refseq_accession_numbers_and_mole/) for details.")
	UPDATE_WITH_ASSEMBLY_ACCESSIONS_ONLY("refseq.updateWithAssemblyAccessionsOnly", new BooleanConfigParamInfo(false), GSGoalKey.UPDATE_DB),
	/** Whether to delete the temporary database after saving the final one. */
	@MDDescription("Whether to delete the temporary database after the final database has been saved or not.")
	REMOVE_TEMP_DB("removeTempDB", new BooleanConfigParamInfo(true), false, GSGoalKey.DB),
	/** Store only one k-mer in kMerSampling, selected by the k-mer itself. */
	@MDDescription("Stores one *k*-mer in `kMerSampling`. E.g. if `kMerSampling=2` then about every second *k*-mer of a "
			+ "genome is considered for entry into the database. Which ones those are follows from the *k*-mer "
			+ "itself and not from its position in the genome, so a *k*-mer is kept in every genome it occurs in "
			+ "or in none of them. That is what keeps the tax id of a stored *k*-mer right: it is the lowest "
			+ "common ancestor of the taxa of every contig the *k*-mer was met in, and a *k*-mer kept in one "
			+ "genome but passed over in another would come out looking more specific than it is, so that reads "
			+ "of the taxon whose occurrence was missed would be attributed to the other one.")
	KMER_SAMPLING("kMerSampling", new IntConfigParamInfo(1, Integer.MAX_VALUE, 1), GSGoalKey.DB),
	/** Whether to add artificial DATA-rank nodes as intermediate children of tax ids. */
	@MDDescription("Whether to add artificial nodes of rank `DATA` in the taxonomy tree as intermediate children of tax id nodes when filling the database. "
			+ "K-mers are then assigned to these intermediate DATA nodes rather than directly to the tax id, enabling finer-grained attribution within a taxon. "
			+ "Analogous to `idNodes` and `fileNodes`. BEWARE: Every node that receives *k*-mers takes one of the *k*-mer store's values, and their number is capped: at `2^(radixStoreBits + 1)` in the default `RadixKMerStore` (262,144 at the default `radixStoreBits=17`) and at 65,535 with `sortedArrayStore`. A database build that needs more values fails.")
	DATA_NODES("dataNodes", new BooleanConfigParamInfo(false), false, GSGoalKey.DB),
	/** Whether to add artificial tax nodes for ids from fasta info lines. */
	@MDDescription("Whether to add artificial nodes in the tax tree to represent ids after '>' from fasta info lines for *k*-mers. BEWARE: Every node that receives *k*-mers takes one of the *k*-mer store's values, and their number is capped: at `2^(radixStoreBits + 1)` in the default `RadixKMerStore` (262,144 at the default `radixStoreBits=17`) and at 65,535 with `sortedArrayStore`. A database build that needs more values fails.")
	ID_NODES("idNodes", new BooleanConfigParamInfo(false), false, GSGoalKey.DB),
	/** Whether to add artificial tax nodes representing fasta files. */
	@MDDescription("Whether to add artificial nodes in the tax tree to represent fasta files for *k*-mers.")
	FILE_NODES("fileNodes", new BooleanConfigParamInfo(false), false, GSGoalKey.DB),
	/** Whether to add artificial tax nodes representing single genomes. */
	@MDDescription("Whether to add artificial nodes of rank `GENOME` in the taxonomy tree, one per genome, "
			+ "so that the *k*-mers of a genome are attributed to a node of its own. The genome a contig "
			+ "belongs to is read from its accession by the same rule `maxGenomesPerTaxid` counts genomes "
			+ "with: a WGS accession carries a letter prefix naming its sequencing project, so every contig "
			+ "of one draft assembly shares it, while a finished replicon stands for itself. "
			+ "WHY: `fileNodes` gives one node per fasta *file*, which is one node per genome only where the "
			+ "genomes arrive one to a file -- assemblies fetched from Genbank, or fastas supplied with the "
			+ "project. Against the RefSeq release archives, each holding many genomes of many taxa, it puts "
			+ "every genome of a taxon that shares an archive on one node. This key does not depend on how "
			+ "the fastas were obtained. Eukaryotic chromosomes and scaffolds share no prefix, so in the release "
			+ "files of `fungi`, `invertebrate`, `plant`, `protozoa` and `vertebrate_*` all sequences of one "
			+ "taxon are taken for one genome, named by its tax id, and the build says so in a warning: RefSeq "
			+ "carries one assembly per eukaryotic taxon. In those of `complete` the same holds for the "
			+ "eukaryotic taxa, which the accession catalog names. "
			+ "BEWARE: Every node that receives *k*-mers takes one of the *k*-mer store's values, and their number is capped: at `2^(radixStoreBits + 1)` in the default `RadixKMerStore` (262,144 at the default `radixStoreBits=17`) and at 65,535 with `sortedArrayStore`. A database build that needs more values fails.")
	GENOME_NODES("genomeNodes", new BooleanConfigParamInfo(false), false, GSGoalKey.DB),
	/** Whether lowercase bases are accepted for k-mers. */
	@MDDescription("Whether to accept lowercase bases for *k*-mers.")
	ENABLE_LOWERCASE_BASES("lowerCaseBases", new BooleanConfigParamInfo(true), false, GSGoalKey.DB),

	// K-mer rank statistics
	/**
	 * Tax id restricting the k-mer rank statistics CSV to species below that node. If empty (the
	 * default), all species of the database are considered. Internal.
	 */
	KMER_RANK_STATS_TAXID("kmerRankStatsTaxid", new StringConfigParamInfo(""), true, GSGoalKey.KMER_RANK_STATS_CSV),

	// SVG Database content
	/** Font name for texts in the generated tree. */
	@MDDescription("The font name for the texts in the generated tree.")
	SVG_FONT("svgFont", new StringConfigParamInfo("SansSerif"), false, GSGoalKey.SVG_TAX_TREE),
	/** Font size for texts in the generated tree. */
	@MDDescription("The font size for the texts in the generated tree.")
	SVG_FONT_SIZE("svgFontSize", new IntConfigParamInfo(1, 100, 18), false, GSGoalKey.SVG_TAX_TREE),
	/** Line-height factor for text in the generated tree. */
	@MDDescription("How much a line of text in the tree is de- or increased with regard to the normally required line height.")
	SVG_LINE_HEIGHT_FACTOR("svgLineHeightFactor", new DoubleConfigParamInfo(0.5, 10, 1), false, GSGoalKey.SVG_TAX_TREE),
	/** Indentation factor for child nodes in the tree. */
	@MDDescription("Factor for standard indentation of child nodes in tree.")
	SVG_INDENTATION_FACTOR("svgIndentFactor", new DoubleConfigParamInfo(0, 10, 0.75), false, GSGoalKey.SVG_TAX_TREE),
	/** Gap between a node's connector line and its text, relative to font size. */
	@MDDescription("Gap between horizontal line for child node and node text as a ratio of the font size.")
	SVG_TEXT_GAP_FACTOR("svgTextGapFactor", new DoubleConfigParamInfo(0, 1, 0.25), false, GSGoalKey.SVG_TAX_TREE),
	/** Additional indentation factor of a node, by the quantity {@code svgNodeIndentBasis} names. */
	@MDDescription("Factor for additional indentation of a node by the quantity `svgNodeIndentBasis` names. The base value "
			+ "is normalized to [0,1]: for `kmers` 1 corresponds to the maximum *k*-mers per taxid as stored in the database, "
			+ "for `distance` it is the node's distance portion. `0` adds no indentation.")
	SVG_NODE_INDENT_FACTOR("svgNodeIndentFactor", new DoubleConfigParamInfo(0, Double.MAX_VALUE, 0),false, GSGoalKey.SVG_TAX_TREE),
	/** What the additional indentation of a node reflects. */
	@MDDescription("What the additional indentation `svgNodeIndentFactor` reflects: `kmers`, the node's stored *k*-mers, or "
			+ "`distance`, its evolutionary distance *d*.")
	SVG_NODE_INDENT_BASIS("svgNodeIndentBasis", new SVGIndentBasisConfigParamInfo(SVGIndentBasis.KMERS), false, GSGoalKey.SVG_TAX_TREE),
	/** Rank at or above which distance-based indentation is suppressed in favor of the standard indent. */
	@MDDescription("Only relevant if `svgNodeIndentBasis=distance`: The taxonomic rank up to which (inclusively) high-level "
			+ "nodes are only indented by the minimal standard indentation instead of by their distance portion. Nodes "
			+ "strictly below this rank keep the distance-based indentation. For example, setting this to `domain` indents "
			+ "all nodes at rank `domain` and above by the standard indentation only. If unset, all nodes are indented by "
			+ "their distance portion.")
	SVG_DISTANCE_INDENT_BELOW_RANK("svgDistanceIndentBelowRank", new RankConfigParamInfo(null), false, GSGoalKey.SVG_TAX_TREE),
	/** Whether requested tax ids are shown in bold. */
	@MDDescription("Whether to use bold text for tax ids requested via the project file `taxids.txt`.")
	SVG_REQ_NODES("svgReqNodesBold", new BooleanConfigParamInfo(true), false, GSGoalKey.SVG_TAX_TREE),
	/** Whether the rank is shown in the node text. */
	@MDDescription("Whether to add the rank in the node text.")
	SVG_SHOW_RANK("svgShowRank", new BooleanConfigParamInfo(false), false, GSGoalKey.SVG_TAX_TREE),
	/** Distance threshold above which a dashed line indicates unreliable measurement. */
	@MDDescription("Indicates a too large distance for reliable measuring via a dashed horizontal line")
	SVG_TOO_LARGE_DISTANCE("svgTooLargeDistance", new DoubleConfigParamInfo(0, 1, 1), false, GSGoalKey.SVG_TAX_TREE),
	/** Whether the longest-distance path branch is marked in red. */
	@MDDescription("Marks the branch of the longest distance path from a node, as used to compute distance-based indentation in red.")
	SVG_MARK_LONGEST_PATH("svgMarkLongestPath", new BooleanConfigParamInfo(false), false, GSGoalKey.SVG_TAX_TREE),
	/** Whether the distance value is printed after a node's name. */
	@MDDescription("Whether to print the distance value behind a node's name.")
	SVG_SHOW_DISTANCE("svgShowDistance", new BooleanConfigParamInfo(false), false, GSGoalKey.SVG_TAX_TREE),
	/** Whether the distance portion value is printed after a node's name. */
	@MDDescription("Whether to print the distance portion value behind a node's name.")
	SVG_SHOW_DISTANCE_PORTION("svgShowDistancePortion", new BooleanConfigParamInfo(false), false, GSGoalKey.SVG_TAX_TREE),


	// Match
	/** Number of reads per file between matching-progress log messages. */
	@MDDescription("Affects the log level `trace`: Defines after how many reads per fastq file, information on the matching progress is logged. If less than 1, then no progress information is logged.")
	LOG_PROGRESS_UPDATE_CYCLE("logProgressUpdateCycle", new LongConfigParamInfo(0, Long.MAX_VALUE, 1000000), GSGoalKey.MATCH, GSGoalKey.MATCHLR, GSGoalKey.FILTER),
	/** Whether the match goal also writes filtered fastq files. */
	@MDDescription("If `true`, then the goal `match` writes filtered fastq files in the same way that the goal `filter` does.")
	WRITE_FILTERED_FASTQ("writeFilteredFastq", new BooleanConfigParamInfo(false), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Whether matchers keep their own unique-k-mer bits so several can share one database. */
	@MDDescription("If `true`, a matching run counts the distinct matched *k*-mers in a bit vector of its own instead of marking them inside the database. "
			+ "That leaves the database untouched, so several matching runs can work on one loaded database at the same time - which is the point of the setting. "
			+ "It costs one bit per stored *k*-mer per run (a database of 400 million *k*-mers needs about 48 MB) and one extra memory access per matched *k*-mer, so leave it off unless runs really do share a database.")
	PARALLEL_DB_MATCHING("parallelDbMatching", new BooleanConfigParamInfo(false), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** The number of bits per stored k-mer a matching run counts its hits with. */
	@MDDescription("The number of bits per stored *k*-mer that a matching run counts its hits with, `1` or `2`. "
			+ "With `1`, a *k*-mer is only marked as hit, as before, and `shared fraction` is estimated from `kmers` and `unique kmers`. "
			+ "With `2`, a counter per *k*-mer stops at three. It yields the columns `kmers hit once` and `kmers hit twice` and Chao's estimate of `shared fraction`, "
			+ "which is not thrown off by *k*-mers hit very often, such as those of multi-copy plasmids. "
			+ "The second bit is taken from the database entry where the database holds at most half the values its layout allows (131,072 at `radixStoreBits=17`). "
			+ "A database with more values, and a run with `parallelDbMatching=true`, count in a vector of their own at two bits per stored *k*-mer. "
			+ "See [SharedFraction.md](SharedFraction.md).")
	KMER_HIT_COUNTER_BITS("kmerHitCounterBits", new IntConfigParamInfo(1, 2, 1), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** The confidence level of the shared-fraction and evolutionary-distance intervals. */
	@MDDescription("The confidence level of the intervals from `shared fraction low` to `shared fraction high` and from `evo distance low` to `evo distance high`. "
			+ "See [SharedFraction.md](SharedFraction.md).")
	SHARED_FRACTION_CONFIDENCE("sharedFractionConfidence", new DoubleConfigParamInfo(0, 1, 0.95, true), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Whether Kraken-style {@code .out} output files are written. */
	@MDDescription("If `true`, Genestrip will write output files with suffix `.out` in the [Kraken output format](https://ccb.jhu.edu/software/kraken/MANUAL.html#output-format) "
			+ "under `<base dir>/projects/<project_name>/krakenout` covering all reads with at least one matching *k*-mer.")
	WRITE_KRAKEN_STYLE_OUT("writeKrakenStyleOut", new BooleanConfigParamInfo(false), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Whether all reads, not only classified ones, are written to Kraken-style output. */
	@MDDescription("If `false`, Genestrip will write only classified reads to kraken style output files.")
	WRITE_ALL("writeAll", new BooleanConfigParamInfo(true), GSGoalKey.MATCH),
	/** Whether a Bloom filter is used during matching. */
	@MDDescription("If `true` a bloom filter will be loaded and used during fastq file analysis (i.e. matching). "
			+ "Using the bloom filter tends to shorten matching time, if the most part of the reads cannot be classified because they contain *no* *k*-mers from the database. "
			+ "Otherwise, using the bloom filter might increase matching time by up to 30%. It also requires more main memory.")
	USE_BLOOM_FILTER_FOR_MATCH("useBloomFilterForMatch", new BooleanConfigParamInfo(true), GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Maximum count of a read's k-mers absent from the database for it to be classified. */
	@MDDescription("The absolute or relative maximum number of *k*-mers that do not need to be in the database for a read to be classified (read error count). "
			+ "If the number is above `maxReadTaxErrorCount`, then the read will not be classified. "
			+ "Otherwise the read will be classified in the same way as [done by Kraken](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-3-r46/figures/1). "
			+ "If `maxReadTaxErrorCount` is >= 1, then it is interpreted as an absolute number of *k*-mers. "
			+ "If >= 0 and < 1, it is interpreted as the ratio between the *k*-mers not in the database and all *k*-mers of the read. "
			+ "If `maxReadTaxErrorCount` < 0, then the read error count is disregarded, which means that even a single matching *k*-mer will lead to the read's classification.")
	MAX_READ_TAX_ERROR_COUNT("maxReadTaxErrorCount", new DoubleConfigParamInfo(-1, Double.MAX_VALUE, -1),
			GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Maximum count of a read's k-mers inconsistent with its class for it to be classified. */
	@MDDescription("The absolute or relative maximum number of *k*-mers that do not need to be consistent with a read's destined class for the read to be classified (read class error count). "
			+ "If the number is above `maxReadClassErrorCount`, then the read will not be classified. "
			+ "Otherwise the read will be classified in the same way as [done by Kraken](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-3-r46/figures/1). "
			+ "If `maxReadClassErrorCount` is >= 1, then it is interpreted as an absolute number of *k*-mers. "
			+ "If >= 0 and < 1, it is interpreted as the ratio between the inconsistent *k*-mers and all *k*-mers of the read. "
			+ "If `maxReadClassErrorCount` < 0, then the read error count is disregarded, which means that even a single matching *k*-mer will lead to the read's classification.")
	MAX_READ_CLASS_ERROR_COUNT("maxReadClassErrorCount", new DoubleConfigParamInfo(-1, Double.MAX_VALUE, -1),
			GSGoalKey.MATCH, GSGoalKey.MATCHLR),
	/** Minimum total of k-mers under a taxon required to classify a read to it. */
	@MDDescription("Can be set to adjust the minimal total of *k*-mers under taxon *t* required for a read to be classified to *t*. I.e., given a read *r* and taxon *t1* on the genus rank with two *k*-mers from *r* and taxon *t2* subordinate to *t1* on the species rank with one *k*-mer from *r*. Furthermore, *r* shall have no other *k*-mers matching any taxons. Then, if `minKMersForClass = 2`, *r* would not be classified to *t1* but to *t2* instead since the single *k*-mer under *t1* is below the threshold but the total of three *k*-mers under *t2* suffice.")
	MIN_KMERS_FOR_CLASS("minKMersForClass", new IntConfigParamInfo(1, Integer.MAX_VALUE, 1)),
	/** Size of the work queue between reader and consumer threads. */
	THREAD_QUEUE_SIZE("threadQueueSize", new IntConfigParamInfo(1, 10000, 1000), true),
	/** Initial read buffer size in bytes. */
	INITIAL_READ_SIZE_BYTES("initialReadSizeBytes", new IntConfigParamInfo(256, 65536, 4096), true),
	/** Maximum number of classification paths tracked per read. */
	MAX_CLASSIFICATION_PATHS("maxClassificationPaths", new IntConfigParamInfo(1, 128, 10), true),

	// Filter
	/** Whether the filter goal also writes a fastq file of dumped (unmatched) reads. */
	@MDDescription("If `true`, then `filter` will also generate a fastq file `dumped_...` with all reads not written to the corresponding filtered fastq file.")
	WRITE_DUMPED_FASTQ("writeDumpedFastq", new BooleanConfigParamInfo(false), GSGoalKey.FILTER),
	/** Minimum number or share of a read's k-mers in the Bloom index for it to pass the filter. */
	@MDDescription("The minimum absolute or relative number of a read's *k*-mers to be found in the bloom index such that the "
			+ "read is added to the filtered fastq file. If `minPosCountFilter` is >= 1, it is interpreted as an absolute "
			+ "number of *k*-mers, rounded up. If it is >= 0 and < 1, it is interpreted as the ratio between the *k*-mers "
			+ "found and all *k*-mers of the read. This is the convention of `maxReadTaxErrorCount` and "
			+ "`maxReadClassErrorCount`. It replaces the former pair `minPosCountFilter=0` with `posRatioFilter`.")
	MIN_POS_COUNT_FILTER("minPosCountFilter", new DoubleConfigParamInfo(0, 1024, 1), GSGoalKey.FILTER),
	/** Whether base-pair probabilities are processed and written. */
	@MDDescription("Whether to process bp probabilities and potentially write them to filtered fastq files. (Takes slightly more memory if `true`.)")
	WITH_PROBS("withProbs", new BooleanConfigParamInfo(false),  GSGoalKey.FILTER, GSGoalKey.MATCH, GSGoalKey.MATCHLR),

	// DB 2 Fastq Goal
	/** List of tax ids, optionally suffixed with {@code +} to include descendants. */
	@MDDescription("List of tax ids separated by `,`. A tax id may have the suffix `+`, which means that taxonomic descendants from the project's database will be included. This list can alternatively be set via the command line parameter `-tx`.")
	TAX_IDS("taxids", new ListConfigParamInfo<String>(Collections.emptyList()) {
		@Override
		protected List<String> fromString(String s) {
			List<String> res = new ArrayList<>();
			if (s != null && !s.isEmpty()) {
				String[] ss = s.split(",");
				for (int i = 0; i < ss.length; i++) {
					String t = ss[i].trim();
					if (!t.isEmpty()) {
						res.add(t);
					}
				}
			}
			return res;
		}

		@Override
		public String getTypeDescriptor() {
			return "list of Strings";
		}
	}, GSGoalKey.DB2FASTQ_TAXIDS, GSGoalKey.DB2FASTQ, GSGoalKey.PRIMER, GSGoalKey.PRIMER_PAIRS),

	/** The number of primer pairs the goal primer writes per tax id. */
	@MDDescription("The number of primer pairs the goal `primer` writes per tax id: the best rated ones whose amplicons do not overlap.")
	PRIMER_COUNT("primerCount", new IntConfigParamInfo(1, Integer.MAX_VALUE, 10), GSGoalKey.PRIMER),
	/** The minimum amplicon length of a primer pair. */
	@MDDescription("The minimum length of the amplicon of a primer pair found by the goal `primer`, primers included.")
	PRIMER_MIN_AMPLICON("primerMinAmplicon", new IntConfigParamInfo(1, Integer.MAX_VALUE, 80), GSGoalKey.PRIMER),
	/** The maximum amplicon length of a primer pair. */
	@MDDescription("The maximum length of the amplicon of a primer pair found by the goal `primer`, primers included. "
			+ "The genome is searched in one pass with a window of this length.")
	PRIMER_MAX_AMPLICON("primerMaxAmplicon", new IntConfigParamInfo(1, Integer.MAX_VALUE, 300), GSGoalKey.PRIMER),
	/** The largest penalty a single primer may have. */
	@MDDescription("The largest penalty a single primer may have to be considered by the goal `primer`. A penalty of 0 "
			+ "meets every rule; see the goal for the rules and their penalties. A higher value finds pairs in more places "
			+ "at the price of worse primers and a longer search.")
	PRIMER_MAX_PENALTY("primerMaxPenalty", new DoubleConfigParamInfo(0, Double.MAX_VALUE, 1), GSGoalKey.PRIMER),
	/** The number of bases at a primer's 3' end that must match for a site in another genome. */
	@MDDescription("The number of bases at a primer's 3' end that must match exactly for the goal `primer` to count a site in another "
			+ "genome where the primer could bind. Mismatches at the 3' end prevent the extension best, so the check starts there.")
	PRIMER_THREE_PRIME_ANCHOR("primerThreePrimeAnchor", new IntConfigParamInfo(1, 31, 12), GSGoalKey.PRIMER),
	/** The most mismatches of a whole primer at a site in another genome. */
	@MDDescription("The most mismatches of a whole primer, its 3' anchor included, for the goal `primer` to count a site in another "
			+ "genome where the primer could bind.")
	PRIMER_MAX_MISMATCHES("primerMaxMismatches", new IntConfigParamInfo(0, 31, 6), GSGoalKey.PRIMER);

	/** Default false positive probability for the fill-phase Bloom filter. */
	public static final double FILL_BLOOM_FILTER_FPP_DEFAULT =  0.00000000001d;
	/** Default false positive probability for the filtering index Bloom filter. */
	public static final double INDEX_BLOOM_FILTER_FPP_DEFAULT = 0.00000001d;

	private final String name;
	private final ConfigParamInfo<?> param;
	private final boolean internal;
	private final GSGoalKey[] forGoals;

	GSConfigKey(String name, ConfigParamInfo<?> param, GSGoalKey... forGoals) {
		this(name, param, false, forGoals);
	}

	GSConfigKey(String name, ConfigParamInfo<?> param, boolean internal, GSGoalKey... forGoals) {
		if (name == null) {
			throw new NullPointerException("name");
		}
		if (param == null) {
			throw new NullPointerException("param");
		}
		this.name = name;
		this.param = param;
		this.internal = internal;
		this.forGoals = forGoals;
	}

	/**
	 * Indicates whether this configuration key is internal and hidden from generated documentation.
	 *
	 * @return whether this configuration key is internal and hidden from generated documentation
	 */
	public boolean isInternal() {
		return internal;
	}

	@Override
	public String getName() {
		return name;
	}

	public ConfigParamInfo<?> getInfo() {
		return param;
	}

	/**
	 * @return whether this configuration key applies to the given goal; a {@code null} goal or a key
	 *         declared for no specific goal matches any goal
	 */
	public boolean isForGoal(GoalKey forGoal) {
		if (forGoal == null) {
			return true;
		}
		for (GoalKey id : forGoals) {
			if (forGoal.equals(id)) {
				return true;
			}
		}
		return false;
	}
	
	@Override
	public String toString() {
		return getName();
	}

	/**
	 * Prints a Markdown table describing all non-internal configuration keys that apply to the given
	 * goal (or all such keys if {@code filterGoalKey} is {@code null}).
	 *
	 * @param ps the stream to print the Markdown table to
	 * @param filterGoalKey the goal to filter keys by, or {@code null} for all keys
	 */
	public static void printMDConfigParamInfo(PrintStream ps, GoalKey filterGoalKey) {
		ps.print('|');
		ps.print("Name");
		ps.print('|');
		ps.print("Type");
		ps.print('|');
		ps.print("Value Range");
		ps.print('|');
		ps.print("Default");
		ps.print('|');
		ps.print("Description");
		ps.print('|');
		ps.print("For Goals");
		ps.print('|');
		ps.println();

		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.print('-');
		ps.print('|');
		ps.println();

		for (GSConfigKey configKey : GSConfigKey.values()) {
			if (!configKey.isInternal() && configKey.isForGoal(filterGoalKey)) {
				ps.print('|');
				ps.print('`');
				ps.print(configKey.getName());
				ps.print('`');
				ps.print('|');
				ps.print(configKey.getInfo().getTypeDescriptor());
				ps.print('|');
				ps.print(configKey.getInfo().getMDRangeDescriptor());
				ps.print('|');
				ps.print('`');
				ps.print(configKey.getInfo().getMDDefaultValue());
				ps.print('`');
				ps.print('|');
				Annotation[] annotations;
				try {
					annotations = GSConfigKey.class.getField(configKey.name()).getAnnotations();
				} catch (NoSuchFieldException e) {
					throw new RuntimeException(e);
				}
				for (Annotation annotation : annotations) {
					if (annotation instanceof MDDescription) {
						ps.print(((MDDescription) annotation).value());
						break;
					}
				}
				ps.print('|');
				if (configKey.forGoals.length == 0) {
					ps.print("all");
				} else {
					boolean first = true;
					for (GoalKey key : configKey.forGoals) {
						if (!first) {
							ps.print(", ");
						}
						first = false;
						ps.print('`');
						ps.print(key.getName());
						ps.print('`');
					}
				}
				ps.print('|');
				ps.println();
			}
		}
	}

	/**
	 * The kind of RefSeq sequence files to include (genomic, RNA variants or all).
	 */
	public enum SeqType {
		/** Genomic sequences. */
		GENOMIC,
		/** RNA sequences. */
		RNA,
		/** Messenger RNA (mRNA) sequences. */
		M_RNA,
		/** All RNA sequence variants. */
		ALL_RNA,
		/** All sequence types. */
		ALL;

		/**
		 * Returns the sequence type with the given name.
		 *
		 * @param name the name to look up (case-insensitive)
		 * @return the sequence type whose name matches (case-insensitively), or {@code null} if none
		 */
		public static SeqType byName(String name) {
			for (SeqType r : SeqType.values()) {
				if (r.name().equalsIgnoreCase(name)) {
					return r;
				}
			}
			return null;
		}
	}

	/**
	 * RefSeq status values used to restrict which genomic accessions are considered.
	 */
	public enum RefSeqStatus {
		/** Status not available. */
		NA("na"),
		/** Unknown status. */
		UNKNOWN("UNKNOWN"),
		/** Reviewed status. */
		REVIEWED("REVIEWED"),
		/** Validated status. */
		VALIDATED("REVIEWED"),
		/** Provisional status. */
		PROVISIONAL("REVIEWED"),
		/** Predicted status. */
		PREDICTED("REVIEWED"),
		/** Inferred status. */
		INFERRED("REVIEWED"),
		/** Model status. */
		MODEL("REVIEWED");

		private final String name;

		private RefSeqStatus(String name) {
			this.name = name;
		}

		/**
		 * Returns the RefSeq status name associated with this status value.
		 *
		 * @return the RefSeq status name
		 */
		public String getName() {
			return name;
		}
	}

	/**
	 * Parameter info for a comma/semicolon-separated list of Genbank {@link AssemblyQuality} values.
	 */
	public static class FastaQualitiesConfigInfo extends ListConfigParamInfo<AssemblyQuality> {
		/**
		 * Creates parameter info for a list of Genbank quality values.
		 *
		 * @param defaults the default list of quality values
		 */
		public FastaQualitiesConfigInfo(List<AssemblyQuality> defaults) {
			super(defaults);
		}

		@Override
		protected List<AssemblyQuality> fromString(String qs) {
			List<AssemblyQuality> res = new ArrayList<>();
			if (qs != null) {
				StringTokenizer tokenizer = new StringTokenizer(qs, ",;");
				while (tokenizer.hasMoreTokens()) {
					try {
						res.add(AssemblyQuality.valueOf(tokenizer.nextToken().trim()));
					} catch (IllegalArgumentException e) {
						// Unknown token: report as an invalid value (the framework falls back to default).
						return null;
					}
				}
			}
			return res;
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			AssemblyQuality[] types = AssemblyQuality.values();
			for (int i = 0; i < types.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`');
				builder.append(types[i].name());
				builder.append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "list of nominals";
		}
	}

	/**
	 * Parameter info for a log level, restricting the value to the recognized level names.
	 */
	public static class LogLevelConfigParamInfo extends StringConfigParamInfo {
		private final String[] LEVELS = new String[] { "all", "trace", "debug", "info", "warn", "error", "fatal", "off" };

		/**
		 * Creates parameter info for a log level.
		 *
		 * @param defaultValue the default log level
		 */
		public LogLevelConfigParamInfo(String defaultValue) {
			super(defaultValue);
		}

		@Override
		protected String fromString(String s) {
			if (s != null) {
				s = s.trim();
				for (int i = 0; i < LEVELS.length; i++) {
					if (LEVELS[i].equalsIgnoreCase(s)) {
						return LEVELS[i];
					}
				}
			}
			return null;
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			for (int i = 0; i < LEVELS.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`');
				builder.append(LEVELS[i]);
				builder.append('`');
			}
			return builder.toString();
		}
	}

	/**
	 * Parameter info for a taxonomic {@link Rank} value (or {@code null} for no rank).
	 */
	/**
	 * How the temporary Bloom filter of {@code tempindex} is sized, i.e. which of the two counts that
	 * {@code fillsize} reports it is built for.
	 */
	public enum BloomFilterSizing {
		/**
		 * From the estimated number of distinct k-mers. This is what the filter comes to hold, so it
		 * is sized just right, but the number is a HyperLogLog estimate and one that falls short
		 * leaves the filter too small to be trusted.
		 */
		DISTINCT("distinct"),
		/**
		 * From a count that cannot be exceeded: for the database's k-mers the exact number including
		 * duplicates, for the k-mer index the bound that assumes every k-mer of a taxon to occur in
		 * every one of its genomes. The filter can then never be too small - and is larger than
		 * needed by however far that bound lies above the truth, which runs into the hundreds for a
		 * set of near-identical genomes.
		 */
		UPPER_BOUND("upperBound"),
		/**
		 * From the estimate, falling back to the bound above and reading the sequences a second time
		 * if that estimate turns out to have fallen short.
		 */
		AUTO("auto");

		private final String name;

		BloomFilterSizing(String name) {
			this.name = name;
		}

		/**
		 * Returns the name this value carries in a configuration file.
		 *
		 * @return the configuration name of this value
		 */
		public String getName() {
			return name;
		}

		/**
		 * Returns the value of the given configuration name, or {@code null} if there is none.
		 *
		 * @param name the configuration name to look up
		 * @return the matching value, or {@code null}
		 */
		public static BloomFilterSizing byName(String name) {
			for (BloomFilterSizing each : values()) {
				if (each.name.equalsIgnoreCase(name)) {
					return each;
				}
			}
			return null;
		}
	}

	/** Parameter info for {@link BloomFilterSizing}. */
	public static class BloomFilterSizingConfigParamInfo extends ConfigParamInfo<BloomFilterSizing> {
		/**
		 * Creates parameter info for the sizing of the temporary Bloom filter.
		 *
		 * @param defaultValue the default sizing
		 */
		public BloomFilterSizingConfigParamInfo(BloomFilterSizing defaultValue) {
			super(defaultValue);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o instanceof BloomFilterSizing;
		}

		@Override
		protected BloomFilterSizing fromString(String s) {
			return BloomFilterSizing.byName(s);
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			BloomFilterSizing[] values = BloomFilterSizing.values();
			for (int i = 0; i < values.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`').append(values[i].getName()).append('`');
			}
			return builder.toString();
		}
	}

	/**
	 * Which contigs <em>of the RefSeq release</em> the least-common-ancestor update of
	 * {@code updatedb} takes into account. The update merges each stored k-mer's tax id with the node
	 * of every contig that carries it; which contigs it is shown therefore decides what the database
	 * ends up claiming.
	 * <p>
	 * None of these values touches the fasta files a project supplies itself - the entries of its
	 * {@code additional.txt} and the genomes downloaded from Genbank. Those always take part; see
	 * {@code DBGoal#isContigInScope} for why only the release is worth restricting.
	 */
	/** What the additional indentation of a node in the SVG tree reflects, for {@link GSConfigKey#SVG_NODE_INDENT_BASIS}. */
	public enum SVGIndentBasis {
		/** The node's stored k-mers, normalized by the maximum per tax id. */
		KMERS("kmers"),
		/** The node's evolutionary distance portion. */
		DISTANCE("distance");

		private final String name;

		SVGIndentBasis(String name) {
			this.name = name;
		}

		/**
		 * Returns the name this value carries in a configuration file.
		 *
		 * @return the configuration name of this value
		 */
		public String getName() {
			return name;
		}

		/**
		 * Returns the value of the given configuration name, case insensitively, or {@code null}.
		 *
		 * @param name the configuration name to look up
		 * @return the matching value, or {@code null}
		 */
		public static SVGIndentBasis byName(String name) {
			for (SVGIndentBasis each : values()) {
				if (each.name.equalsIgnoreCase(name)) {
					return each;
				}
			}
			return null;
		}
	}

	/** Parameter info for {@link SVGIndentBasis}. */
	public static class SVGIndentBasisConfigParamInfo extends ConfigParamInfo<SVGIndentBasis> {
		/**
		 * Creates parameter info for what the indentation of a node reflects.
		 *
		 * @param defaultValue the default value
		 */
		public SVGIndentBasisConfigParamInfo(SVGIndentBasis defaultValue) {
			super(defaultValue);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o instanceof SVGIndentBasis;
		}

		@Override
		protected SVGIndentBasis fromString(String s) {
			return SVGIndentBasis.byName(s);
		}

		@Override
		public String getMDDefaultValue() {
			SVGIndentBasis value = defaultValue();
			return value == null ? "" : value.getName();
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			SVGIndentBasis[] values = SVGIndentBasis.values();
			for (int i = 0; i < values.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`').append(values[i].getName()).append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "nominal";
		}
	}

	/**
	 * How finished an assembly must be for its sequences to enter the database, for
	 * {@link GSConfigKey#GENOMES_ONLY}.
	 */
	public enum GenomesOnly {
		/** No restriction: every genomic accession of the release enters, drafts included. */
		OFF("off"),
		/**
		 * Complete assemblies only. A complete assembly is gapless by definition, and the summary bears
		 * that out - in the release measured, not one of its 73,778 complete assemblies had a
		 * {@code genome_size} differing from its {@code genome_size_ungapped} - so such an assembly's
		 * sequence is the organism's genome entire.
		 */
		COMPLETE("complete"),
		/**
		 * Complete and chromosome-level assemblies, the levels {@code genbank.fastaQualities} admits by
		 * default. A chromosome-level assembly falls about one per cent short of the complete genomes of
		 * its own species, which is small enough to admit it, and it buys the 3,330 taxa that have a
		 * chromosome-level assembly and no complete one, ten per cent on top of the 32,545 that do. The
		 * two size columns do not state that shortfall: their ratio counts only the gaps the assembler
		 * declared, which is a median of 0.02 per cent against the 1.18 per cent the comparison implies.
		 * The level is a category to be trusted, not a completeness to be read off.
		 */
		CHROMOSOME("chromosome"),
		/**
		 * Only the assemblies NCBI marks as a reference genome, whatever their level: a taxon
		 * without a marked assembly contributes no genomic sequence at all. A finished reference is
		 * recognised through its assembly report, which here is read for complete and chromosome-level
		 * assemblies, and a draft one through its WGS master's prefix, as for
		 * {@link GSConfigKey#PREFER_REFERENCE}. RNA accessions pass unchanged, as under the other filters.
		 */
		REF_ONLY("refOnly"),
		/**
		 * The union of {@link #COMPLETE} and {@link #REF_ONLY}: every complete assembly, and in addition
		 * the assembly NCBI marks as a reference genome, whatever its level. A species without a complete
		 * assembly is thereby still represented, by its reference genome, where it has one. A species
		 * with both keeps both, which costs little: over nine bacterial genera measured (Escherichia,
		 * Klebsiella, Salmonella and six more) that is 42 draft references and 0.15 Gbp next to 90 Gbp
		 * of complete assemblies, while 121 species without a complete assembly gain their reference.
		 * The reference is recognised as for {@link #REF_ONLY}; a chromosome-level assembly that is not
		 * the reference stays out.
		 */
		COMPLETE_OR_REF("completeOrRef");

		private final String name;

		GenomesOnly(String name) {
			this.name = name;
		}

		/**
		 * Returns the name this value carries in a configuration file.
		 *
		 * @return the configuration name of this value
		 */
		public String getName() {
			return name;
		}

		/**
		 * Returns the value of the given configuration name, or {@code null} if there is none.
		 *
		 * @param name the configuration name to look up
		 * @return the matching value, or {@code null}
		 */
		public static GenomesOnly byName(String name) {
			for (GenomesOnly each : values()) {
				if (each.name.equalsIgnoreCase(name)) {
					return each;
				}
			}
			return null;
		}
	}

	/** Parameter info for {@link GenomesOnly}. */
	public static class GenomesOnlyConfigParamInfo extends ConfigParamInfo<GenomesOnly> {
		/**
		 * Creates parameter info for how finished an assembly must be.
		 *
		 * @param defaultValue the default value
		 */
		public GenomesOnlyConfigParamInfo(GenomesOnly defaultValue) {
			super(defaultValue);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o instanceof GenomesOnly;
		}

		@Override
		protected GenomesOnly fromString(String s) {
			// The two values that used to order rather than filter are refused outright, not read as
			// unknown: an unknown value only draws a warning unless the check is strict, and the build
			// would then run as `off' without the ordering it was configured for.
			if ("preferRefFirst".equalsIgnoreCase(s)) {
				throw new IllegalArgumentException(GENOMES_ONLY.getName() + "=preferRefFirst no longer exists: use "
						+ GENOMES_ONLY.getName() + "=off with " + PREFER_REFERENCE.getName() + "=true.");
			}
			if ("prefRef".equalsIgnoreCase(s)) {
				throw new IllegalArgumentException(GENOMES_ONLY.getName() + "=prefRef no longer exists: use "
						+ GENOMES_ONLY.getName() + "=complete with " + PREFER_REFERENCE.getName()
						+ "=true and maxGenomesPerTaxid=1.");
			}
			return GenomesOnly.byName(s);
		}

		@Override
		public String getMDDefaultValue() {
			GenomesOnly value = defaultValue();
			return value == null ? "" : value.getName();
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			GenomesOnly[] values = GenomesOnly.values();
			for (int i = 0; i < values.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`').append(values[i].getName()).append('`');
			}
			return builder.toString();
		}
	}

	public enum UpdateScope {
		/**
		 * Every contig of the release. This is what the update exists for: a k-mer carried by a genome
		 * of another taxon is raised to the common ancestor of both and so stops being claimed for the
		 * requested taxon.
		 */
		ALL("all"),
		/**
		 * Only the release's contigs of the tax ids selected for the database. That is more than the
		 * database holds but far less than the entire release, and k-mers that genomes of other taxa
		 * carry stay claimed for the requested taxon.
		 */
		OWN_TAXA_ONLY("ownTaxaOnly"),
		/**
		 * Every contig of the release except those of the selected tax ids - the complement of
		 * {@link #OWN_TAXA_ONLY}. For a database that holds the genomes of the requested taxon under
		 * their own identity (one fasta file per assembly, say), the release presents those very
		 * genomes a second time under a different one, and the update would raise a genome's k-mers
		 * with its own copy. Skipping their contigs keeps what the update is for and drops what it
		 * would destroy; it is correct only if the database holds those genomes completely.
		 */
		OTHER_TAXA_ONLY("otherTaxaOnly"),
		/**
		 * Every contig of the release except those of the tax ids {@code taxids.txt} excluded with a
		 * leading {@code -}. {@link #ALL} with a hole in it, and the hole is the one the file already
		 * describes.
		 * <p>
		 * Excluding a branch from {@code taxids.txt} keeps it out of the database but not out of the
		 * reckoning: under {@link #ALL} its genomes still meet the k-mers of the taxa that were kept
		 * and still raise them to a common ancestor. Where the excluded branch is a sibling of the
		 * ones that matter -- an {@code unclassified} bucket beside the named species of a genus, say
		 * -- that ancestor is the genus, and a species can lose its k-mers to genomes the database
		 * does not even contain.
		 * <p>
		 * What it costs is what {@link #OWN_TAXA_ONLY} costs in the small: a k-mer that only an
		 * excluded genome carries besides the requested taxon stays claimed for that taxon, and the
		 * claim is wrong wherever the excluded genome was in truth a different organism. Use it when
		 * the excluded branch is one whose members cannot be told apart from the kept ones anyway, and
		 * not as a way of making a database look more specific than it is.
		 */
		ALL_BUT_EXCLUDED("allButExcluded");

		private final String name;

		UpdateScope(String name) {
			this.name = name;
		}

		/**
		 * Returns the name this value carries in a configuration file.
		 *
		 * @return the configuration name of this value
		 */
		public String getName() {
			return name;
		}

		/**
		 * Returns the value of the given configuration name, or {@code null} if there is none.
		 *
		 * @param name the configuration name to look up
		 * @return the matching value, or {@code null}
		 */
		public static UpdateScope byName(String name) {
			for (UpdateScope each : values()) {
				if (each.name.equalsIgnoreCase(name)) {
					return each;
				}
			}
			return null;
		}
	}

	/** Parameter info for {@link UpdateScope}. */
	public static class UpdateScopeConfigParamInfo extends ConfigParamInfo<UpdateScope> {
		/**
		 * Creates parameter info for the scope of the least-common-ancestor update.
		 *
		 * @param defaultValue the default scope
		 */
		public UpdateScopeConfigParamInfo(UpdateScope defaultValue) {
			super(defaultValue);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o instanceof UpdateScope;
		}

		@Override
		protected UpdateScope fromString(String s) {
			return UpdateScope.byName(s);
		}

		@Override
		public String getMDDefaultValue() {
			// The configuration name, not the constant's - what the docs show has to be a value that
			// can actually be put into a properties file.
			UpdateScope value = defaultValue();
			return value == null ? "" : value.getName();
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			UpdateScope[] values = UpdateScope.values();
			for (int i = 0; i < values.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`').append(values[i].getName()).append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "nominal";
		}
	}

	public static class RankConfigParamInfo extends ConfigParamInfo<Rank> {
		/**
		 * Creates parameter info for a taxonomic rank.
		 *
		 * @param defaultValue the default rank, or {@code null} for none
		 */
		public RankConfigParamInfo(Rank defaultValue) {
			super(defaultValue);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o == null || o instanceof Rank;
		}

		@Override
		protected Rank fromString(String s) {
			return Rank.byName(s);
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			Rank[] ranks = Rank.values();
			for (int i = 0; i < ranks.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`');
				builder.append(ranks[i].getName());
				builder.append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "nominal";
		}
	}

	/**
	 * Parameter info for a {@link SeqType} value.
	 */
	public static class SeqTypeConfigParamInfo extends ConfigParamInfo<SeqType> {
		/**
		 * Creates parameter info for a sequence type.
		 *
		 * @param defaultValue the default sequence type
		 */
		public SeqTypeConfigParamInfo(SeqType defaultValue) {
			super(defaultValue);
		}

		@Override
		protected SeqType fromString(String s) {
			return SeqType.byName(s);
		}

		@Override
		public boolean isValueInRange(Object o) {
			return o instanceof SeqType;
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			SeqType[] types = SeqType.values();
			for (int i = 0; i < types.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`');
				builder.append(types[i].name());
				builder.append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "nominal";
		}
	}

	/**
	 * Parameter info for a comma/semicolon-separated list of {@link RefSeqStatus} values.
	 */
	public static class RefSeqStatusConfigInfo extends ListConfigParamInfo<RefSeqStatus> {
		/**
		 * Creates parameter info for a list of RefSeq status values.
		 *
		 * @param defaults the default list of status values
		 */
		public RefSeqStatusConfigInfo(List<RefSeqStatus> defaults) {
			super(defaults);
		}

		@Override
		protected List<RefSeqStatus> fromString(String qs) {
			List<RefSeqStatus> res = new ArrayList<>();
			if (qs != null) {
				StringTokenizer tokenizer = new StringTokenizer(qs, ",;");
				while (tokenizer.hasMoreTokens()) {
					try {
						res.add(RefSeqStatus.valueOf(tokenizer.nextToken().trim()));
					} catch (IllegalArgumentException e) {
						// Unknown token: report as an invalid value (the framework falls back to default).
						return null;
					}
				}
			}
			return res;
		}

		@Override
		public String getMDRangeDescriptor() {
			StringBuilder builder = new StringBuilder();
			RefSeqStatus[] types = RefSeqStatus.values();
			for (int i = 0; i < types.length; i++) {
				if (i > 0) {
					builder.append(", ");
				}
				builder.append('`');
				builder.append(types[i].name());
				builder.append('`');
			}
			return builder.toString();
		}

		@Override
		public String getTypeDescriptor() {
			return "list of nominals";
		}
	}
}
