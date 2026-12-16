|Name|User Goal|Rec. Clean|Description|
|-|-|-|-|
|`show`|X|X|Show user-related goals.|
|`showall`|X|X|Show user-related and most internal goals.|
|`genall`|X|X|Generate the *k*-mer matching database and also the filtering database with respect to the given project.|
|`clear`|X|X|Clear the folders `csv`, `log` and `krakenout`  of a project. This will delete all files the respective folders!|
|`db`|X|X|Generate the database for *k*-mer matching with respect to the given project.|
|`dbinfo`|X|X|Write information on a project's database content to a CSV file.|
|`dbconf`||X|Load config information for a database - but not (necessarily) that database itself.|
|`showdbconf`||X|Show config information for a database - without (necessarily) loading the database itself.|
|`tempdbinfo`||X|Write information about a project's temporary database content to a CSV file.|
|`db2fastq`|X|X|Generate fastq files from the database. A respective fastq file will contain all *k*-mers specifically associated with a single tax id from the database where each *k*-mer is represented by a read consisting of *k* bases. Respective fastq files will be stored in `<base dir>/projects/<project_name>/fastq` with the file name format `<project_name>_db2fastq_<taxid>.fastq.gz`. The command line option `tx` serves at selecting the corresponding tax ids for the fastq files to be generated. If the option is omitted, then fastq files for *all* tax ids from the database will be generated.|
|`primerpairs`||X|Find PCR primer pairs for the tax ids of `taxids` or `-tx`, in memory. The genomes of the project's taxa are read once more, and every *k*-mer of a genome of such a tax id is looked up in the database: it is specific to the tax id if the database files it there, or, with the suffix `+`, there or below, as for `db2fastq`. Without tax ids, the pairs are for the project's taxa as a whole, as `db2fastq` then writes the whole database.|
|`primer`|X|X|Write PCR primer pairs for the tax ids of `taxids` or `-tx`, the `primerCount` best per tax id, as found by the goal `primerpairs`. Both primers of a pair are *k*-mers specific to the tax id according to the database, the forward primer as it stands on a contig of the tax id's genome and the reverse primer as the reverse complement of the contig downstream, with an amplicon between `primerMinAmplicon` and `primerMaxAmplicon` bases. A primer is rated by the usual rules of primer design: GC content within 40 to 60 %, a GC clamp at the 3' end, no runs of four or more equal bases, no dinucleotide repeats and little self-complementarity, the least at the 3' end; it is considered if its penalty is at most `primerMaxPenalty`. A pair adds half a point per degree of difference between the melting temperatures of its primers and a penalty for the primers pairing with each other. Of the pairs whose reverse primer starts within one stretch of `primerMaxAmplicon` bases only the best is kept. A second pass over the genomes counts where the candidates' primers occur, on either strand, and the products any two sites would yield, facing each other at most 3000 bases apart: a product of another length than the amplicon is off target and costs ten points, each site of a primer beyond those of the target products half a point. The same pass reads every other genome the database's update read and looks for sites where a primer could bind despite mismatches: its last `primerThreePrimeAnchor` bases exact and at most `primerMaxMismatches` mismatches in all. Each product the pair would yield in such a genome costs twenty points, each such site one, up to ten. Of the chosen pairs no two amplicons overlap while there are enough others. Each pair is written as two reads, forward and reverse, whose descriptions give the pair's number and penalty, the primer's penalty, GC content and melting temperature (nearest-neighbor, SantaLucia 1998, 50 mM Na+, 50 nM oligo), the amplicon length, the contig, the position, the primer's number of sites and the pair's products and off-target products, and the sites, products and fewest mismatches in other genomes. The files are named `<project_name>_primer_<taxid>.fastq`, uncompressed whatever `gzipFastqOutput` says. Specificity is checked only with respect to the genomes the database's update read; nothing is known of other species or of other individuals, so the pairs are candidates to be checked further.|
|`index`|X|X|Generate a filtering database with respect to a given project.|
|`match`|X|X|Analyze fastq files as given by the `-f` or `-m` option. The resulting CSV file(s) will be stored in `<base dir>/projects/<project_name>/csv` unless specified otherwise via the `-r` option.|
|`matchlr`|X|X|Same as `match` but without doing read classification, which is what long reads normally want.|
|`filter`|X|X|Filter fastq files as given by the `-f` or `-m` option. The resulting filtered fastq file(s) `filtered_...` will be stored under `<base dir>/projects/<project_name>/fastq/` unless specified otherwise via the `-r` option.|
|`extract`|X|X|Extract reads from fastq files based on matching descriptors. See also config key `extractKey`.|
|`svgtaxtree`|X|X|Generates a compact visual taxonomy tree in SVG-format to represent the database content.|
|`kmerrankstats`||X|Compute, for each species, a statistic counting the taxonomic rank at which each of the species' *k*-mers ended up in the project's database. The result is a map keyed by the species' tax id whose value is an array of per-rank counts indexed by the ordinal of the `Rank` enum.|
|`kmerrankstatscsv`||X|Write a CSV file summarizing the `kmerrankstats` result: for the rank intervals `above phylum`, `phylum to genus`, `genus to species` and `species and below`, the mean number of a species' *k*-mers in that interval (averaged over all species) together with the standard deviation and the box-plot quartiles (`q1`, `median`, `q3`) over all species.|
|`fasta2fastq`||X|Transform a fasta file or streaming resource to fastq file.|
|`matchres`||X|Analyze fastq files as given by the `-f` or `-m` option.|
|`matchreslr`||X|Same as `matchres` but without doing read classification.|
|`commonsetup`|||Create data folders in `<base dir>/common` including `common` itself.|
|`setup`|||Create data folders in `<base dir>/<project>`.|
|`taxdownload`|||Download the taxonomy.|
|`taxtree`||X|Load the taxonomy into memory.|
|`taxnodes`||X|Compute the taxids for the project's database.|
|`refseqrelease`||X|Download the RefSeq release number and, with it, RefSeq's assembly summary `assembly_summary_refseq.txt`. NCBI keeps only one summary, overwritten as assemblies are added, renamed and withdrawn, and does not version it; fetched and cleaned together with the release number, it stays in step with the installed release.|
|`refseqprop`||X|Store the RefSeq release number in a properties file.|
|`refseqcat`|||Download the RefSeq release catalog files.|
|`checksummap`|||Load MD5 checksums for RefSeq files into memory|
|`categories`||X|Load the RefSeq category names as requested for the project's database.|
|`refseqfna`|||Download the genomic files from RefSeq for the requested categories.|
|`accmap`||X|Load the required RefSeq accession entries into memory.|
|`assemblymeta`||X|Match the RefSeq accession catalog's sequences against NCBI's assembly summary, so that each sequence is tied to the assembly it belongs to and to that assembly's recorded level. Serves two purposes that are otherwise hard to tell apart. It filters, where `refseq.genomesOnly` asks for finished genomes only, and it makes `maxGenomesPerTaxid` count assemblies rather than the replicons they consist of. And it annotates: the goal's value answers, for a given accession, which assembly it belongs to and whether that assembly is complete, which a build that filters nothing may still want to know. See the API section of the README for how to ask it. Made only when something asks for it, since it reads the assembly summary and makes one pass over the accession catalog.|
|`taxfromgenbank`||X|Determine for tax ids for which additional fasta files from Genbank should be downloaded.|
|`assemblydownload`|||Download Genbank's assembly catalog file.|
|`assemblyreports`|||Download NCBI's assembly report of every RefSeq assembly `assemblymeta` needs: the complete ones, and the chromosome-level ones too where `refseq.genomesOnly` admits that level or looks for reference genomes, of the groups the project's RefSeq categories cover. A report lists the RefSeq accession of each of the assembly's sequences, which is what ties a sequence to its assembly. The reports are kept in the common RefSeq directory and shared by all projects; only those not there yet are fetched, so after the first run a new release costs the reports of its new assemblies.|
|`fastasgenbank`||X|Determine the fasta files to be downloaded from Genbank.|
|`fastasgenbankdl`|||Download the requested fasta files from Genbank.|
|`adddownloads`|||Download additionally requested fasta files.|
|`adapterfasta`|X||Derive the adapter fasta files that `adapterFastas` or `additional.txt` names and that are not there yet: `UniVec_adapters.fa` with the adapters and primers of NCBI's UniVec_Core, and `Porechop_adapters.fa` with the adapters and barcodes of Oxford Nanopore's kits, taken from the tool Porechop and shipped with Genestrip.|
|`addfastas`||X|Associate additional fasta files with tax ids in memory.|
|`adapterkmers`||X|Read the *k*-mers of the adapter fasta files in memory, which the passes that build a database leave out.|
|`fillsize`||X|Precompute the number of *k*-mers for the project's database.|
|`tempindex`||X|Fill the temporary bloom index with *k*-mers.|
|`filldb`||X|Fill the database with *k*-mers.|
|`tempdb`||X|Save temporary database.|
|`loadtempdb`||X|Load the temporary database into memory.|
|`updatedb`||X|Update the temporary database with regard to least common ancestors of *k*-mers.|
|`loaddb`||X|Load the matching database into memory.|
|`fillindex`||X|Fill the filtering database with *k*-mers.|
|`loadindex`||X|Load the filtering database into memory.|
|`db2fastqtaxids`||X|Determine tax ids for the goal `db2fastq` from the command line argument.|
|`fastqmap`||X|Determine the fastq mapping from command line arguments.|
|`fastqmaptransform`||X|Transform URLs of fastq files to be downloaded to local paths.|
|`fastamap`||X|Determine the fasta mapping from command line arguments.|
|`fastamaptransform`||X|Transform URLs of fasta files to be downloaded to local paths.|
|`fastqdownload`|||Download fastq files given via URLs as requested.|
|`fastadownload`|||Download fasta files given via URLs as requested.|
|`dbdownload`|||Download and install a project's database via a given URL.|
|`checkrefseqrnum`||X|Check whether the downloaded RefSeq release is equal to the current release on the download server.|
|`extractrefseqfasta`||X|Extract gzipped fasta files as individual files from RefSeq's bundled offering as used for database entry.|
|`extractrefseqcsv`||X|Run `extractrefseqfasta` and generate matching CSV file.|
