
[comment]: # (“Commons Clause” License Condition v1.0)
[comment]: # ()  
[comment]: # (The Software is provided to you by the Licensor under the License,)
[comment]: # (as defined below, subject to the following condition.)
[comment]: # ()  
[comment]: # (Without limiting other conditions in the License, the grant of rights under the License)
[comment]: # (will not include, and the License does not grant to you, the right to Sell the Software.)
[comment]: # ()
[comment]: # (For purposes of the foregoing, “Sell” means practicing any or all of the rights granted)
[comment]: # (to you under the License to provide to third parties, for a fee or other consideration)
[comment]: # (including without limitation fees for hosting or consulting/ support services related to)
[comment]: # (the Software, a product or service whose value derives, entirely or substantially, from the)
[comment]: # (functionality of the Software. Any license notice or attribution required by the License)
[comment]: # (must also include this Commons Clause License Condition notice.)
[comment]: # ()
[comment]: # (Software: genestrip)
[comment]: # ()
[comment]: # (License: Apache 2.0)
[comment]: # ()
[comment]: # (Licensor: Daniel Pfeifer, daniel.pfeifer@progotec.de)

**Genestrip**: Efficient read classification, filtering and *k*-mer counting for selected groups of species 
===============================================

[**CSV viewer**](https://pfeiferd.github.io/genestrip/viewer/) · [**API documentation (javadoc)**](https://pfeiferd.github.io/genestrip/javadoc/)

## Introduction

Metagenomic analysis has become an extremely import field in bioinformatics. To analyse large sets of reads, researchers use highly efficient software tools based on *k*-mer matching and counting such as [Kraken](https://github.com/DerrickWood/kraken), [Kraken 2](https://github.com/DerrickWood/kraken2) or [KrakenUniq](https://github.com/fbreitwieser/krakenuniq). With regard to pathogen detection [KrakenUniq](https://github.com/fbreitwieser/krakenuniq) is particularly suited because of its
 [very low false positive rate](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-018-1568-0) but also because its efficiency, precision and sensitivity.

To avoid false positive classifications of reads or mismatches of *k*-mers, all of these tools resort to very large databases, containing millions of encoded *k*-mers along with their respective tax ids. A database is usually loaded entirely into main memory and consumes tens of gigabytes of space. This requirement mandates specialized and expensive compute servers with very large main memory.

If only a small group of a few dozen species or strains is to be considered, one could simply *generate a smaller database that contains just the *k*-mers of the respective genomes*. **However, when done improperly, this may lead to many false positives at read analysis time.** The reason for this is that due to the evolutionary relationship of organisms, *a large fraction of k-mers that belong to the genome of a species are unspecific* in a sense that they can as well be found in the genome other species not considered for analysis.

Genestrip offers an efficient and sophisticated database generation process that accounts for this problem: 
* Genstrips's databases can be generated in a fully automated way on the basis of the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/). On top, genomic files from [Genbank](https://ftp.ncbi.nlm.nih.gov/genomes/genbank/) can be automatically included for the selected group of species or strains. Including such files may refine the database by adding species-related *k*-mers not found in the RefSeq alone.
* Species or strains, whose *k*-mers should be contained, are specified via a text file containing the corresponding [tax ids](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/). 
* After the database generation has completed, it can be used for highly efficient *k*-mer matching.
* As a Genestrip database comprises just the genomes of the specified tax ids, it tends to remain small. Therefore analysis can be performed on edge machines as well as on small sized PCs.
* Much like KrakenUniq, Genestrip supports (exact) unique *k*-mer counting and total *k*-mer counting. Related results are stored in a CSV file. 
* Moreover, a fastq file can be *filtered* via the *k*-mers of a database to reduce the size of the file considerably. Still, all reads containing *k*-mers of the selected tax ids will be kept in the filtered fastq file. A similar functionality can be achieved via [biobloom](https://github.com/bcgsc/biobloom), but preparing and applying related filters is very convenient with Genestrip.

## Genestrip-FT

This repository also contains **Genestrip-FT** (module `ft`), an extension that refines the taxonomy tree of a
Genestrip database below the genus rank in order to improve accuracy at and under the species rank.
Genestrip-FT is part of the executable `lib/genestrip.jar` built here, so its goals (e.g. `ftdb`, `ftdbinfo`, `ftmatch`)
are available from `bin/genestrip.sh` right away. See [the Genestrip-FT documentation](ft/README.md) for details.

## License

[Genestrip is free for non-commercial use.](./LICENSE.txt) Please contact [daniel.pfeifer@progotec.de](mailto:daniel.pfeifer@progotec.de) if you are interested in a commercial license.

The modules [gdist](gdist), [rsimu](rsimu) and [viewer](viewer) are excepted: they are in the public domain under [CC0 1.0 Universal](gdist/LICENSE.txt). In the viewer, `logo.svg` stays under Genestrip's license, see [viewer/NOTICE.txt](viewer/NOTICE.txt).

## How to cite

A paper on Genestrip including an in-depth evaluation has been published in [BMC Bioinformatics](https://link.springer.com/journal/12859):

> Pfeifer, D., Graf, M., Rurik, C.: Genestrip: exact and efficient read classification for selected groups of organisms.
> *BMC Bioinformatics* **27**(1), 134 (2026). [doi:10.1186/s12859-026-06512-1](https://doi.org/10.1186/s12859-026-06512-1)

## Building and installing

Genestrip is structured as a standard [Maven 2 or 3](https://maven.apache.org/) project and is compatible with the [JDK](https://jdk.java.net/) 11 or higher.[^1]

To build it, `cd` to the installation directory `genestrip`. Given a matching Maven and JDK installation, `mvn clean install` will compile and install the Genestrip program library. Afterwards, a self-contained and executable `genestrip.jar` can be found under `./lib`. 

Since version 0.5, Genestrip is also available on [Maven Central](https://repo1.maven.org/maven2/org/genestrip/genestrip/).
These are the dependencies:
```
<dependency>
	<groupId>org.genestrip</groupId>
	<artifactId>base</artifactId>
	<version>4.0</version>
</dependency>
<dependency>
	<groupId>org.genestrip</groupId>
	<artifactId>core</artifactId>
	<version>4.0</version>
</dependency>
<dependency>
	<groupId>org.genestrip</groupId>
	<artifactId>ft</artifactId>
	<version>4.0</version>
</dependency>
```
You may check for higher versions and update the dependency accordingly...

### Self-contained Windows executable

The Maven command `mvn -P winexe package` creates a self-contained Windows executable `bin/genestrip.exe` along with a reduced JRE under `lib/jre`. 
You need a [JDK](https://jdk.java.net/) 11 installation or higher on Windows for this command to succeed.
Moreover, it creates a Zip folder `target/genestrip-${version}-windows-x64.zip` that contains the same files with less than 40 MB of disk space.

When extracted Genestrip can be executed via `bin\genestrip.exe` (on a Windows x86, 64 bit architecture). It will search for the above JRE for 
execution under the relative location `..\lib\jre`. So the folders `bin` and `lib` should be kept together accordingly. **These few files is all it takes to run Genestrip under Windows!** There is no additional JRE necessary.

[comment]: # (For convenience, the ready-made Zip folder `genestrip-${version}-windows-x64.zip` is also [publicly available for download on genestrip.it.hs-heilbronn.de]https://genestrip.it.hs-heilbronn.de/files/bin.)

### Runnning the JUnit tests

Running these tests is optional for installation and use of Genestrip.
Caution: Running the tests requires development skills and a deeper understanding of Maven and beyond.

Some included tests employ [KrakenUniq](https://github.com/fbreitwieser/krakenuniq) as part of a comprehensive correctness check of Genestrip's read classification procedure.
For this purpose, the maven command `mvn -P gentestdata install`
ultimately generates sample output data via KrakenUniq. Later on (i.e. under the Maven profile `prerelease`), this data is compared against Genestrip's corresponding output.
Among other things, the Maven profile `gentestdata` runs a shell script to install KrakenUniq from its sources
and also executes KrakeUniq but **this only works on Linux and macOS**.

Afterwards, the Maven command `mvn -P prerelease install` runs all the JUnit tests for 
Genestrip and more. It will take time...

### Regenerating the documentation

The files [`ConfigParams.md`](ConfigParams.md), [`Goals.md`](Goals.md), [`CSVColumns.md`](CSVColumns.md),
`GoalGraph.gv.txt` and `GoalGraph.svg` are *generated* from the code by the test class `GenDocFiles`
(once under `core/src/test/java` for Genestrip and once under `ft/src/test/java` for Genestrip-FT).
They should be regenerated whenever a goal or a configuration parameter is added or changed.

Rendering `GoalGraph.svg` from `GoalGraph.gv.txt` requires the program `dot` from
[Graphviz](https://graphviz.org/) to be installed and on the PATH
(`brew install graphviz` on macOS, `sudo apt-get install graphviz` on Debian or Ubuntu).
Without it, `GoalGraph.svg` is left as it is and the corresponding test is skipped instead of failing.

[^1]: Counter to common belief, Java can well be used for such high performance applications when using its programming facilities the right way.

## Genestrip databases

### Generating the sample database

The Genestrip installation holds additional folders that include the sample project `human_virus`. After building Genestrip, you may call
`sh ./bin/genestrip.sh human_virus dbinfo`
in order to generate the `human_virus` database and create a CSV file with basic information about the database content.

Genestrip follows a goal-oriented approach in order to create any result files (in similarity to [make](https://pubs.opengroup.org/onlinepubs/9699919799/utilities/make.html)). So, when generating the `human_virus` database, Genestrip will
1. download the [taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip) to `./data/common` (it is read from the zip file as it is),
1. download the [RefSeq release catalog](https://ftp.ncbi.nlm.nih.gov/refseq/release/release-catalog/) to `./data/common/refseq`,
1. download [all virus related RefSeq fna files](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/) to `./data/commmon/refseq` (which is currently just a single file),
1. perform several follow-up goals, until the database file `human_virus_db.zip` is finally made under `./data/projects/human_virus/db`, 
1. create a CSV file `human_virus_dbinfo.csv` under `./data/projects/human_virus/csv`, which contains basic information about the database, i.e. the number of *k*-mers stored per tax id.

The generated database comprises *k*-mers for all viruses according to the tax id file `./data/project/human_virus/taxids.txt`.


### Generating your own database

Generating your own database is straight-forward:
1. Create a project folder `<project_name>` under `./data/projects/`. This is the place for all subsequent files that specify the content of a database to be generated. It is also the core name of a related database.
1. Create a text file `./data/projects/<project_name>/taxids.txt` with one tax id per line. The database will *only* contain *k*-mers from genomes that belong to tax ids referenced in the file `taxids.txt`. If `taxids.txt` contains a tax id from a non-leaf node of the [taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip), then all subordinate tax ids and *k*-mers from respective [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/) genomes will be included in the database as well.
1. A line may also *exclude* a tax id instead of including one, by prefixing it with `-`. The excluded tax id and its entire subtree are then left out, no matter how far down they sit under an included one. This is meant for the common case where a genus is wanted but one of its branches is not:
```
1301        # the genus Streptococcus ...
-2608887    # ... but not its 468 unnamed `Streptococcus sp.' genomes,
-83426      # ... and not its environmental samples either
```
The order of the lines does not matter: all inclusions are expanded first, then all exclusions are subtracted. Excluding a tax id that no included tax id covers simply has no effect. Note that an exclusion is not merely cosmetic for a database: under the least common ancestor update, a genome that the taxonomy cannot place properly pulls the *k*-mers it shares with its relatives up to their common ancestor, which for an unnamed branch beside a genus is the genus itself. Leaving such branches out can therefore change what the rest of the database can still tell apart.

`taxids.txt` also accepts comments: everything from a `#` to the end of a line is ignored, as is a line that starts with one. If a line contains tabs, the tax id is read from the part after the last tab, so a two-column list of names and tax ids can be used as it stands.
1. Create a text file `./data/projects/<project_name>/categories.txt`. This file tells Genestrip, which categories of organisms should be *considered* when generating the database and when determining a least common ancestor tax id for *k*-mers in the finalized database. You also have to ensure that the categories from `categories.txt` comprise all of the tax ids from `taxids.txt`: Only genomes of comprised tax ids will be used to generate the database.
1. The following categories are allowed, and originate from the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/):
`archaea`, `bacteria`, `complete`, `fungi`, `invertebrate`, `mitochondrion`, `other`, `plant`, `plasmid`, `plastid`, `protozoa`, `vertebrate_mammalian`, `vertebrate_other` and `viral`. You may enter one category per line.
The *entire* set of genomes that belong to a category referenced in `categories.txt` will be used to determine the least common ancestors tax ids of the *k*-mers stored in the finalized database. The more categories you reference in `categories.txt`, the more genomes files will have to be downloaded from the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/) and the longer the database generation process will take. E.g., if only the category `viral` is included, it should just take a few minutes, but with `bacteria` included, it may typically take about a day or more.
So you should choose a suitable set of categories to balance completeness of considered genomes with efficiency of the database generation process.

1. Start the database generation process via the command `sh ./bin/genestrip.sh <project_name> dbinfo`. 
This will also create a CSV file `./data/projects/<project_name>/csv/<project_name>_dbinfo.csv` with 
basic information about the database, i.e. the number of *k*-mers stored per tax id. 
The path of the database will be `./data/projects/<project_name>/db/<project_name>_db.zip`. 
The database file `<project_name>_db.zip` is self-contained and includes all necessary taxonomic information for its 
later use via the goals `match` and `matchlr`.

In general, Genestrip organizes a project folder `./data/projects/<project_name>` by means of the following sub-folders:
* `csv` is where analysis results of fastq files will be stored (by default).
* `db` is where Genestrip puts the generated database. If your focus is on filtering fastq files, Genestrip can create a specialized,  filtering database named `<project_name>_index.ser.gz` that will be put there too. Moreover, the intermediate database `<project_name>_tempdb.zip` will be put there temporarily as part of the database generation process. 
* `fasta` may be used to store *additional* genome files (not part of in the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/)) that should be considered for the database generation process (see Section [Additional fasta files](#additional-fasta-files)).
* `fastq` is where Genestrip will store filtered (or generated) fastq files. You may also put you own fastq files to be analyzed there (but they can be read from any other path too).
* `genbank` is where genomic files from Genbank will be downloaded to if needed during the project's database generation process.
* `krakenout` is for output files in the style of [Kraken](https://ccb.jhu.edu/software/kraken/MANUAL.html#output-format). They may optionally be generated when analyzing fastq files.
* `log` is reserved for future use in conjunction with a server-side integration of Genestrip.

A database covering more species may require more memory - especially while generating the database. This can be addressed by adjusting the script `genestrip.sh` where the argument `-Xmx32g` sets the maximum heap space of the Java Virtual Machine to 32GB. E.g. to double it, simple replace `32g` by `64g`.

### Some preconfigured and ready-made databases

There is a separate project [Genestrip-DB](https://github.com/pfeiferd/genestrip-db) on GitHub that covers [several databases](https://github.com/pfeiferd/genestrip-db/blob/main/README.md#the-databases) and offers a [corresponding download from genestrip.it.hs-heilbronn.de](https://genestrip.it.hs-heilbronn.de/files/data). 

## Analysis with Genestrip

### Analyzing fastq files by matching *k*-mers of reads

Genestrip's main purpose is to analyze reads from fastq files and count the contained *k*-mers per tax id according to a previously generated database. As an example, Genestrip comes with a small fastq-file `sample.fastq.gz` in `./data/projects/human_virus/fastq`. To start the matching process for it, run
```
sh ./bin/genestrip.sh human_virus match -f ./data/projects/human_virus/fastq/sample.fastq.gz
```
The resulting CSV file will be named `human_virus_match_sample.csv` under `./data/projects/human_virus/csv`. The same applies to your own projects under `./data/projects`.

**Important: Regarding analysis and filtering (see below), files in fasta format (as recognized by the file name suffixes `.fasta`, `.fa`, `.fna`, `.fas` and additionally these suffixes with  `.gz` or `.gzip` appended) can also be used instead of fastq files. However for simplicity, we only speak of fastq files below.**

These are a few lines of its contents along with the header line:
```
pos;level;name;rank;taxid;reads;kmers from reads;kmers;unique kmers;contigs;average contig length;max contig length;reads >=1 kmer;reads bps;avg. read length;db coverage;exp. unique kmers;unique kmers / exp.;db kmers;parent taxid;mean error;kmer error std. dev.;mean class error;class error std. dev.;contig len std. dev.;norm. reads;norm. kmers;norm. reads bps;norm. read >=1 kmer;norm. reads kmers;acc. reads;acc. norm. reads;acc. kmers;acc. norm. kmers;acc. reads bps;acc. norm. reads bps;acc. read >=1 kmer;acc. norm. read >=1 kmer;acc. reads kmers;acc. norm. reads kmers;max contig desc.;acc. mean error;acc. error std. dev.;acc. mean class error;acc. class error std. dev.;
0;0;TOTAL;;;6565;0;461305;0;0;;0;0;658255;100.26732673267327;;;;3874865;;;;;;;;;;;;;;;;;;;;;;;;;;;
1;0;root;no rank;1;0;0;0;0;0;;0;0;0;;;0.0;;0;;;;;;;;;;;;6565;110.80892379177433;63420;1187.656464706551;658255;11103.420673505594;11249;199.19525866157664;63403;667.6912937342508;;0.8623911780077301;0.14201033165147517;0.8624860079844158;0.1419158433310467;
2;1;Viruses;acellular root;10239;192;1263;34590;92;3768;9.179936305732484;68;3390;19270;100.36458333333333;0.736;125.0;0.736;125;1;0.9063430519959522;0.07709736170622387;0.9065652183272735;0.07723713245855049;8.86754735652304;1.536;276.72;154.16;27.12;10.104;6565;110.80892379177433;63420;1187.656464706551;658255;11103.420673505594;11249;199.19525866157664;63403;667.6912937342508;NS500362:54:HT523BGX2:4:13606:8875:6204;0.8623911780077301;0.14201033165147517;0.8624860079844158;0.1419158433310467;
3;2;Riboviria;realm;2559587;0;0;0;0;0;;0;0;0;;;0.0;;0;10239;;;;;;;;;;;4449;107.98978779414541;23425;908.0059931925489;445921;10820.508238856055;5911;170.30813908842435;44630;647.2371630300712;;0.8570419267055208;0.1536064571179376;0.8570676159719579;0.15359898566660948;
4;3;Orthornavirae;kingdom;2732396;2467;14716;20864;23;4024;5.184890656063618;11;3900;247191;100.1990271584921;1.0;23.0;1.0;23;2559587;0.9149842154969765;0.08482574248348598;0.9149957969434992;0.0848158894579235;3.5589018096807914;107.26086956521739;907.1304347826087;10747.434782608696;169.56521739130434;639.8260869565217;4449;107.98978779414541;23425;908.0059931925489;445921;10820.508238856055;5911;170.30813908842435;44630;647.2371630300712;NS500362:54:HT523BGX2:4:11401:8162:5506;0.8570419267055208;0.1536064571179376;0.8570676159719579;0.15359898566660948;
5;4;Negarnaviricota;phylum;2497569;0;0;0;0;0;;0;0;0;;;0.0;;0;2732396;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
6;5;Polyploviricotina;subphylum;2497571;0;0;0;0;0;;0;0;0;;;0.0;;0;2497569;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
7;6;Bunyaviricetes;class;3151693;0;0;0;0;0;;0;0;0;;;0.0;;0;2497571;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
8;7;Hareavirales;order;3151839;0;0;0;0;0;;0;0;0;;;0.0;;0;3151693;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
9;8;Phenuiviridae;family;1980418;0;0;0;0;0;;0;0;0;;;0.0;;0;3151839;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
10;9;Phlebovirus;genus;11584;0;0;0;0;0;;0;0;0;;0.0;0.0;;43;1980418;;;;;;0.0;0.0;0.0;0.0;0.0;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
11;10;Phlebovirus toroense;species;3052684;0;0;0;0;0;;0;0;0;;;0.0;;0;11584;;;;;;;;;;;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
12;11;Punta Toro virus;no rank;11587;50;108;108;15;52;2.076923076923077;9;50;5018;100.36;0.0011979873811995847;107.53983475448534;0.13948319740536305;12521;3052684;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;1.7915504715206974;0.003993291270665282;0.00862550914463701;0.40076671192396773;0.003993291270665282;0.00862550914463701;50;0.003993291270665282;108;0.00862550914463701;5018;0.40076671192396773;50;0.003993291270665282;108;0.00862550914463701;NS500362:54:HT523BGX2:4:21511:11527:10410;0.9692959029897981;0.027145903057920355;0.9692959029897981;0.027145903057920355;
```
[**This is a list of all CSV columns.**](CSVColumns.md)
How the columns `shared fraction`, `missing kmers` and `evo distance` are estimated, and what they mean, is described in [`SharedFraction.md`](SharedFraction.md).

The [**CSV viewer**](https://pfeiferd.github.io/genestrip/viewer/) shows such a file as a table or as a tree along the taxonomy, with search, sorting and coloring by a column. It runs entirely in the browser: the file is read locally and not uploaded. It also shows the files of `dbinfo` and of `gdbranchfit`, which carry the same columns. In the tree, `Indent by` says what a node's indentation follows: nothing, its level, its stored *k*-mers, the branch lengths `gdbranchfit` fits to the measured distances, or the evolutionary distance of a `dbinfo` written with `dbInfoWithDistance`. A node is indented by the sum of that quantity along the path to the root, plus a minimum per level so that the nesting stays visible where the quantity says nothing --- above the root of a fit there are no branch lengths at all. A node without a value of its own therefore sits all but where its parent does, which is where the branches of a chain that the distances cannot tell apart end up. `Minimum indent` turns that minimum off, and a node then sits exactly where the quantity puts it. It is in the folder [`viewer`](viewer), where `viewer/index.html` can be opened directly, and in the artifact `org.genestrip:viewer`: a web application with this jar in `WEB-INF/lib` serves it under `/genestrip-viewer/`, as gweb does. `index.html?url=<file>&name=<tab name>` opens a file of the same server in a tab; several `url`/`name` pairs give several tabs, and `lan=de` or `lan=en` sets the language.

### Reliability of results

We cannot guarantee for any results returned by Genestrip. Use this software at your own risk. **Important: It is by no means meant to be used for any medical purposes** and it is purely experimental in nature.

Despite of the these limitations, we tested the Genestrip in the following ways:
* Critical code is covered by functional tests (using [JUnit](https://junit.org)).
* Comprehensive automated tests check for *exact match* of read classification results obtained via KrakenUniq and Genestrip.
* Genestrip's results have been evaluated using various benchmark datasets.
* We applied Genestrip to several real-world fastq files, 
where the findings matched the expectations.

Take a look at [the Genestrip paper](https://doi.org/10.1186/s12859-026-06512-1) in [BMC Bioinformatics](https://link.springer.com/journal/12859) for evaluation details.

### Filtering fastq files

Genestrip can be used to *filter* fastq files via *k*-mers from a previously generated database. As an example, one may also use the fastq file `sample.fastq.gz` from `./data/projects/human_virus/fastq`. To start the filtering process, run
````
sh ./bin/genestrip.sh human_virus filter -f ./data/projects/human_virus/fastq/sample.fastq.gz
````
First, the command creates a filtering database file `human_virus_index.ser.gz`, if not yet present, under `./data/projects/<project_name>/db`. 

The resulting filtered fastq file named `human_virus_filtered_sample.fastq.gz` will be put under `./data/projects/human_virus/fastq`. It holds just the reads which contain at least one *k*-mer from the `human_virus` database. Note that, in case of the specific sample fastq file, the filtered fastq file has about the same size as the original file because the sample had *originally been created to just contain human virus-related reads*.

A filtering database is typically smaller than a database required for *k*-mer matching but the former can only be used for filtering. So, if you are tight on resources and your focus is on filtering, you may prefer using a filtering database. Also, the filtering process is  faster than the *k*-mer matching process.

## Technical documentation

### Usage and goals

The usage of Genestrip:
```
usage: genestrip [options] <project> [<goal1> <goal2>...]
 -C <key>=<value>           To set Genestrip configuration parameters via
                            the command line.
 -d <base dir>              Base directory for all data files. The default
                            is './data'.
 -db <database>             Path to filtering or matching database for the
                            goals 'filter' or 'match', 'matchlr', 'dbinfo'
                            and 'db2fastq' for use without project
                            context.
 -f <fqfile1,fqfile2,...>   Input fastq/fasta files as paths or URLs to be
                            processed via the goals 'filter', 'match' or
                            'matchlr'. When a URL is given, the
                            fastq/fasta file will not be downloaded but
                            data streaming will be applied unless '-l' or
                            '-ll' is given.
 -i                         If several goals are given, it runs them
                            without reusing intermediate results of object
                            goals between the given goals. Isolation
                            allows for freeing memory resources held by
                            intermediate results but may also cause
                            recomputation. The default is no isolation.
 -k <key>                   Key used as a prefix for naming result files
                            in conjuntion with '-f'.
 -l                         Download fastq/fastas from URLs to '<base
                            dir>/projects/<project name>/fastq' instead of
                            streaming them for the goals 'filter', 'match'
                            and 'matchlr'.
 -ll                        Download fastq/fastas from URLs to '<base
                            dir>/fastq' instead of streaming them for the
                            goals 'filter', 'match' and 'matchlr'.
 -m <fqmap>                 Mapping file with a list of fastq/fasta files
                            to be processed via the goals 'filter',
                            'match' or 'matchlr'. Each line of the file
                            must have the format '<key> <URL or path to
                            fastq/fasta file>'.
 -r <path>                  Common store folder for filtered fastq/fasta
                            files and result files created via the goals
                            'filter', 'match' or 'matchlr'. The defaults
                            are '<base dir>/projects/<project name>/fastq'
                            and '<base dir>/projects/<project name>/csv',
                            respectively.
 -t <target>                Generation target ('make', 'clean', 'cleanall'
                            or 'cleantotal'). The default is 'make'.
 -tx <taxids>               List of tax ids separated by ',' (but no
                            blanks) for the goal 'db2fastq/fasta'. A tax
                            id may have the suffix '+', which means that
                            taxonomic descendants from the project's
                            database will be included. It can
                            alternatively be set via the configuration
                            parameter 'taxid'.
 -v                         Print version.
```

Genestrip follows a goal-oriented approach in order to create any result file (in similarity to  [make](https://pubs.opengroup.org/onlinepubs/9699919799/utilities/make.html)). Goals are executed in a lazy manner, i.e. a file is only (re-)generated, if it is missing at its designated place in the `<base dir>` folder or any of its subfolders.

Most user-related goals are project-oriented. This means that a database project must exist for the goal to be executable. The goals `match`, `matchlr` and `filter` refer to fastq files. This means that they can only be executed if fastq files are given via the `-f` or `-m` option. 

Genestrip supports matching of *k*-mers from multiple fastq files in batches: For this purpose you may create a mapping file with one line per fastq file to be processed. Each line should have the following form:
```
<key> <path_or_URL_to_fastq_file>
```
If several fastq files in the mapping file have the same `<key>`, then the matching results of these files will be merged. 
A resulting CSV file named `<project_name>_imatch_<key>.csv` will be put under `<base dir>/projects/<project_name>/csv` unless specified otherwise via the `-r` option. 
If `<path_or_URL_to_fastq_file>` is a file name without a path prefix, the file is assumed to be located in `<base dir>/projects/<project_name>/fastq` or otherwise in `<base dir>/fastq`.

[Glob patterns](https://docs.oracle.com/javase/tutorial/essential/io/fileOps.html#glob) may be used for all file names (i.e. the last component of a file path) in `<path_or_URL_to_fastq_file>`:
If the glob pattern matches a file from one of the above directories, then *all* matching files from that directory will be added to the joint analysis. 

If `<path_or_URL_to_fastq_file>` is a URL then the fastq file will be streamed or downloaded depending on the command line options `-l` or `-ll` (see Section [Reading, streaming and downloading fastq files](#reading-streaming-and-downloading-fastq-files)).

Fastq files and fasta files may be g-zipped or not. Genestrip will automatically recognize g-zipped files via the suffixes `.gz` and `.gzip`.

Some named goals are for internal purposes only. In principle, they could be run directly by users but rather serve the generation process of databases or they exist for experimental reasons.

[**This is a list of all goals.**](Goals.md)

Many goals depend on other goals. E.g., the `dbinfo` goal requires the corresponding database to exist and so, it will trigger the execution of the ``db`` goal in case the corresponding database is missing and so on. 

The following goal graph depicts the goals' dependencies (without the trivial goal `setup` because of too many edges).
`o:...` are goals whose result is an object in memory. `f:...` are file goals that produce one or more files as a result. `d:...` are download goals - they download files from a source and store them locally for further processing.
<p align="center">
  <img src="GoalGraph.svg" width="1400"/>
</p>

### Reading, streaming and downloading fastq files

Regarding analysis, fastq files will processed in one of the following ways:
1. Reading from the file system: This happens if a *file path* is given after the `-f` option.
1. *Streaming* from the network: This happens if a *URL* is given after the `-f` option. (The corresponding fastq file will not be downloaded to the file system then.)
1. *Downloading* from the network: This happens if a *URL* is given after the `-f` option *and if the option `-l` or `-ll`* is given, respectively. The corresponding fastq file be downloaded if not yet present. Afterwards, the downloaded file will be processed from the file system.

A comma-separated list of file paths or URLs or both may be put after `-f` without blanks. In this case, related fastq files will be analyzed together and the results will be merged.

Unless a key is given via `-k`, a resulting CSV-file will be named after the first file path or URL as given via `-f`.
Otherwise the name of key will be used for it. E.g.:
```
sh ./bin/genestrip.sh human_virus match -k mykey -f ./data/projects/human_virus/fastq/sample.fastq.gz
```
will result in the CSV file `./data/projects/human_virus/csv/human_virus_match_mykey.csv`.

In order to run the goals `match` or `matchlr` a project context is not strictly needed, when a database file is given via the option `-db`. 
E.g., the following command works with an arbitrary project name (here `someprojectname`):
```
sh ./bin/genestrip.sh someprojectname match -r . -k mysample -f ./data/projects/human_virus/fastq/sample.fastq.gz -db ./data/projects/human_virus/db/human_virus_db.zip
```
and produces the result file `./someprojectname_match_mysample.csv`.

### Targets

Genestrip supports three targets for each goal, namely `make`, `clean`, `cleanall` and `cleantotal`:

- `make` is the default target. It executes a given goal as explained before and creates the files associated with the goal in a lazy manner. If the corresponding files already exist, then `make` does nothing.
- `clean` *deletes* all files associated with the given goal, but it does not delete any files of goals that the given goal depends on.
- `cleanall` does the same as `clean`, but it *also recursively deletes* any files of goals that the given goal depends on. However, the recursion and deletion is stopped at [goals not allowing a recursive `clean`](Goals.md).
- `cleantotal` does the same as `cleanall`. However, the recursion is *not* stopped at any dependency.

### Configuration parameters

An optional configuration properties file `config.properties` may be put under `<base dir>`.
Entries per line should have the form
```
<key>=<value>
```
[**This is a list of all configuration parameters**](ConfigParams.md)

An optional configuration properties file `config.properties` may also be put under the projects folder `<base dir>/projects`. Its entries apply to *all* projects and override entries from the level `<base dir>`.

An optional configuration properties file `config.properties` may also be put under the project folder `<base dir>/projects/<project_name>`. Configuration entries from the project level override entries from the levels `<base dir>/projects` and `<base dir>`.

Moreover, configuration parameters may be set on the command line like this:
```
-C <key>=<value>
```
They have the highest priority.

### Additional fasta files

The following configuration files exclusively affect the generation of databases via the goals `db` and `index`.

#### Manually adding fasta files

In some cases you may want to add *k*-mers of genomes to your database, where the genomes are not part of the [RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/) (or Genbank). Genestrip supports this via an optional text file `additional.txt` under `<base dir>/projects/<project_name>`.
The file should contain one line for each additional genome file. (The genome file must be in fasta format and may be g-zipped or not.)
The line format is
```
<taxid> <path_to_fasta_file>
```
where `<taxid>` is the (unique) tax id associated with the file's genomic data. (Multiple tax ids per fasta file are not supported in this context.) 
If `<path_to_fastq_file>` is a file name without a path prefix, then the file is assumed to be located in `<base dir>/projects/<project_name>/fasta`. If not found there,
the directory `<base dir>/common/fasta` will be checked as a secondary location.

This adding of fasta files can also be used to *just* correct the least common ancestor of *k*-mers in the resulting database since the added fasta files will be automatically used during the update phase of the ``db`` goal. E.g., to correct the least common ancestor of *k*-mers occurring in a purely `protozoa`n database *but also* in the human genome, one may simple add
```
9606 <path_to_human_genome_fasta_file>
```
to `additional.txt` where `<path_to_human_genome_fasta_file>` points to the [human genome fasta file](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/9606/). (Note that for this purpose, ``9606`` *must not* occur in `taxids.txt`, since otherwise all *k*-mers from the human genome would be included in a `protozoa`n database.)

#### Isolates

Isolates of an organism, for instance the reads of many isolates of one species, can be hooked in below a taxon of the database with lines
```
<id>?<taxid> <path_to_fastq_or_fasta_file>
```
Below the taxon `<taxid>` (the hook), Genestrip adds one node of rank `ISOLATES` and below it one `GENOME` node per isolate, named `<id>`. Lines with the same `<id>` below the same hook belong to the same isolate, such as the two files of paired reads. Without an `<id>`, each file is an isolate of its own.

The update moves the *k*-mers that the isolates share with a genome elsewhere below the hook, such as a reference genome, up to the hook. Genestrip-FT always refines the `ISOLATES` node, whatever `refinementPositions` says, and so groups the isolates by the *k*-mers that remain there.

From a FASTQ file of such a line, a *k*-mer only enters the database if it occurs at least twice in the file. This leaves out most of the *k*-mers made by sequencing errors. It is done by a Bloom filter per file (see `isolateFilterFpp`), sized by `fillsize` and kept in `<project>_isolatefilter.csv` next to the database.

With `ft.isolatesSplit`, Genestrip-FT first moves all other children of the hook below the `ISOLATES` node and keeps at the hook only the *k*-mers that all of them carry; it then refines the `ISOLATES` node with the isolates and the genomes of the hook together, so that each isolate is clustered with its nearest genomes.

#### Automated download of additional fasta files per project

The manually adding of fasta files as described above involves the manual download and positioning in the local file system.
To automate the download, *an extended format for entries in `additional.txt` is also possible*:
```
<taxid> <path_to_fasta_file> <URL_to_fasta_file> [<md5 fingerprint>]
```
The `<md5 fingerprint>` is optional and if given, will be used to ensure consistency of the downloaded file.
E.g., to automate the download of the human genome, the following entry will suffice:
```
9606 GCA_000001405.29_GRCh38.p14_genomic.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.29_GRCh38.p14/GCA_000001405.29_GRCh38.p14_genomic.fna.gz 22907ad69ddfae66071bf9cf99b3e8de
```
The corresponding download file will be stored under `<base dir>/projects/<project_name>/fasta`.

#### Automated download of additional fasta files across projects

The automated download from the previous section is unsuitable, if the fasta file is large and is needed in several projects, as it will be downloaded and stored once per project.
To enable an automated download *across projects*, the file `<base dir>/common/fasta/downloads.txt` may be created with the line format:
```
<fasta_file_name> <URL_to_fasta_file> [<md5 fingerprint>]
```
So in this case, if a file named `<fasta_file_name>` cannot be found in `<base dir>/projects/<project_name>/fasta` or `<base dir>/common/fasta`, it will be downloaded
and stored as `<base dir>/common/fasta/<fasta_file_name>`. Afterwards it will be available with regard to entries like
```
<taxid> <fasta_file_name>
```
from a project's `additional.txt` file.

### API-based usage

An API-based invocation of the goals `match` and `filter` is straight-forward: Please check out the test class [`org.metagene.genestrip.APITest`](core/src/test/java/org/metagene/genestrip/APITest.java) in the folder `src/test/java` as a code example.

The [API documentation](https://pfeiferd.github.io/genestrip/javadoc/) covers the modules `base`, `core` and `ft`. It is generated from the sources of the `master` branch on every push.

#### Asking which assemblies are complete

Some work needs to know how finished the assembly behind a genome is -- selecting the genomes that may
carry a phylogenetic topology, for instance, or marking the rest in a drawing. The `assemblymeta` goal
answers that per accession:

```java
import org.metagene.genestrip.goals.refseq.AssemblyMetadataGoal;
import org.metagene.genestrip.refseq.AssemblyInfo;

GSProject project = new GSProject(new GSCommon(baseDir), "my_project");
GSMaker<GSProject> maker = new GSMaker<>(project);

@SuppressWarnings("unchecked")
AssemblyMetadataGoal<GSProject> meta =
        (AssemblyMetadataGoal<GSProject>) maker.getGoal(GSGoalKey.ASSEMBLYMETA);

AssemblyInfo info = meta.getAssemblyInfo("NC_001911.1");
if (info != null && info.isComplete()) {
    // every replicon closed end to end: the genome holds the whole of its organism
}
```

`getAssemblyInfo` makes the goal if it has not been made already, so `get()` need not be called first.
There is a byte-array form, `getAssemblyInfo(byte[] target, int start, int end)`, for code walking a
whole database; the `String` form makes an array per call and is meant for asking about one accession.

An `AssemblyInfo` carries two things. `getKey()` is the key every sequence of that assembly is filed
under, so a chromosome and its plasmids answer with the same key and can be counted as one genome
rather than three. `getLevel()` is the level NCBI records, with `isComplete()` and `isChromosome()` for
the two questions usually asked of it.

**A `null` answer does not mean the genome is incomplete.** It means the accession belongs to no
assembly the goal files, which happens in three quite different cases: the genome is a draft; NCBI has
no assembly report for its assembly, which is what ties an assembly to its sequences (see the goal
`assemblyreports`); or the accession is not genomic at all. Code selecting genomes should read `null` as *not established as
complete* rather than as *established as not complete* -- the first merely passes over a few genomes,
while the second would take drafts for finished genomes.

Which levels the goal can report depends on `refseq.genomesOnly`. Complete assemblies always, since
that is the question asked even when nothing is being filtered; chromosome-level ones only where that
setting admits them or looks for reference genomes, which saves fetching their reports otherwise.
