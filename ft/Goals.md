|Name|User Goal|Description|
|-|-|-|
|`ftgenall`|X|Generate the *k*-mer matching database and the filtering database according to Genestrip's `genall` and additionally the Genestrip-FT database with respect to the given project.|
|`ftsetup`||Create additional folders in `<base dir>/<project>` like `tex`.|
|`dendrogram`||Generate the dendrograms from *k*-mer intersection counts using agglomerative clustering.|
|`dendrolatex`|X|Generate LaTeX extracts for depicting the dendrograms from `dendrogram`.|
|`kmerindexbloom`||Store which *k*-mers belongs to which species for all *k*-mers under the rank genus (and potentially other ranks depending on configuration) in a Bloom filter.|
|`kmerindexbits`||With `ft.kmerIndexBits`: record which child subtrees carry each *k*-mer at a node being refined, exactly, in bit vectors laid out by the *k*-mers' positions in the store, in place of the Bloom filter of `kmerindexbloom`.|
|`storekmerindexbits`||With `ft.kmerIndexBits`: store the *k*-mer index bits of `kmerindexbits`. They belong to the positions of the database's store: made for another database, they are refused when loaded.|
|`loadkmerindexbits`||With `ft.kmerIndexBits`: load the *k*-mer index bits stored by `storekmerindexbits`.|
|`kmerindexsize`||Estimate how many entries the `kmerindexbloom` filter will hold, by reading the sequences once and sketching the (*k*-mer, genome) pairs with HyperLogLog. Only made when `kmerIndexSizing` asks for that estimate.|
|`intersectcount`||Count the number of joint *k*-mers between any two species per genus rank (and potentially other ranks depending on configuration).|
|`intersectcsv`|X|Save the number of joint *k*-mers between any two species per genus rank (and potentially other ranks depending on configuration) to CSV files along with resulting Jaccard-indices.|
|`branchhisto`||Compute, per tree node with refined *k*-mers, a histogram over the branching degrees of its *k*-mers, i.e. how many *k*-mers occur in exactly 1, 2, ... of the node's child subtrees (plus the trailing OTHER bucket as an additional child).|
|`branchhistocsv`|X|Write the branching-degree histograms from `branchhisto` to a CSV file, one row per tree node.|
|`branchhistorankcsv`|X|Aggregate the branching-degree histograms from `branchhisto` by taxonomic rank, one row per rank. Each node is turned into a relative branching-degree distribution (summing to one, excluding the OTHER column); for each branching degree from 1 up to 10, the mean, standard deviation, median and q1/q3 quartiles of that relative value across the rank's nodes are written as columns named `<degree>-avg`, `<degree>-stddev`, `<degree>-q1`, `<degree>-median`, `<degree>-q3`. Each row also starts with two summary blocks of the same five statistics: `childdeg-*` over the node's number of children in the database's taxonomy tree, and `kmerdeg-*` over the k-mer-weighted mean branching degree of the node (both excluding the OTHER column). Written to a CSV file.|
|`loadkmerindex`||Load the Bloom filter computed via the goal `kmerindexbloom`.|
|`storekmerindex`||Store the Bloom filter computed via the goal `kmerindexbloom`.|
|`ftupdatedb`||Update the database by integrating the refined taxonomy tree and reassigning *k*-mers under the genus ranks accordingly.|
|`ftisolatesextract`||With `ft.isolatesSplit`: extract, as `extractrefseqfasta` does, the contigs of the genomes below the hooks of isolates (lines `<id>?<taxid>` of `additional.txt`), but not the isolates themselves.|
|`ftisolatesextractcsv`||With `ft.isolatesSplit`: list the contigs of `ftisolatesextract` with their tax ids, as `extractrefseqcsv` does.|
|`ftisolatefilters`||With `ft.isolatesSplit`: find, for every hook of isolates, the *k*-mers all children of the hook carry, each isolate counting as a child of its own, without the database. The children are read by the files of their genomes (the isolates' own files and those of `ftisolatesextract`); each thread takes child after child and keeps the *k*-mers all its children so far carry in a Bloom filter: a *k*-mer of the current child that the old filter holds goes into a new one, which takes the old one's place (`ft.isolatesSplitFpp`). The last filter of each thread is written, per hook, to a zip file.|
|`ftisolatesplit`||With `ft.isolatesSplit`: move all other children of every hook of isolates below its node of isolates (rank `ISOLATES`), beside the isolates, and of the *k*-mers at the hook keep there only those every filter of `ftisolatefilters` holds, those all children carry; the others go to the node of isolates. The hook then has that node as its only child, and FT refines it with the rest, clustering each isolate with the genomes of the hook. The goals of FT work on this database instead of the one of `loaddb`.|
|`ftdb`|X|Store the updated database.|
|`ftdbinfo`|X|Write information on the updated database content to a CSV file.|
|`loadftdb`||Load the updated database.|
|`allinonelatex`|X|Merge a project's LaTeX extracts from `dendrolatex` into one LaTeX document.|
|`ftmatchmap`||Reduce the fastq map to the keys whose CSV file of `ftmatch` is missing, so that `ftmatchres` matches only these.|
|`ftmatchres`||Analyze fastq files according to Genestrip's `matchres` but with a Genestrip-FT database instead.|
|`ftmatch`|X|Analyze fastq files according to Genestrip's `match` but with a Genestrip-FT database instead.|
|`ftdb2fastq`|X|Generate fastq files according to Genestrip's `db2fastq` but from a Genestrip-FT database instead.|
|`ftclear`|X|Same as goal `clear`, but also clears `tex` the folder.|
|`ftsvgtaxtree`|X|Same as `svgtaxtree` but for an FT database.|
|`dbqualsize`||Estimate how many distinct (*k*-mer, leaf) pairs `dbqualcounts` will produce, by reading the sequences once and sketching them with HyperLogLog. Only made when `ft.dbQualityFilterSizing` asks for that estimate; it sizes the filter `dbqualcounts` deduplicates through, which the conservative bound cannot do for a database whose *k*-mers sit at one high node.|
|`ftqualsize`||Same as `dbqualsize` but for an FT database.|
|`dbqualcounts`||Counts the *k*-mers per taxid directly from the underlying genomic files given a corresponding *k*-mer is in the database at all.|
|`ftqualcounts`||Same as `dbqualcounts` but for an FT database.|
|`dbquality`|X|Write the per-taxid quality metrics (tp, tp+fp, tp+fn, precision and recall) derived from `dbqualcounts` to a CSV file.|
|`ftquality`|X|Same as `dbquality` but for an FT database, i.e. derived from `ftqualcounts`.|
