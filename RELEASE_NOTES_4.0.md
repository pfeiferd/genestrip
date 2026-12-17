# Genestrip 4.0

Changes since version 3.0.

* **Genestrip-FT: refinement of a database's taxonomy.** The module `ft` adds nodes between a
  genus and its species, clusters the species by the *k*-mers each pair has in common and pushes
  the *k*-mers that the lowest common ancestor update left at the genus down to the added nodes.
  It grew from 3 goals in version 3.0 to 29, among them `ftdb`, `ftupdatedb`, `ftmatch`, `ftdbinfo`,
  `dendrogram`, `dendrolatex`, `intersectcount`, `intersectcsv`, `kmerindexsize`, `kmerindexbloom`
  and `branchhistocsv`. See [`ft/README.md`](ft/README.md).
* **The radix store is the default *k*-mer store.** `useRadixStore` is gone, and the sorted array
  of earlier versions is now the option `sortedArrayStore`. An entry is a single 64-bit word that
  holds the *k*-mer, its taxon index and the visited mark, so no parallel arrays are needed. Lookups
  are about three times as fast where the Bloom filter does not answer them first, and a database may
  hold 262,144 distinct taxa instead of 65,535.
* **`refseq.genomesOnly` replaces the boolean `refseq.completeGenomesOnly`.** It takes `off`, `complete`,
  `chromosome`, `refOnly` or `completeOrRef` and thus states which assemblies may enter: by how finished
  they are, by NCBI's mark as reference genome, or both. It only filters. Which of the admitted genomes
  `maxGenomesPerTaxid` lets in first is decided by two separate keys: `refseq.preferReference` keeps a
  place for the reference genome, and `refseq.preferComplete` fills the places with complete genomes
  before the rest. The new goal `assemblymeta` is what all of this rests on: it ties each sequence of
  the release to its assembly and to that assembly's level, reading which sequences make up an
  assembly off NCBI's assembly reports, which the new goal `assemblyreports` fetches once into the
  common RefSeq directory, only those of the project's taxa. RefSeq's assembly summary, which NCBI
  does not version, is fetched by the goal `refseqrelease` together with the release number, so that
  a new release brings a new summary, as it brings a new catalog.
* **`refseq.updateScope` states which contigs of the RefSeq release the lowest common ancestor
  update takes into account**, with the values `all`, `ownTaxaOnly`, `otherTaxaOnly` and
  `allButExcluded`. It restricts the release alone: the fasta files a project supplies itself always
  take part in the update. The boolean `minUpdate` and `refseq.updateWithCompleteGenomesOnly` are
  gone.
* **Adapter *k*-mers are left out of a database**, as dusty ones are, whatever genome also carries them.
  The files are named by the new key `adapterFastas`, by default `UniVec_adapters.fa`, the adapters and
  primers of NCBI's UniVec_Core, and `Porechop_adapters.fa`, the adapters and barcodes of Oxford
  Nanopore's kits taken from the tool Porechop and shipped with Genestrip. The new goal `adapterfasta`
  provides both. Further files can be named in `additional.txt`, with `adapter` in place of the tax id,
  and single entries can be switched off by name with `adapterExcludes`.
* **The new goal `primer` of the module gdist writes PCR primer pairs** for the tax ids `db2fastq` takes, `primerCount` per
  tax id (10 by default). The genomes of the tax id are searched for *k*-mers the database files at it,
  and these are paired as forward and reverse primers with an amplicon between `primerMinAmplicon` and
  `primerMaxAmplicon` bases. Primers are rated by GC content, 3' GC clamp, base runs, dinucleotide
  repeats and self-complementarity, pairs also by their difference in melting temperature, their
  pairing with each other and, counted in a second pass over the genomes, the extra sites of their
  primers and the off-target products these would yield. The same pass searches the other genomes the
  database's update read for sites where a primer could bind despite mismatches - its 3' end exact,
  `primerThreePrimeAnchor` bases, and at most `primerMaxMismatches` in all - and for the products the
  pair would yield there.
* **`match` matches only the keys of a fastq map whose CSV file is missing.** Before, one missing
  file had every key of the map matched anew. The new goal `matchmap` reduces the map for `matchres`,
  and only the files of these keys are downloaded; likewise `matchlrmap`, `ftmatchmap`, `gdmatchmap`
  and `gdftmatchmap`.
* **`kMerSampling` enters one *k*-mer in *n*.** A *k*-mer is selected by its bases and not by its
  position, so a *k*-mer is kept in every genome it occurs in or in none of them. That is what keeps
  the tax id of a stored *k*-mer right, and it yields a smaller database over the same genomes and the
  same taxonomy.
* **`strictConfigCheck` refuses an unknown key, and a value its key cannot take**, instead of warning
  and carrying on with the key's default, which is what long-running goals need. A key that belongs to
  another goal stays a warning, since one `config.properties` serves every goal of a project.
* **`kmerrankstats` and `kmerrankstatscsv` report where a species' *k*-mers ended up.** For each
  species they count the taxonomic rank at which each of its *k*-mers was stored, and the CSV
  summarizes that over the intervals `above phylum`, `phylum to genus`, `genus to species` and
  `species and below`.
* **`parallelDbMatching` lets several matching runs share one loaded database.** A run then counts
  its distinct matched *k*-mers in a bit vector of its own instead of marking them inside the
  database, which costs one bit per stored *k*-mer per run. Further new keys are `foldTaxaBelow`,
  which files a genome at a chosen rank and drops the taxa in between, `refseq.assemblyAccessionsOnly` and
  `refseq.updateWithAssemblyAccessionsOnly` for the accession prefixes a fill and an update consider,
  and `bloomFilterSizing` for the count that sizes the temporary filter of `tempindex`.
* **The Kraken integration is removed.** The keys `krakenBin`, `krakenDB` and `krakenExecExpr` and the
  goals `krakencount` and `krakenres` are gone; comparisons with Kraken are made outside of Genestrip.
* **Removed configuration keys and what takes their place.** `stepSize` is replaced by
  `kMerSampling`, which stores one *k*-mer in *n* as `stepSize` did but picks it by its bases instead
  of its position. `countUniqueKMers` is gone because unique *k*-mer counting is no longer optional:
  the radix store's entry carries the visited mark, so it needs no structure of its own.
  `classifyReads` is gone as well, since a matching run always classifies reads now, and
  `minKMersForClass`, `maxReadTaxErrorCount` and `maxReadClassErrorCount` govern how it does so.
  `maxKMersPerTaxid`, which capped the *k*-mers stored per tax id, and `maxKMerResCounts`, which
  reported the most frequent *k*-mer counts per tax id, have no successor; database size is controlled
  through `maxGenomesPerTaxid` with `maxPerTaxidRank` and through `kMerSampling` instead. A
  `config.properties` that still sets any of these is reported as an unknown key, which ends the run
  if `strictConfigCheck` is on and is a warning leaving the setting without effect if it is off.
* **Renamed and merged configuration keys.** Unlike the removed keys above, these end the run with
  their replacement named, whatever `strictConfigCheck` says.
  * `refSeq.limitForGenbankAccess`, `refSeq.limitForGenbankRank` and `reqseq.extract.gzip` are now
    `refseq.limitForGenbankAccess`, `refseq.limitForGenbankRank` and `refseq.extract.gzip`, like
    every other key of the RefSeq.
  * `posRatioFilter` is merged into `minPosCountFilter`, which now takes a ratio below 1 and a count
    from 1 up, as `maxReadTaxErrorCount` does. The former `minPosCountFilter=0` with
    `posRatioFilter=r` is `minPosCountFilter=r`.
  * `svgKmerNodeIndentFactor` is now `svgNodeIndentFactor`, and `svgDistanceIndent=true` is
    `svgNodeIndentBasis=distance`.
  * `ft.tikzScaleFactor` is gone: it scaled the same coordinates as `ft.xFactorLatex` and
    `ft.yFactorLatex`, so multiply both by it instead.
* **The Genbank selection separates filter and order as well.** `genbank.fastaQualities` and
  `genbank.referenceOnly` only filter. Which qualifying files `genbank.maxPerTaxid` keeps is decided by
  `genbank.preferComplete`, on by default, which keeps the better quality levels first as before, and
  the new `genbank.preferReference`, which keeps the reference genome first.
