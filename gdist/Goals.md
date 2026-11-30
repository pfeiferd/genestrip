|Name|User Goal|Description|
|-|-|-|
|`gdlayout`||Read the genomes of the database's data and genome nodes once, count their bases per contig and lay out where each contig starts in its genome: the contigs of a genome in the order of their accessions. For a data node only one genome is laid out: its reference genome according to RefSeq's assembly summary, and where it has none, its longest genome. A complete assembly counts as one genome, chromosomes and plasmids together. No *k*-mers are formed in this pass.|
|`gdpositions`||Read the genomes a second time and record, for every *k*-mer stored at a data or genome node, the part of the genome (out of `gd.bins`) its first base lies in. Only the genomes laid out by `gdlayout` form *k*-mers.|
|`gddb`|X|Add the positions of `gdpositions` to the database file as the entry `gdist.ser`. The database is not built anew; an existing database gets the entry added.|
|`loadgd`||Load the positions of `gddb` from the database file.|
|`gdmatchres`||Match like `match` and record, per read classified at a data or genome node or above one, the part of the genome its most specific *k*-mer lies in.|
|`gdmatch`|X|Write the CSV file of `match` with one more column, `genome distribution`: for a data or genome node with reads, the reads per part of its genome as `[c1,c2,...]`.|
|`gdfttakeover`||Take the positions for the Genestrip-FT database over from the database file of `gddb` if it holds them already, since the FT update keeps every *k*-mer at its store index; otherwise compute them on the database of Genestrip via `gdpositions`.|
|`gdftdb`|X|As `gddb`, for the Genestrip-FT database.|
|`loadgdft`||As `loadgd`, for the Genestrip-FT database.|
|`gdftmatchres`||As `gdmatchres`, with the Genestrip-FT database.|
|`gdftmatch`|X|As `gdmatch`, with the Genestrip-FT database.|
