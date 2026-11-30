|Name|Type|Value Range|Default|Description|For Goals|
|-|-|-|-|-|-|
|`gd.bins`|int|[1, 254]|`240`|The number of equal parts a genome is divided into for the histograms of `gdmatch`. A *k*-mer's part is stored in one byte per stored *k*-mer, which holds up to 254 parts. The default 240 is close to that and divides into 120, 80, 60, 48, 40, 30, 24, 20, 16, 15, 12, 10, 8, 6, 5, 4, 3 or 2 parts, so the histograms can be coarsened evenly. Changing it needs `gddb` to run again.|`gdpositions`, `gddb`, `gdfttakeover`, `gdftdb`|
