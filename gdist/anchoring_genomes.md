[comment]: # (Software: genestrip, License: Apache 2.0 subject to “Commons Clause” License Condition v1.0, Licensor: Daniel Pfeifer)

# Anchoring the genomes of a data node (draft)

Not implemented. This note records how the positions of gdist could cover all genomes of a data
node instead of only one.

## Where gdist stands

`gddb` gives each k-mer stored at a data or genome node the part of its genome it lies in, as one
byte per stored k-mer: `0` for no position, `1..gd.bins` for a part, `255` for ambiguous.

- A genome node has one genome, which defines the positions.
- A data node usually has several genomes (`maxGenomesPerTaxid` is 2, 5 or 50 in our projects). Only
  one defines positions: the reference genome, or the longest where there is none. k-mers of the data node that are not in it get none and are left
  out of the histograms.

The positions are determined in two passes over the genomes:

1. `gdlayout` counts the bases per contig and lays out each genome: its contigs in the order of
   their accessions, each with its offset. The contigs of an assembly are spread over the release files
   and so over the reading threads, which is why the offsets do not follow the reading order.
2. `gdpositions` reads the genomes again. A k-mer starting at base `i` of a contig lies at position
   `offset + i` of its genome, which falls in part `position · bins / length`.

## The idea

Let `g1` be the genome that defines the positions and `g2` another genome of the same data node. A
k-mer `k` that both share is an anchor: it lies at position `a` in `g1` and at `b` in `g2`. A k-mer
`k'` that only `g2` has, at position `b'`, is then placed at `a + (b' - b)`, measured from the nearest
anchor. All genomes of the data node would contribute again.

The anchors can be told from the store alone: a k-mer stored at the data node that already has a part
after pass 2 is in `g1`.

## The length of the parts

The parts are fixed by `|g1|`. Where `g2` extends beyond `g1`, before its first or after its last
anchor, the combined genome is longer than `g1`, and the parts of `g1` would have to be reassigned.

Proposal: give `g1` only half of the parts at first, for example 128, and keep the rest free on
both sides, for example 63 before and 63 after. A k-mer of `g2` beyond the ends of `g1` is extrapolated
into the free parts, as far as needed. The parts of `g1` never change.

To consider:

- This helps at the ends only. An insertion of `g2` within `g1` has no room between two parts. It
  gets the part of its nearest anchor and moves nothing.
- With circular genomes the start is arbitrary. What `g2` has "beyond the end" of `g1` is often the
  beginning on the other side, and would then fill the free parts instead of meeting the anchors there.
- `g1` gets half the resolution: 128 parts instead of up to 254.

## Orientation

Whether `a + (b' - b)` or `a - (b' - b)` applies depends on whether the contig of `g2` runs the same
way as `g1` or reverse complemented. Since the store holds canonical k-mers, this cannot be seen from
one anchor. It can be read from two: if their parts grow with the index in the contig of `g2`, the
contig runs the same way. Within the distance of one part, the nearest anchor's part is right whatever
the orientation; extrapolating further, into the free parts for instance, needs it.

A contig with a single anchor has no orientation. Its k-mers could take that anchor's part where they
are close to it and stay without a position otherwise.

## When the anchors are known

When pass 2 reads a contig of `g2`, the anchors in it may have no part yet: the contigs of `g1` are
spread over the files and threads like any other, and the part of an anchor is only set when `g1`'s
contig holding it is read. Two ways out:

- A third pass over the genomes other than `g1`. After pass 2 all anchors are known, so each contig of
  `g2` can be placed by its own anchors. This costs another reading of those genomes.
- Pass 2 keeps, for every contig of a genome other than `g1`, the store indexes of its k-mers and
  places them once the pass is done. This needs no third reading, but about 8 bytes per k-mer of all
  those genomes.

## Conflicts

A k-mer that two genomes other than `g1` place in different parts becomes ambiguous, as a k-mer at two
places of one genome does now. Neighbouring parts could be tolerated, since the placing is approximate.

## Open

- Free parts at the ends, or only the nearest anchor's part without extrapolation?
- Third pass, or keeping the k-mers of the other genomes during pass 2?
- What to do with contigs of one anchor, and with contigs without any (such as a plasmid `g1` lacks).
- Whether conflicts between neighbouring parts count as ambiguous.
