# @fishka/seqalgo

Part of [fishka.bio](https://fishka.bio) — free browser-based bioinformatics tools.

Sequence algorithms for browser and Node bioinformatics apps. It is the
algorithmic companion to [`@fishka/seqio`](https://www.npmjs.com/package/@fishka/seqio):
`seqio` reads and writes sequence files, `seqalgo` analyses the sequences.

Current API:

- **Needleman-Wunsch global alignment** with EDNAFULL scoring and IUPAC
  ambiguity-code support. Scores match EMBOSS `needle`.
- **Sequence utilities**: gap removal/counting and IUPAC-aware reverse
  complement. Motif search: `findMotif` over nucleotides (IUPAC codes, U read as
  T, the reverse-complement strand, up to `maxMismatches` positions off),
  `findPeptideMotif` over protein (X for any residue). Composition: whether letters
  are DNA, RNA or protein (`detectSequenceType`), and `gcContent`.
- **Stop codons**: `hasStopCodon` in one, three or six frames, by any NCBI code.
- **Quality**: modified Mott and sliding-window trim ranges, and `summarizeQuality`
  (mean, median, Q20/Q30 bases, the longest Q20 run), and `meanReadQuality`, the mean by error probabilities reads are
  filtered by.
- **Alignment utilities**: coordinate conversion, gap-column cleanup, pairwise
  alignment combination, and gap-filled transforms.
- **Chromatogram utilities**: reverse-complement traces and inject alignment
  gaps into chromatograms.
- **Pileup**: place many reads on one short reference, stack them into columns,
  and read verdicts off those columns (coverage, consensus with IUPAC ambiguity,
  frequency-threshold variant calling). Reads can come from the built-in aligner
  or already placed by a mapper — `placeFromCigar` turns SAM/BAM start
  positions and CIGARs into the same column block, reconciling insertions across
  reads. A read's row is kept on its own stretch (`start`, `gapped`), so it costs
  its own length and not the reference's; `fullRow` writes it as wide as the block.
- **Differences**: `readDifferences` lists how one read differs from the reference,
  bases lost or gained together as one; `countDifferences` does it for a whole
  block, with the reads that show each difference and the depth, by strand.
- **Consensus**: two callers over the same block. `buildConsensus` is the
  frequency vote a deep pileup wants; `buildBayesianConsensus` weighs every read
  by its own phred score with the reference as a prior, so one clean read
  outweighs two doubtful ones — the right answer for capillary work — and
  reports a confidence per column.
- **MSA row model**: `GapMap` keeps where the residues of an alignment row sit
  among the columns — as sorted residue blocks — while the residues themselves
  stay untouched. Column ↔ residue lookups, a visitor over the blocks of a
  column window, and conversion from and to a gapped string
  (`gappedRowFromString`, `gappedRowToString`). Edits that cannot touch a residue: gaps
  put in and taken out (`insertRowGaps`, `removeRowGaps`, `removeAllRowGaps`),
  residues moved among them (`shiftRowResidues`, `roomToShift`), columns taken out
  (`emptyColumns`, `removeRowColumns`), ends trimmed (`trimRow`), the row reversed
  (`reverseRow`), a window laid out anew (`rowWindow`, `replaceRowWindow`).
- **MSA column profile**: `countColumns` counts what every column of an
  alignment holds; `summarizeColumns` reads the counts as nucleotides or as
  protein — the consensus symbol (an ambiguity code where residues tie), the
  rows that hold it, and an entropy-based conservation score per column;
  `thresholdConsensus` writes the consensus as a sequence at a threshold.
- **Distances and tree building**: `pairwiseDistances` measures every two rows
  of an alignment — p-distance, Jukes–Cantor or Poisson, with pairwise deletion
  of gaps and ambiguity codes — and refuses a pair that has no distance instead
  of inventing one (`DistanceError`); `neighborJoining` and `upgma` build a tree
  from a distance matrix, its leaves numbered by the rows of the matrix.
  `pairwiseIdentity` and `identityTo` count how alike two rows are — matches,
  compared columns, columns either covers — for every pair, or against one row,
  with an answer for every pair.
- **Phylogenetic trees**: operations over a tree as the tree readers of
  `@fishka/seqio` return it. Nodes get ids that every operation keeps
  (`numberTree`); `ladderizeTree` and `rotateTreeNode` reorder; `rerootTree`,
  `rerootTreeAtNode` and `midpointRootTree` move the root, taking branch lengths,
  branch comments and support values along with the branches that turn
  (`isSupportLabel` tells a support value from a name the way they do);
  `pruneTree` cuts the tree down to chosen leaves; `matchTreeLeaves` pairs leaves
  with alignment rows by name. Trees are immutable: an operation returns a new
  root that shares what it did not touch.

Planned: mutation classification, consensus calling, heteroplasmy detection.

## Install

```sh
npm install @fishka/seqalgo
```

## Needleman-Wunsch

```ts
import { needleAlign } from '@fishka/seqalgo';

const result = needleAlign('GATCACAGGT', 'GATCAGGT');

result.seqA; // aligned reference: "GATCACAGGT"
result.seqB; // aligned read:      "GAT--CAGGT"
result.score; // EMBOSS-equivalent score
```

```ts
needleAlign(ref, read, {
  gapOpen: 10,
  gapExtend: 0.5,
  gapAnchor: '5-prime',
});
```

`neutralN: true` scores an `N` as 0 against anything instead of EDNAFULL's -2, for reads where an `N` means
"not known".

`gapAnchor` only affects where equally-scoring indels land inside
homopolymer/repeat tracts:

- `'5-prime'` (default) matches EMBOSS `needle` tie-breaking.
- `'3-prime'` right-anchors gaps for ISFG forensic mtDNA notation.

## Sequence and quality helpers

```ts
import {
  detectSequenceType,
  gcContent,
  hasStopCodon,
  mottTrim,
  reverseComplement,
  slidingWindowTrim,
  summarizeQuality,
} from '@fishka/seqalgo';

reverseComplement('ACGTRY'); // "RYACGT"
detectSequenceType('MKLVINGK'); // "protein"
gcContent('GGCA'); // 0.75
hasStopCodon('GTAAG', { frames: 3 }); // true

mottTrim([8, 12, 30, 31, 29, 10], { cutoff: 20 }); // { start, end }
slidingWindowTrim([8, 12, 30, 31, 29, 10], { threshold: 20, windowSize: 3 });
summarizeQuality([10, 20, 30, 40]); // { count: 4, mean: 25, median: 25, q20: 3, q30: 2, longestQ20Run: 3 }
```

## Alignment and chromatogram helpers

```ts
import {
  applyAlignmentGapsToChromatogram,
  combineAlignments,
  removeColumnsOfGaps,
  reverseComplementChromatogram,
} from '@fishka/seqalgo';

const cleaned = removeColumnsOfGaps(['A-C-', '--C-']);
const combined = combineAlignments(pairwiseAlignments);
const rc = reverseComplementChromatogram(chromatogram);
const gappedTrace = applyAlignmentGapsToChromatogram(rc, 'AC-GT');
```

Subpath imports are available for `@fishka/seqalgo/needle`,
`@fishka/seqalgo/sequence`, and `@fishka/seqalgo/alignment`.

## License

Apache-2.0
