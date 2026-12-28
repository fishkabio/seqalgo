/**
 * Types for the "many reads on one short reference" pipeline: place reads on a reference, stack them
 * into columns, then read verdicts (variants, consensus) off those columns.
 *
 * The pipeline is deliberately source-agnostic. A read is a sequence with a stable id — where it came
 * from (a Sanger trace, a FASTA record, a short NGS read) never enters the algorithms; only its
 * geometry does. Per-read evidence that only some sources carry (a chromatogram's secondary-peak
 * height, a Phred score) stays with the caller and is layered on top of these results.
 */

import { Sequence } from '../alignment/types';

/** An input read: a named sequence carrying a stable id, so it survives (re)alignment. */
export interface ReadSequence extends Sequence {
  /** Stable per-read identifier, preserved on the placed result. */
  id: string;
}

/**
 * One row of an alignment block, kept on its own stretch: from its first base to its last. Every column
 * outside it is padding — the row is not there — so a read costs its own length and not the reference's.
 *
 * `gapped` starts and ends on a base; a row without a base is `{ start: 0, gapped: '' }`. `fullRow` gives
 * the row as wide as the block.
 */
export interface RowStretch {
  /** The column of the first base. */
  start: number;
  /** The bases with the gaps between them, one character per column. */
  gapped: string;
}

/** A read placed on the reference: its row in the alignment block, plus how it got there. */
export interface PlacedRead extends RowStretch {
  /** Stable per-read identifier, the one the read came with. */
  id: string;
  name: string;
  /** True when the read was reverse complemented to match the reference orientation. */
  isReverseComplement: boolean;
  /** Alignment score of the orientation that was kept (EMBOSS/EDNAFULL scale). */
  score: number;
}

/**
 * A reference with every read placed on it, all sharing one column coordinate: `reference.sequence[col]`
 * and `reads[i].gapped[col - reads[i].start]` describe the same alignment column. The reference is
 * gapped and as wide as the block.
 */
export interface ReferenceAlignment {
  reference: Sequence;
  reads: PlacedRead[];
}

/** One column of the stacked alignment: what the reference says there, and what the reads say. */
export interface PileupColumn {
  /** 0-based alignment column — indexes every gapped row of the {@link ReferenceAlignment}. */
  col: number;
  /** Reference character; '-' in a column that exists only because some read carries an insertion. */
  refBase: string;
  /** 1-based reference residue number; null in an insertion column (no reference base there). */
  refPos: number | null;
  /**
   * The column lies within the reference's BOUNDING INTERVAL — from its first base to its last. Note
   * that this interval is not gap-free: a genuine insertion between two reference residues is a gap
   * column inside it, and is deliberately included.
   *
   * False only in the flanking columns a read opened by running PAST an end of the reference. Those
   * bases were sequenced, but they are not part of the target: reading them as insertions would turn
   * "this read is longer than the amplicon" into hundreds of variant calls. Everything that judges
   * reads against the reference — variants, consensus — is scoped to the columns where this is true.
   *
   * The policy boundary this draws, stated plainly: a real insertion BEFORE the first or AFTER the
   * last reference residue is indistinguishable from a terminal overhang, so it is suppressed along
   * with them. That is the right call for "what does this sample say about this target" — nothing
   * out there has a reference position to be reported against — but it does mean the tool cannot
   * report an insertion hanging off the very end of the reference.
   *
   * A related caveat for anyone extending this: out in the flanks, reads are stacked by DISTANCE
   * FROM THE REFERENCE BOUNDARY, not by any demonstrated homology to each other — nothing aligned
   * them there. Depth and counts in those columns are bookkeeping for drawing, never evidence.
   */
  withinReference: boolean;
  /**
   * Character counts over the reads that span this column, upper-cased. '-' counts reads that span
   * the column but have a gap in it — a deletion, never a read that simply ends before it.
   */
  counts: Readonly<Record<string, number>>;
  /** Reads spanning the column. The denominator for every fraction reported at this column. */
  depth: number;
  /** Reads contributing an actual character here — `depth` minus the deletions. */
  baseDepth: number;
}

/** How an alternative allele diverges from the reference. */
export type VariantKind = 'sub' | 'ins' | 'del';

/** One allele seen in the reads that the reference does not carry. */
export interface Variant {
  col: number;
  /** 1-based reference residue; null for an insertion (it sits between two reference bases). */
  refPos: number | null;
  /** Reference character at the column ('-' for an insertion). */
  refBase: string;
  /** The observed character ('-' for a deletion). */
  altBase: string;
  /** Reads carrying `altBase` at this column. */
  count: number;
  /** Reads spanning the column — {@link PileupColumn.depth}. */
  depth: number;
  /** `count / depth`, 0..1. */
  fraction: number;
  kind: VariantKind;
}

/** Where one read sits on the reference and how well it agrees with it. */
export interface ReadPlacementStats {
  /** Alignment columns the read itself spans, half-open `[start, end)` — what to draw. */
  start: number;
  end: number;
  /**
   * The CO-ALIGNED window, `[overlapStart, overlapEnd)`: the columns where neither side is in its
   * terminal overhang. Every count below is scoped to it. It differs from the read's own span
   * whenever the read runs past the end of the reference — bases out there were sequenced but had
   * nothing to be compared against, and calling them insertions would be a claim nobody made.
   */
  overlapStart: number;
  overlapEnd: number;
  /** 1-based reference residues the overlap covers (inclusive); null when it covers none. */
  refStart: number | null;
  refEnd: number | null;
  /** IUPAC-compatible columns, incompatible columns, and the two indel kinds, within the overlap. */
  matches: number;
  mismatches: number;
  insertions: number;
  deletions: number;
  /** `matches` over every aligned column in the overlap, 0..1 — indels count against it too. */
  identity: number;
  /** Reference residues inside the overlap, over the full reference length, 0..1. */
  coverage: number;
  /** Read bases hanging off each end of the reference — reported, never counted as disagreement. */
  overhangStart: number;
  overhangEnd: number;
}

/**
 * A gapped reference prepared for measuring reads against it: see `frameReference`. It may hold only a part
 * of the reference, and the numbers are still those of the whole one.
 */
export interface ReferenceFrame {
  /** The reference over the columns from {@link from} on. */
  readonly gapped: string;
  readonly from: number;
  /** Residues of the reference before each column of {@link gapped}, and after its last one. */
  readonly residuesUpTo: Int32Array;
  /** The columns from the first residue of the reference to its last, `[start, end)`. */
  readonly start: number;
  readonly end: number;
  /** Residues of the whole reference. */
  readonly length: number;
}
