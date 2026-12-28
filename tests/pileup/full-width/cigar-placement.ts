/**
 * Reads already placed by somebody else: turn per-read CIGARs into the same stacked block an aligner
 * would have produced.
 *
 * SAM/BAM state each read's placement on its own — a start position and a CIGAR — and say nothing
 * about the other reads. Everything downstream here works off ONE column system shared by every row
 * ({@link ReferenceAlignment}), so the work is not decoding a CIGAR (that part is mechanical) but
 * reconciling the insertions: if read A carries two extra bases after reference position 100 and read
 * B carries one, the block needs two columns there, B's second one a gap. That reconciliation is the
 * reason this lives beside the aligners rather than in the file reader.
 *
 * What it is NOT: an aligner. Nothing is scored, nothing is refused for disagreeing with the
 * reference — the mapper already decided all of that, and second-guessing it would make the viewer
 * disagree with the file it was handed.
 */

import { Sequence } from '../../../src/alignment/types';
import { summarizePlacement } from './placement';
import { PlacedRead, ReadPlacementStats, ReferenceAlignment } from './types';

/** One CIGAR operation, already decoded. `M`, `=` and `X` are all "consumes both", as in the spec. */
export interface CigarOp {
  op: 'M' | 'I' | 'D' | 'N' | 'S' | 'H' | 'P' | '=' | 'X';
  length: number;
}

/** One read as a mapper placed it: where it starts on the reference, and how it lies there. */
export interface CigarPlacement {
  id: string;
  name: string;
  /**
   * The read sequence exactly as the file stores it — for a reverse-strand record that is already the
   * reverse complement, i.e. reference orientation, which is what the CIGAR describes.
   */
  sequence: string;
  /** 0-based start on the reference (SAM's 1-based POS minus one). */
  start: number;
  cigar: readonly CigarOp[];
  /** FLAG bit 0x10: the read was reverse complemented to match the reference. */
  isReverseComplement: boolean;
}

/** A placement that could not be laid on this reference, and why. */
export type CigarRejectReason =
  /** No CIGAR, or none that consumes anything — an unplaced record. */
  | 'unplaced'
  /** The CIGAR consumes more read than the record carries, or runs off the reference. */
  | 'inconsistent'
  /**
   * The record is a SPLICED alignment (`N`) — an RNA read across an intron.
   *
   * Refused rather than drawn, because this block has exactly two things to say about a column: the
   * read has a base there, or it has a gap there. An intron is neither. Drawn as gaps, a hundred
   * skipped bases would arrive downstream as a hundred reads' worth of deletion evidence and a
   * hundred-base deletion call; drawn as absence, the read would appear to be two reads. Saying so
   * out loud is the only honest option until the model can carry "skipped".
   */
  | 'spliced'
  /**
   * The record uses padding (`P`), i.e. it comes from a padded alignment whose insertion columns were
   * decided elsewhere. This builder derives the insertion columns itself, so honouring half of
   * somebody else's padding would put bases in columns that mean something different.
   */
  | 'padded';

export interface RejectedPlacement {
  id: string;
  name: string;
  reason: CigarRejectReason;
}

export interface CigarPlacementResult {
  alignment: ReferenceAlignment;
  rejected: RejectedPlacement[];
  /** Per-read identity/coverage over the co-aligned window, as for any other placement. */
  stats: Map<string, ReadPlacementStats>;
}

/** Operations that advance along the reference. */
const CONSUMES_REFERENCE = new Set(['M', 'D', 'N', '=', 'X']);
/** Operations that advance along the read. */
const CONSUMES_READ = new Set(['M', 'I', 'S', '=', 'X']);

/**
 * Stacks pre-placed reads onto a reference.
 *
 * Soft-clipped bases are dropped rather than drawn as overhangs: the mapper looked at them and
 * decided they do not align, and showing them anyway would put sequence in columns no reference base
 * stands under. Hard clips are not in the record to begin with. `N` and `P` are refused outright (see
 * {@link CigarRejectReason}).
 *
 * Insertion alleles of different lengths at one anchor are LEFT-ALIGNED, and that is a policy rather
 * than a recovered truth: CIGARs against an unpadded reference do not say whether a one-base
 * insertion belongs against the first or the second base of a neighbour's two-base insertion. Left is
 * chosen because it is deterministic and matches how the same alleles are normalised elsewhere.
 *
 * An insertion beyond the reference's own ends (before its first base, after its last) is placed in
 * the block but lands outside its interval, where `buildPileup` marks columns `withinReference:
 * false` — drawn, never called, which is the correct reading of "extra sequence beyond the target".
 * An insertion at the end of a READ that stops inside the reference is an ordinary internal insertion
 * and is called like any other.
 */
export function placeFromCigar(reference: Sequence, placements: readonly CigarPlacement[]): CigarPlacementResult {
  const rejected: RejectedPlacement[] = [];
  const usable: CigarPlacement[] = [];
  for (const placement of placements) {
    const reason = rejectionReason(reference, placement);
    if (reason) rejected.push({ id: placement.id, name: placement.name, reason });
    else usable.push(placement);
  }

  // Pass one: how many insertion columns each reference position has to grow after it. Per read the
  // lengths at one anchor are SUMMED (a CIGAR may return to the same anchor, and both runs of bases
  // are in the read); across reads the widest wins, and a read carrying fewer gets gaps in the rest,
  // exactly as it would from a multiple alignment.
  const insertions = new Map<number, number>();
  for (const placement of usable) {
    let refPos = placement.start;
    const own = new Map<number, number>();
    for (const { op, length } of placement.cigar) {
      if (op === 'I') {
        // Anchored to the position BEFORE it (`refPos - 1`), which is the pileup convention: an
        // insertion belongs to the base it follows. A leading insertion anchors to -1, the notional
        // position before the reference starts.
        const anchor = refPos - 1;
        own.set(anchor, (own.get(anchor) ?? 0) + length);
      } else if (CONSUMES_REFERENCE.has(op)) {
        refPos += length;
      }
    }
    for (const [anchor, length] of own) insertions.set(anchor, Math.max(insertions.get(anchor) ?? 0, length));
  }

  // The column system: every reference base, plus the insertion columns that follow it. `columnOf`
  // gives the column a reference position sits in; `insertionColumn` the first of the columns after
  // it. Both are plain arrays — this is walked once per read.
  const referenceLength = reference.sequence.length;
  const columnOf = new Int32Array(referenceLength + 1);
  const insertionAt = new Int32Array(referenceLength + 1);
  let column = insertions.get(-1) ?? 0; // leading insertion columns, before the first base
  const leadingInsertion = column;
  for (let pos = 0; pos < referenceLength; pos++) {
    columnOf[pos] = column;
    column += 1;
    insertionAt[pos] = column;
    column += insertions.get(pos) ?? 0;
  }
  const totalColumns = column;

  let gappedReference = '-'.repeat(leadingInsertion);
  for (let pos = 0; pos < referenceLength; pos++) {
    gappedReference += reference.sequence[pos] + '-'.repeat(insertions.get(pos) ?? 0);
  }

  const stats = new Map<string, ReadPlacementStats>();
  const reads: PlacedRead[] = usable.map(placement => {
    const row = new Array<string>(totalColumns).fill('-');
    let refPos = placement.start;
    let readPos = 0;
    // Where this read's next insertion goes at a given anchor: a CIGAR may come back to the same
    // anchor, and the second run must follow the first rather than overwrite it.
    const insertionCursor = new Map<number, number>();
    for (const { op, length } of placement.cigar) {
      if (op === 'M' || op === '=' || op === 'X') {
        for (let i = 0; i < length; i++) {
          const base = placement.sequence[readPos + i];
          // SAM lets `SEQ` write '=' for "the same as the reference". Left as it stands it would be
          // an unknown character in the column and read downstream as a difference from the very
          // base it means to agree with.
          row[columnOf[refPos + i]] = base === '=' ? reference.sequence[refPos + i] : base;
        }
        refPos += length;
        readPos += length;
      } else if (op === 'I') {
        // Into the columns opened for this anchor, left to right. A read carrying fewer bases than
        // the widest insertion here simply leaves the rest gapped.
        const anchor = refPos - 1;
        const first = anchor < 0 ? 0 : insertionAt[anchor];
        const at = first + (insertionCursor.get(anchor) ?? 0);
        for (let i = 0; i < length; i++) row[at + i] = placement.sequence[readPos + i];
        insertionCursor.set(anchor, (insertionCursor.get(anchor) ?? 0) + length);
        readPos += length;
      } else if (op === 'D') {
        // Already '-' from the fill: a deletion IS the absence of a base under a reference position.
        refPos += length;
      } else if (op === 'S') {
        readPos += length;
      }
      // 'H' consumes neither — those bases are not in the record. 'N' and 'P' never reach here; a
      // record carrying either was refused above.
    }

    const sequence = row.join('');
    const placed: PlacedRead = {
      id: placement.id,
      name: placement.name,
      sequence,
      isReverseComplement: placement.isReverseComplement,
      // No score: nothing here was scored. Zero is the honest reading of "this did not come from an
      // aligner of ours", and every consumer treats the field as decoration.
      score: 0,
    };
    stats.set(placement.id, summarizePlacement(gappedReference, sequence));
    return placed;
  });

  return {
    alignment: { reference: { name: reference.name, sequence: gappedReference }, reads },
    rejected,
    stats,
  };
}

/** Whether a record can be laid on this reference at all — checked before any column is allocated. */
function rejectionReason(reference: Sequence, placement: CigarPlacement): CigarRejectReason | null {
  // `*` is SAM's "the sequence is not stored", not a one-base read called '*'.
  if (placement.cigar.length === 0 || placement.sequence.length === 0 || placement.sequence === '*') {
    return 'unplaced';
  }
  // A start that is not a whole number would index nothing and lose every base of the read silently,
  // so it is refused here rather than discovered as an empty row on screen.
  if (!Number.isSafeInteger(placement.start) || placement.start < 0) return 'inconsistent';

  let readSpan = 0;
  let refSpan = 0;
  let consumesSomething = false;
  let firstOnReference: CigarOp['op'] | null = null;
  let lastOnReference: CigarOp['op'] | null = null;
  for (const { op, length } of placement.cigar) {
    // Zero is refused along with the impossible values: a zero-length operation states nothing, and
    // `0M` would let a record with no real reference span pass the "consumes something" test below.
    if (!Number.isSafeInteger(length) || length <= 0) return 'inconsistent';
    if (op === 'N') return 'spliced';
    if (op === 'P') return 'padded';
    if (CONSUMES_READ.has(op)) readSpan += length;
    if (CONSUMES_REFERENCE.has(op)) {
      refSpan += length;
      consumesSomething = true;
      firstOnReference ??= op;
      lastOnReference = op;
    }
  }
  if (!consumesSomething) return 'unplaced';
  // A deletion at either end of the placement is refused rather than drawn. Downstream, a gap outside
  // a row's first and last base is padding — "this read is not here" — so a terminal `D` would be
  // silently demoted from evidence to absence. Aligners do not emit one (an alignment starts and ends
  // on an aligned base by convention), so this refuses malformed input, not a real placement.
  if (firstOnReference === 'D' || lastOnReference === 'D') return 'inconsistent';
  // The CIGAR is a statement about THIS record: if it describes more read than the record carries, or
  // runs past the end of the reference, the two do not belong together and guessing which is right
  // would put bases in the wrong columns.
  if (readSpan !== placement.sequence.length) return 'inconsistent';
  if (placement.start + refSpan > reference.sequence.length) return 'inconsistent';
  return null;
}

/**
 * Decodes a SAM CIGAR string (`89M1I10M`). Returns `[]` for `*` — a record with no CIGAR — and for
 * anything malformed, which the caller reports as an unplaced record rather than a parse error.
 */
export function parseCigar(cigar: string): CigarOp[] {
  if (!cigar || cigar === '*') return [];
  const ops: CigarOp[] = [];
  const pattern = /(\d+)([MIDNSHP=X])/g;
  let consumed = 0;
  let match: RegExpExecArray | null;
  while ((match = pattern.exec(cigar)) !== null) {
    if (match.index !== consumed) return []; // a gap between operations: not a CIGAR
    consumed = pattern.lastIndex;
    ops.push({ op: match[2] as CigarOp['op'], length: Number(match[1]) });
  }
  return consumed === cigar.length ? ops : [];
}
