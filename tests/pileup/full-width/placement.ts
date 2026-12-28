import { countNonGappedLength } from '../../../src/sequence';
import { iupacMatches } from '../../../src/sequence/iupac.utils';
import { ReadPlacementStats } from './types';

/** An empty placement — a read that contributed no aligned column at all. */
const EMPTY_PLACEMENT: ReadPlacementStats = {
  start: 0,
  end: 0,
  overlapStart: 0,
  overlapEnd: 0,
  refStart: null,
  refEnd: null,
  matches: 0,
  mismatches: 0,
  insertions: 0,
  deletions: 0,
  identity: 0,
  coverage: 0,
  overhangStart: 0,
  overhangEnd: 0,
};

/**
 * Measures where a read landed on the reference and how well it agrees with it.
 *
 * Everything is scoped to the CO-ALIGNED WINDOW: the columns where neither side sits in its terminal
 * overhang. Free-end-gap alignment lets both sides hang off the other at no penalty, and the scoring
 * has to honour that in both directions:
 *
 * - a read SHORTER than the reference is not judged on the reference it never reached;
 * - a read LONGER than the reference is not judged on its own bases past the reference's end. Those
 *   bases were sequenced, but there was nothing there to compare them against — counting them as
 *   insertions would sink a perfectly good 1 kb Sanger read placed on a 400 bp amplicon.
 *
 * Inside that window the judgement is strict: substitutions and internal indels all count.
 *
 * - `coverage` — reference residues inside the window, over the full reference length.
 * - `identity` — IUPAC-compatible columns over every aligned column in the window. (Ambiguity is
 *   compatibility, not identity-by-luck: an `N` in the read matches because the read is not claiming
 *   a different base — it is claiming nothing.)
 *
 * Both strings must be the two rows of one pairwise alignment, and therefore the same length.
 */
export function summarizePlacement(gappedReference: string, gappedRead: string): ReadPlacementStats {
  if (gappedReference.length !== gappedRead.length) {
    throw new Error(
      `Aligned rows must have equal length (reference ${gappedReference.length} vs read ${gappedRead.length})`,
    );
  }

  const read = nonGapSpan(gappedRead);
  const reference = nonGapSpan(gappedReference);
  if (read.end === read.start || reference.end === reference.start) return EMPTY_PLACEMENT;

  const overlapStart = Math.max(read.start, reference.start);
  const overlapEnd = Math.min(read.end, reference.end);
  if (overlapEnd <= overlapStart) {
    return { ...EMPTY_PLACEMENT, start: read.start, end: read.end, overlapStart, overlapEnd: overlapStart };
  }

  // Reference residues consumed before the window — the offset that turns a column into a 1-based
  // reference position.
  let refPos = countNonGappedLength(gappedReference.slice(0, overlapStart));
  let refStart: number | null = null;
  let refEnd: number | null = null;
  let matches = 0;
  let mismatches = 0;
  let insertions = 0;
  let deletions = 0;

  for (let col = overlapStart; col < overlapEnd; col++) {
    const refChar = gappedReference[col];
    const readChar = gappedRead[col];
    const refIsBase = refChar !== '-';
    const readIsBase = readChar !== '-';

    if (refIsBase) {
      refPos++;
      refStart ??= refPos;
      refEnd = refPos;
      if (readIsBase) {
        if (iupacMatches(refChar, readChar)) matches++;
        else mismatches++;
      } else {
        deletions++;
      }
    } else if (readIsBase) {
      insertions++;
    }
  }

  const alignedColumns = matches + mismatches + insertions + deletions;
  const referenceLength = countNonGappedLength(gappedReference);
  const refBasesInWindow = matches + mismatches + deletions;

  return {
    start: read.start,
    end: read.end,
    overlapStart,
    overlapEnd,
    refStart,
    refEnd,
    matches,
    mismatches,
    insertions,
    deletions,
    identity: alignedColumns > 0 ? matches / alignedColumns : 0,
    coverage: referenceLength > 0 ? refBasesInWindow / referenceLength : 0,
    overhangStart: countNonGappedLength(gappedRead.slice(read.start, overlapStart)),
    overhangEnd: countNonGappedLength(gappedRead.slice(overlapEnd, read.end)),
  };
}

/** First and last non-gap column of a row, `[start, end)`; `{0, 0}` when there is none. */
function nonGapSpan(sequence: string): { start: number; end: number } {
  let start = -1;
  let end = 0;
  for (let i = 0; i < sequence.length; i++) {
    if (sequence[i] !== '-') {
      if (start === -1) start = i;
      end = i + 1;
    }
  }
  return start === -1 ? { start: 0, end: 0 } : { start, end };
}
