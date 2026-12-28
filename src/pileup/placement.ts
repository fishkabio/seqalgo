import { countNonGappedLength } from '../sequence';
import { iupacMatches } from '../sequence/iupac.utils';
import { stretchEnd } from './stretch';
import { ReadPlacementStats, ReferenceFrame, RowStretch } from './types';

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
 * The read must lie within the columns the frame holds.
 */
export function summarizePlacement(reference: ReferenceFrame, read: RowStretch): ReadPlacementStats {
  const readEnd = stretchEnd(read);
  if (read.gapped === '' || reference.end === reference.start) return EMPTY_PLACEMENT;
  if (read.start < reference.from || readEnd > reference.from + reference.gapped.length) {
    throw new Error(
      `The read lies at ${read.start}..${readEnd}, outside the reference columns ` +
        `${reference.from}..${reference.from + reference.gapped.length}`,
    );
  }

  const overlapStart = Math.max(read.start, reference.start);
  const overlapEnd = Math.min(readEnd, reference.end);
  if (overlapEnd <= overlapStart) {
    return { ...EMPTY_PLACEMENT, start: read.start, end: readEnd, overlapStart, overlapEnd: overlapStart };
  }

  // Reference residues consumed before the window — the offset that turns a column into a 1-based
  // reference position.
  let refPos = reference.residuesUpTo[overlapStart - reference.from];
  let refStart: number | null = null;
  let refEnd: number | null = null;
  let matches = 0;
  let mismatches = 0;
  let insertions = 0;
  let deletions = 0;

  for (let col = overlapStart; col < overlapEnd; col++) {
    const refChar = reference.gapped[col - reference.from];
    const readChar = read.gapped[col - read.start];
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
  const refBasesInWindow = matches + mismatches + deletions;

  return {
    start: read.start,
    end: readEnd,
    overlapStart,
    overlapEnd,
    refStart,
    refEnd,
    matches,
    mismatches,
    insertions,
    deletions,
    identity: alignedColumns > 0 ? matches / alignedColumns : 0,
    coverage: reference.length > 0 ? refBasesInWindow / reference.length : 0,
    overhangStart: countNonGappedLength(read.gapped.slice(0, overlapStart - read.start)),
    overhangEnd: countNonGappedLength(read.gapped.slice(overlapEnd - read.start)),
  };
}
