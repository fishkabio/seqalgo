import { assertTruthy, getMessageFromError } from '@fishka/assertions';
import { Sequence } from '../alignment/types';
import { needleAlign, NeedleOptions } from '../needle';
import { preprocessSequence } from '../needle/needle-alignment';
import { countNonGappedLength, reverseComplement } from '../sequence';
import {
  AcceptanceThresholds,
  DEFAULT_ACCEPTANCE_THRESHOLDS,
  NeedleAlignerOptions,
  ReadAligner,
  ReadAlignerResult,
  UnmappedRead,
} from './aligner';
import { layOutColumns } from './block-columns';
import { summarizePlacement } from './placement';
import { frameWindow, StretchBuilder, trimStretch } from './stretch';
import { PlacedRead, ReadPlacementStats, ReadSequence, ReferenceAlignment } from './types';

/**
 * A single read placed on the reference, before the reads are stacked into one block: the two rows of
 * their alignment from the first base of the read to its last.
 */
export interface PairwisePlacement {
  id: string;
  name: string;
  /** Residues of the reference before the rows begin; everything outside them is reference alone. */
  residuesBefore: number;
  gappedReference: string;
  gappedRead: string;
  /** True when the read was reverse complemented to match the reference orientation. */
  isReverseComplement: boolean;
  /** Alignment score of the orientation that was kept. */
  score: number;
  /**
   * Where it landed and how well it agrees — measured on the kept orientation. Its columns are those of
   * the pair: the whole reference with only this read's insertions in it.
   */
  stats: ReadPlacementStats;
}

/**
 * Aligns one read to the reference, keeping the better-scoring orientation.
 *
 * The aligner is free-end-gap (overlap) alignment, so a read shorter than the reference anchors to
 * its best subregion at no terminal penalty, and a read overhanging the reference hangs off just as
 * freely. Orientation is decided by score alone; on a tie the forward orientation wins, so a
 * palindromic or otherwise ambiguous read is never silently flipped.
 *
 * The REFERENCE is never reverse complemented — only the read is. Needleman–Wunsch can have several
 * equally-optimal alignments (a gap inside a homopolymer run can sit anywhere in it), and the tie is
 * broken by `gapAnchor` relative to the reference; flipping the reference for reverse reads would
 * place the same biological indel differently depending on which strand happened to read it.
 */
export function alignReadToReference(
  reference: Sequence,
  read: ReadSequence,
  options: NeedleOptions & { tryReverseComplement?: boolean } = {},
): PairwisePlacement {
  const { tryReverseComplement = true, ...needleOptions } = options;
  assertTruthy(reference.sequence.length > 0, 'Reference sequence is empty');
  assertTruthy(read.sequence.length > 0, `Read "${read.name}" sequence is empty`);

  const forward = needleAlign(reference.sequence, read.sequence, needleOptions);
  const reverse = tryReverseComplement
    ? needleAlign(reference.sequence, reverseComplement(read.sequence), needleOptions)
    : undefined;
  const flipped = reverse !== undefined && reverse.score > forward.score;
  const best = flipped ? reverse : forward;

  return toPlacement(reference, read, best, 0, flipped);
}

/** The outcome of aligning a read to the reference from residue `residuesBefore` on. */
export function toPlacement(
  reference: Sequence,
  read: ReadSequence,
  aligned: { seqA: string; seqB: string; score: number },
  residuesBefore: number,
  isReverseComplement: boolean,
): PairwisePlacement {
  const { start, gapped } = trimStretch(0, aligned.seqB);
  const before = residuesBefore + countNonGappedLength(aligned.seqA.slice(0, start));
  const gappedReference = aligned.seqA.slice(start, start + gapped.length);
  const after = reference.sequence.length - before - countNonGappedLength(gappedReference);
  return {
    id: read.id,
    name: read.name,
    residuesBefore: before,
    gappedReference,
    gappedRead: gapped,
    isReverseComplement,
    score: aligned.score,
    stats: summarizePlacement(frameWindow(gappedReference, before, after), { start: before, gapped }),
  };
}

/**
 * Aligns every read to the reference and stacks the accepted ones into a single block where all rows
 * share one column coordinate.
 *
 * Reads are aligned to the reference independently — never to each other — and the results are then
 * laid on a reference carrying the union of every read's insertions, so an insertion seen
 * by one read opens a column for all of them. That keeps the result honest: each read's placement is
 * exactly what the pairwise aligner produced, and disagreement between reads stays visible as
 * disagreement instead of being smoothed into a multiple alignment.
 */
export function alignReadsToReference(
  target: Sequence,
  reads: readonly ReadSequence[],
  options: NeedleAlignerOptions = {},
): ReadAlignerResult {
  const { tryReverseComplement = true, thresholds, ...needleOptions } = options;
  // The columns are laid out for the reference as the aligner reads it: upper case, no gaps.
  const reference = { name: target.name, sequence: preprocessSequence(target.sequence) };
  assertTruthy(reference.sequence.length > 0, 'Reference sequence is empty');
  const limits: AcceptanceThresholds = { ...DEFAULT_ACCEPTANCE_THRESHOLDS, ...thresholds };

  const accepted: PairwisePlacement[] = [];
  const unmapped: UnmappedRead[] = [];

  for (const read of reads) {
    if (read.sequence.length === 0) {
      unmapped.push({ id: read.id, name: read.name, reason: 'empty', coverage: 0, identity: 0 });
      continue;
    }
    try {
      const placement = alignReadToReference(reference, read, { ...needleOptions, tryReverseComplement });
      const { coverage, identity } = placement.stats;
      // Coverage is checked first: "it isn't this target" is the more useful answer than "it disagrees",
      // and a read overlapping almost nothing can score a meaningless identity on those few columns.
      if (coverage < limits.minCoverage) {
        unmapped.push({ id: read.id, name: read.name, reason: 'low-coverage', coverage, identity });
        continue;
      }
      if (identity < limits.minIdentity) {
        unmapped.push({ id: read.id, name: read.name, reason: 'low-identity', coverage, identity });
        continue;
      }
      accepted.push(placement);
    } catch (e) {
      unmapped.push({
        id: read.id,
        name: read.name,
        reason: 'error',
        coverage: 0,
        identity: 0,
        message: getMessageFromError(e),
      });
    }
  }

  return { alignment: stackPlacements(reference, accepted), unmapped };
}

/**
 * Lays accepted placements on one block, where every read's insertions have columns of their own.
 *
 * Inside the reference an insertion stands right after the residue it follows. Off the ends a read is
 * butted against the reference: its bases before the first residue end at that residue.
 */
export function stackPlacements(reference: Sequence, placements: readonly PairwisePlacement[]): ReferenceAlignment {
  const insertions = new Map<number, number>();
  for (const placement of placements) {
    for (const { anchor, length } of insertionsOf(placement)) {
      insertions.set(anchor, Math.max(insertions.get(anchor) ?? 0, length));
    }
  }
  const { gappedReference, columnOf, insertionColumn } = layOutColumns(reference.sequence, insertions);
  const leading = insertions.get(-1) ?? 0;

  const reads = placements.map<PlacedRead>(placement => {
    const own = insertionsOf(placement).find(({ anchor }) => anchor === -1)?.length ?? 0;
    const row = new StretchBuilder();
    let residue = placement.residuesBefore;
    let inserted = 0;
    for (let i = 0; i < placement.gappedRead.length; i++) {
      const isInsertion = placement.gappedReference[i] === '-';
      const shift = residue === 0 ? leading - own : 0;
      const column = isInsertion ? insertionColumn(residue - 1) + shift + inserted : columnOf[residue];
      inserted = isInsertion ? inserted + 1 : 0;
      if (!isInsertion) residue++;
      if (placement.gappedRead[i] !== '-') row.add(column, placement.gappedRead[i]);
    }
    return {
      id: placement.id,
      name: placement.name,
      ...row.build(),
      isReverseComplement: placement.isReverseComplement,
      score: placement.score,
    };
  });
  return { reference: { name: reference.name, sequence: gappedReference }, reads };
}

/** The runs of bases the reference does not have, by the residue they follow; -1 is before the first. */
function insertionsOf({ gappedReference, residuesBefore }: PairwisePlacement): { anchor: number; length: number }[] {
  const runs: { anchor: number; length: number }[] = [];
  let residue = residuesBefore;
  for (let i = 0; i < gappedReference.length; i++) {
    if (gappedReference[i] !== '-') {
      residue++;
      continue;
    }
    const from = i;
    while (gappedReference[i + 1] === '-') i++;
    runs.push({ anchor: residue - 1, length: i + 1 - from });
  }
  return runs;
}

/**
 * The built-in aligner: in-browser Needleman–Wunsch with EMBOSS/EDNAFULL scoring, one read at a time.
 *
 * Its honest envelope is a short target (up to a few kb) and reads numbering in the tens — the DP is
 * O(reference × read) in both time and memory per read. That covers Sanger-scale work completely.
 * Beyond it, the {@link ReadAligner} interface is the seam where a WASM mapper takes over.
 */
export function createNeedleAligner(options: NeedleAlignerOptions = {}): ReadAligner {
  const gapAnchor = options.gapAnchor ?? '5-prime';
  return {
    id: 'needle',
    description: `Needleman-Wunsch (EDNAFULL${options.neutralN ? ', N scored 0' : ''}, gapopen=${options.gapOpen ?? 10}, gapextend=${
      options.gapExtend ?? 0.5
    }, gaps anchored ${gapAnchor}), free end gaps`,
    align: (reference, reads) => alignReadsToReference(reference, reads, options),
  };
}
