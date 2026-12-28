import { assertTruthy, getMessageFromError } from '@fishka/assertions';
import { combineAlignments } from '../../../src/alignment/combine';
import { PairwiseAlignment, Sequence } from '../../../src/alignment/types';
import { needleAlign, NeedleOptions } from '../../../src/needle';
import { reverseComplement } from '../../../src/sequence';
import {
  AcceptanceThresholds,
  DEFAULT_ACCEPTANCE_THRESHOLDS,
  NeedleAlignerOptions,
  ReadAligner,
  ReadAlignerResult,
  UnmappedRead,
} from './aligner';
import { summarizePlacement } from './placement';
import { PlacedRead, ReadPlacementStats, ReadSequence, ReferenceAlignment } from './types';

/** A single read placed on the reference, before the reads are stacked into one block. */
export interface PairwisePlacement extends PairwiseAlignment {
  /** Alignment score of the orientation that was kept. */
  score: number;
  /** Where it landed and how well it agrees — measured on the kept orientation. */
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

  return {
    reference: { name: reference.name, sequence: best.seqA },
    read: { name: read.name, sequence: best.seqB },
    isReverseComplement: flipped,
    id: read.id,
    score: best.score,
    stats: summarizePlacement(best.seqA, best.seqB),
  };
}

/**
 * Aligns every read to the reference and stacks the accepted ones into a single block where all rows
 * share one column coordinate.
 *
 * Reads are aligned to the reference independently — never to each other — and the results are then
 * re-projected onto a reference carrying the union of every read's insertions, so an insertion seen
 * by one read opens a column for all of them. That keeps the result honest: each read's placement is
 * exactly what the pairwise aligner produced, and disagreement between reads stays visible as
 * disagreement instead of being smoothed into a multiple alignment.
 */
export function alignReadsToReference(
  reference: Sequence,
  reads: readonly ReadSequence[],
  options: NeedleAlignerOptions = {},
): ReadAlignerResult {
  const { tryReverseComplement = true, thresholds, ...needleOptions } = options;
  assertTruthy(reference.sequence.length > 0, 'Reference sequence is empty');
  const limits: AcceptanceThresholds = { ...DEFAULT_ACCEPTANCE_THRESHOLDS, ...thresholds };

  const accepted: PairwisePlacement[] = [];
  const acceptedReads: ReadSequence[] = [];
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
      acceptedReads.push(read);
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

  return { alignment: stackPlacements(reference, accepted, acceptedReads), unmapped };
}

/** Combines accepted pairwise placements into one square block, re-attaching each read's metadata. */
export function stackPlacements(
  reference: Sequence,
  placements: readonly PairwisePlacement[],
  reads: readonly ReadSequence[],
): ReferenceAlignment {
  if (placements.length === 0) return { reference: { ...reference }, reads: [] };

  const combined = combineAlignments([...placements]);
  return {
    reference: combined.reference,
    reads: combined.reads.map<PlacedRead>((row, i) => ({
      id: reads[i].id,
      name: row.name,
      sequence: row.sequence,
      isReverseComplement: placements[i].isReverseComplement,
      score: placements[i].score,
    })),
  };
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
