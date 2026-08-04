import { findMinimalIupacCode, IUPAC_NUCLEOTIDES_LIST } from '../sequence/iupac.utils';
import { PileupColumn } from './types';

/** Options for {@link buildConsensus}. */
export interface ConsensusOptions {
  /**
   * Minimum share of a column's bases for that base to enter the consensus code, 0..1. Default 0.25:
   * anything a quarter of the reads agree on is worth carrying into the code as ambiguity rather
   * than being rounded away into a confident wrong base.
   */
  threshold?: number;
  /** Minimum depth to call a column at all. Default 1. */
  minDepth?: number;
  /** Character emitted where depth is below `minDepth`. Default 'N'. */
  noCoverageChar?: string;
  /**
   * Fill uncovered columns with the reference base instead of `noCoverageChar`. Default false — a
   * consensus that quietly borrows the reference where nothing was read is the single easiest way to
   * publish a sequence nobody actually observed.
   */
  fillWithReference?: boolean;
}

const DEFAULT_THRESHOLD = 0.25;
const DEFAULT_MIN_DEPTH = 1;
const DEFAULT_NO_COVERAGE_CHAR = 'N';

/**
 * Builds the consensus of a pileup: one character per alignment column, so the result lines up with
 * the alignment block and can be drawn as another row. Strip the gaps ({@link removeGaps}) to get the
 * plain sequence for export.
 *
 * Per column: a majority of deletions deletes the column; otherwise every base is weighted (an
 * ambiguity code in a read splits its vote evenly across the bases it stands for, so an `R` is half
 * an A and half a G rather than a whole vote for neither), and every base clearing `threshold` goes
 * into the narrowest IUPAC code that covers them all. A real disagreement therefore surfaces as `R`
 * or `Y` in the output instead of being silently resolved.
 */
export function buildConsensus(columns: readonly PileupColumn[], options: ConsensusOptions = {}): string {
  const {
    threshold = DEFAULT_THRESHOLD,
    minDepth = DEFAULT_MIN_DEPTH,
    noCoverageChar = DEFAULT_NO_COVERAGE_CHAR,
    fillWithReference = false,
  } = options;

  let consensus = '';
  for (const column of columns) {
    consensus += consensusChar(column, threshold, minDepth, noCoverageChar, fillWithReference);
  }
  return consensus;
}

function consensusChar(
  column: PileupColumn,
  threshold: number,
  minDepth: number,
  noCoverageChar: string,
  fillWithReference: boolean,
): string {
  const { depth, baseDepth, refBase, counts } = column;

  // The consensus is a consensus OF THE TARGET: read bases hanging off either end of the reference
  // are real sequence, but they are not part of what was being sequenced here, so they stay out.
  if (!column.withinReference) return '-';

  if (depth < minDepth || depth === 0) {
    // An uncovered column that exists only because some OTHER read carried an insertion has nothing
    // to fall back on — the reference has no base there — so it collapses to a gap.
    if (refBase === '-') return '-';
    return fillWithReference ? refBase : noCoverageChar;
  }

  // A deletion wins only on a strict majority; a tie keeps the base, since dropping a column is the
  // more destructive of the two outcomes.
  const deletions = counts['-'] ?? 0;
  if (baseDepth === 0 || deletions * 2 > depth) return '-';

  const weights = new Map<string, number>();
  for (const [char, count] of Object.entries(counts)) {
    if (char === '-') continue;
    const bases = IUPAC_NUCLEOTIDES_LIST[char];
    if (!bases) continue; // Not a nucleotide at all — it votes for nothing.
    const share = count / bases.length;
    for (const base of bases) weights.set(base, (weights.get(base) ?? 0) + share);
  }

  const cutoff = threshold * baseDepth;
  const selected = [...weights.entries()].filter(([, weight]) => weight >= cutoff).map(([base]) => base);
  return selected.length > 0 ? findMinimalIupacCode(selected) : 'N';
}
