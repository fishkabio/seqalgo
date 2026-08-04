import { iupacMatches } from '../sequence/iupac.utils';
import { PileupColumn, Variant, VariantKind } from './types';

/** Thresholds for {@link callVariants}. A candidate must clear all three. */
export interface CallVariantsOptions {
  /** Minimum share of the column's reads carrying the allele, 0..1. Default 0.2. */
  minFraction?: number;
  /** Minimum reads carrying the allele. Default 1. */
  minCount?: number;
  /** Minimum depth at the column for it to be called at all. Default 1. */
  minDepth?: number;
}

const DEFAULT_MIN_FRACTION = 0.2;
const DEFAULT_MIN_COUNT = 1;
const DEFAULT_MIN_DEPTH = 1;

/**
 * Reads every allele the reads carry that the reference does not, straight off the pileup columns.
 *
 * Deliberately a plain frequency call, with no error model: the fraction reported is exactly
 * "this many of the reads spanning this column said so", which is a statement the user can check by
 * looking. Thresholds are the caller's, because what counts as real depends entirely on how the
 * reads were produced — a fifth of three Sanger reads and a fifth of ten thousand NGS reads are not
 * the same claim, and nothing here pretends to know which one it was handed.
 *
 * Every allele over threshold is returned, not just the top one, so a genuinely mixed position shows
 * up as two rows rather than one winner.
 */
export function callVariants(columns: readonly PileupColumn[], options: CallVariantsOptions = {}): Variant[] {
  const { minFraction = DEFAULT_MIN_FRACTION, minCount = DEFAULT_MIN_COUNT, minDepth = DEFAULT_MIN_DEPTH } = options;

  const variants: Variant[] = [];

  for (const column of columns) {
    const { depth, refBase } = column;
    // Past the end of the reference there is nothing to differ FROM — see `withinReference`.
    if (!column.withinReference) continue;
    if (depth < minDepth || depth === 0) continue;

    for (const [altBase, count] of Object.entries(column.counts)) {
      const kind = classify(refBase, altBase);
      if (kind === undefined) continue;
      if (count < minCount) continue;
      const fraction = count / depth;
      if (fraction < minFraction) continue;

      variants.push({
        col: column.col,
        refPos: column.refPos,
        refBase,
        altBase,
        count,
        depth,
        fraction,
        kind,
      });
    }
  }

  // Left to right, and within a column the strongest allele first — reading order for a person.
  variants.sort((a, b) => a.col - b.col || b.count - a.count || a.altBase.localeCompare(b.altBase));
  return variants;
}

/**
 * Decides how an observed character diverges from the reference, or `undefined` when it does not.
 *
 * An insertion column (no reference base) where a read also has a gap is that read AGREEING with the
 * reference — it simply lacks the insertion — so it is not a variant. Substitutions are judged by
 * IUPAC compatibility, so a degenerate reference code or an ambiguous read base does not manufacture
 * a difference that nobody claimed.
 */
function classify(refBase: string, altBase: string): VariantKind | undefined {
  if (refBase === '-') return altBase === '-' ? undefined : 'ins';
  if (altBase === '-') return 'del';
  return iupacMatches(refBase, altBase) ? undefined : 'sub';
}
