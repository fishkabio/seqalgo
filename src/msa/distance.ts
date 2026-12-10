import { assertTruthy } from '@fishka/assertions';
import { ResidueAlphabet, votingResidues } from './column-profile';
import { GappedRow } from './gapped-row';

/**
 * How a share of differing sites is turned into a distance.
 *
 * - `p-distance` — the share itself: no correction for sites that changed more than once;
 * - `jukes-cantor` — nucleotides, every substitution equally likely: `-3/4 · ln(1 - 4p/3)`;
 * - `poisson` — proteins, substitutions as a Poisson process: `-ln(1 - p)`.
 */
export type DistanceModel = 'p-distance' | 'jukes-cantor' | 'poisson';

/** Why two rows have no distance. */
export type DistanceFailure =
  /** There is no column where both rows hold a residue that can be compared. */
  | 'no-overlap'
  /** The rows differ at so many sites that the model has no finite distance for them. */
  | 'saturated';

/**
 * Thrown when a pair of rows has no distance under the model. A number put in its place — a cap, a
 * "large" value — would be an invented measurement, and a tree built on it would not say so.
 */
export class DistanceError extends Error {
  constructor(
    readonly reason: DistanceFailure,
    /** Indices of the two rows, the smaller first. */
    readonly first: number,
    readonly second: number,
  ) {
    super(`Rows ${first} and ${second} have no distance: ${reason}.`);
  }
}

/** The distances between every two rows of an alignment, and what each was measured on. */
export interface PairwiseDistances {
  readonly size: number;
  /** `size × size`, symmetric, zero on the diagonal: `values[i * size + j]`. */
  readonly values: Float64Array;
  /**
   * Columns each pair was compared at — where BOTH rows hold a residue that votes — laid out like
   * `values`. A distance of zero over one shared site and over a thousand are different findings.
   */
  readonly compared: Uint32Array;
  /** Of those, the columns where the two residues differ. */
  readonly mismatches: Uint32Array;
}

/**
 * Measures every pair of rows.
 *
 * A column counts for a pair only where both rows hold a residue that says what it is (see
 * `votingResidues`): a gap or an ambiguity code in either row takes the column out for that pair
 * and no other — pairwise deletion. T and U are one base; case is folded.
 * @throws DistanceError for the first pair, in row order, that has no distance.
 */
export function pairwiseDistances(
  rows: readonly GappedRow[],
  width: number,
  alphabet: ResidueAlphabet,
  model: DistanceModel,
): PairwiseDistances {
  assertTruthy(Number.isInteger(width) && width >= 0, `Not a number of columns: ${width}.`);
  // A correction belongs to an alphabet: Jukes–Cantor counts four states, Poisson is for residues
  // of a protein. Asked for the wrong one, the answer would be a number that means nothing.
  assertTruthy(
    model === 'p-distance' || MODEL_ALPHABET[model] === alphabet,
    `The ${model} distance is not defined for a ${alphabet} alignment.`,
  );
  const size = rows.length;
  const states = rows.map(row => residueStates(row, width, alphabet));
  const values = new Float64Array(size * size);
  const compared = new Uint32Array(size * size);
  const mismatches = new Uint32Array(size * size);
  for (let i = 0; i < size; i++) {
    const a = states[i];
    for (let j = i + 1; j < size; j++) {
      const b = states[j];
      let shared = 0;
      let differing = 0;
      for (let column = 0; column < width; column++) {
        const x = a[column];
        const y = b[column];
        // Both hold a residue: -1 in either makes the sum of sign bits non-zero.
        if ((x | y) >= 0) {
          shared++;
          if (x !== y) differing++;
        }
      }
      if (shared === 0) throw new DistanceError('no-overlap', i, j);
      const distance = modelDistance(differing, shared, model);
      if (distance === null) throw new DistanceError('saturated', i, j);
      values[i * size + j] = values[j * size + i] = distance;
      compared[i * size + j] = compared[j * size + i] = shared;
      mismatches[i * size + j] = mismatches[j * size + i] = differing;
    }
  }
  return { size, values, compared, mismatches };
}

/** The alphabet each correction is for. */
const MODEL_ALPHABET: Record<Exclude<DistanceModel, 'p-distance'>, ResidueAlphabet> = {
  'jukes-cantor': 'nucleotide',
  poisson: 'protein',
};

/** The distance for `differing` of `shared` sites, or null where the model has none. */
function modelDistance(differing: number, shared: number, model: DistanceModel): number | null {
  const p = differing / shared;
  switch (model) {
    case 'p-distance':
      return p;
    case 'jukes-cantor':
      // Saturated at p = 3/4 — tested on the counts, where it is exact.
      return 4 * differing >= 3 * shared ? null : -0.75 * Math.log1p((-4 * p) / 3);
    case 'poisson':
      return differing >= shared ? null : -Math.log1p(-p);
  }
}

/** The voting residue of the row in every column — its number, or -1 for a gap and for a symbol that does not vote. */
function residueStates(row: GappedRow, width: number, alphabet: ResidueAlphabet): Int8Array {
  const { residues, gaps } = row;
  assertTruthy(
    gaps.end <= residues.length,
    `Gap map places residues up to ${gaps.end}, the row has only ${residues.length}.`,
  );
  const votes = votingResidues(alphabet);
  const states = new Int8Array(width).fill(-1);
  gaps.forEachBlock(0, width, (column, position, length) => {
    for (let offset = 0; offset < length; offset++) {
      const code = residues.charCodeAt(position + offset);
      if (code < 128) states[column + offset] = votes[code];
    }
  });
  return states;
}
