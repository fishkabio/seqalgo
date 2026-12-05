import { assertTruthy } from '@fishka/assertions';
import { GapMap } from './gap-map';

/** One alignment row: the residues as they were read, and where they sit among the columns. */
export interface GappedRow {
  /** Residues with every gap removed; case and symbols are kept as written. */
  readonly residues: string;
  readonly gaps: GapMap;
}

const HYPHEN = 45;
const DOT = 46;
const TILDE = 126;

/**
 * Splits a row of an alignment into its residues and its gap map.
 *
 * `-`, `.` and `~` are all read as a gap and become indistinguishable; everything else is a residue,
 * including `N`, `X`, `?` and `*`. The row must already mean what it says: some formats (NEXUS with
 * `MATCHCHAR`, MEGA) write `.` for "same residue as the first row here", and such a row has to be
 * resolved by whoever read the file — here that `.` would silently become a gap.
 *
 * Trailing gaps leave no trace in the result. The width of the row is `sequence.length`, and the
 * caller keeps it.
 */
export function gappedRowFromString(sequence: string): GappedRow {
  const columns: number[] = [];
  const positions: number[] = [];
  const pieces: string[] = [];
  let residueCount = 0;
  let blockStart = -1;
  for (let column = 0; column <= sequence.length; column++) {
    // One step past the end closes a block that runs to the last character.
    const code = column < sequence.length ? sequence.charCodeAt(column) : HYPHEN;
    const isGap = code === HYPHEN || code === DOT || code === TILDE;
    if (!isGap) {
      if (blockStart < 0) blockStart = column;
    } else if (blockStart >= 0) {
      columns.push(blockStart);
      positions.push(residueCount);
      pieces.push(sequence.slice(blockStart, column));
      residueCount += column - blockStart;
      blockStart = -1;
    }
  }
  return { residues: pieces.join(''), gaps: GapMap.fromBlocks(columns, positions, residueCount) };
}

/**
 * Writes the row as a string of the given width, with `-` in every gap.
 * @param width Number of columns to write; defaults to the last occupied column, so that no trailing
 * gap is written. Must not be smaller than that.
 */
export function gappedRowToString(row: GappedRow, width: number = row.gaps.endColumn): string {
  const { residues, gaps } = row;
  assertTruthy(
    gaps.end <= residues.length,
    `Gap map places residues up to ${gaps.end}, the row has only ${residues.length}.`,
  );
  assertTruthy(
    Number.isInteger(width) && width >= gaps.endColumn,
    `Width ${width} does not hold a row that reaches column ${gaps.endColumn}.`,
  );
  const pieces: string[] = [];
  let written = 0;
  gaps.forEachBlock(0, gaps.endColumn, (column, position, length) => {
    pieces.push('-'.repeat(column - written), residues.slice(position, position + length));
    written = column + length;
  });
  pieces.push('-'.repeat(width - written));
  return pieces.join('');
}
