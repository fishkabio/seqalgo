import { assertTruthy } from '@fishka/assertions';

/**
 * Largest EXCLUSIVE end a map can hold — of its columns and of its residues alike, both being stored
 * as signed 32-bit integers. The last column a residue can occupy, and the last residue index, are
 * one less.
 */
export const MAX_GAP_MAP_COORDINATE = 0x7fffffff;

/** Most blocks a map can hold: n blocks with a gap between neighbours need at least 2n - 1 columns. */
const MAX_GAP_MAP_BLOCKS = (MAX_GAP_MAP_COORDINATE + 1) / 2;

/** Receives one run of residues: its first column, the index of its first residue, and its length. */
export type GapMapBlockVisitor = (column: number, position: number, length: number) => void;

/**
 * Where the residues of one alignment row sit among the columns, with the residues themselves kept
 * elsewhere and never touched.
 *
 * The map is a sorted list of BLOCKS — runs of residues with no gap inside. A block is a pair "first
 * column, index of the first residue"; its length is not stored, it follows from where the next block
 * (or `end`) begins. Gaps are everything between the blocks. Trailing gaps are not recorded at all: how
 * wide the alignment is belongs to the alignment, not to a row (see {@link occupiedWidth}).
 *
 * A map is always in CANONICAL form, so that two rows laid out the same way have equal maps:
 * - every block is non-empty;
 * - blocks never touch — two runs with no gap between them are one block;
 * - an empty map has `end === 0`.
 *
 * The first block does NOT have to start at residue 0. The map places the residue range
 * `[start, end)` and says nothing about the residues outside it, which is how a row with trimmed ends
 * is expressed. That range is all the map remembers: it cannot tell where a trimmed residue used to
 * sit, so widening a trim back to an earlier layout needs that earlier map.
 *
 * Instances are immutable, and the arrays behind them are never handed out. Columns and positions
 * passed to the queries must be integers; they may lie anywhere, including left of column 0.
 */
export class GapMap {
  /** A row that places no residues. */
  static readonly EMPTY = new GapMap(new Int32Array(0), new Int32Array(0), 0);

  private constructor(
    private readonly columns: Int32Array,
    private readonly positions: Int32Array,
    /** Exclusive index of the last placed residue; 0 in an empty map. */
    readonly end: number,
  ) {}

  /**
   * Builds a map from block starts, rejecting anything that is not canonical.
   * @param columns First column of each block.
   * @param positions Index of the first residue of each block.
   * @param end Exclusive residue index where the last block stops.
   */
  static fromBlocks(columns: ArrayLike<number>, positions: ArrayLike<number>, end: number): GapMap {
    const count = columns.length;
    const positionCount = positions.length;
    assertTruthy(
      positionCount === count,
      `Block columns and positions differ in length: ${count} vs ${positionCount}.`,
    );
    // An array-like may claim any length. A fractional one would pass every check below — the loops
    // would simply not run — and leave a map with no blocks and a non-zero end.
    assertTruthy(
      Number.isInteger(count) && count >= 0 && count <= MAX_GAP_MAP_BLOCKS,
      `Gap map block count must be an integer from 0 to ${MAX_GAP_MAP_BLOCKS}, got ${count}.`,
    );
    assertCoordinate(end, 'end');
    if (count === 0) {
      assertTruthy(end === 0, `An empty gap map must end at 0, got ${end}.`);
      return GapMap.EMPTY;
    }
    // Each incoming number is read ONCE, checked, and only then stored. Checked before it reaches a
    // typed array, because there a fraction would be truncated, NaN would become 0 and 2**32 would
    // wrap to 0 — each a plausible value. Read once and by index, because an array-like may answer
    // differently the second time, or through its iterator: what is stored must be what was checked.
    const ownColumns = new Int32Array(count);
    const ownPositions = new Int32Array(count);
    for (let i = 0; i < count; i++) {
      const column = columns[i];
      const position = positions[i];
      assertCoordinate(column, `column of block ${i}`);
      assertCoordinate(position, `position of block ${i}`);
      ownColumns[i] = column;
      ownPositions[i] = position;
    }
    for (let i = 0; i < count; i++) {
      const isLast = i + 1 === count;
      const blockEnd = isLast ? end : ownPositions[i + 1];
      const length = blockEnd - ownPositions[i];
      assertTruthy(length > 0, `Block ${i} is empty: it starts at residue ${ownPositions[i]} and ends at ${blockEnd}.`);
      const endColumn = ownColumns[i] + length;
      if (isLast) {
        assertCoordinate(endColumn, 'end column');
      } else {
        assertTruthy(
          endColumn < ownColumns[i + 1],
          `Block ${i} ends at column ${endColumn} and block ${i + 1} starts at ${ownColumns[i + 1]}: no gap between them.`,
        );
      }
    }
    return new GapMap(ownColumns, ownPositions, end);
  }

  get blockCount(): number {
    return this.columns.length;
  }

  /** Index of the first placed residue; equals `end` in an empty map. */
  get start(): number {
    return this.columns.length > 0 ? this.positions[0] : this.end;
  }

  /** Exclusive column where the last block stops; 0 in an empty map. */
  get endColumn(): number {
    const last = this.columns.length - 1;
    return last < 0 ? 0 : this.columns[last] + this.end - this.positions[last];
  }

  blockColumn(index: number): number {
    this.assertBlockIndex(index);
    return this.columns[index];
  }

  blockPosition(index: number): number {
    this.assertBlockIndex(index);
    return this.positions[index];
  }

  blockLength(index: number): number {
    this.assertBlockIndex(index);
    return this.lengthOf(index);
  }

  /** Returns the index of the residue in the column, or null when the column holds a gap. */
  positionAt(column: number): number | null {
    const index = lastAtOrBefore(this.columns, column);
    if (index < 0) return null;
    const offset = column - this.columns[index];
    return offset < this.lengthOf(index) ? this.positions[index] + offset : null;
  }

  /** Returns the column of the residue, or null when the map does not place it. */
  columnOf(position: number): number | null {
    if (position < this.start || position >= this.end) return null;
    const index = lastAtOrBefore(this.positions, position);
    return this.columns[index] + position - this.positions[index];
  }

  /**
   * Returns the index of the first placed residue in this column or to the right of it, or `end` when
   * there is none. It is the insertion point of the column in residue coordinates, and the difference
   * of two such values is the number of residues in the columns between them. Left of a row with a
   * trimmed start the answer is `start`, which is not 0.
   */
  positionAtOrAfter(column: number): number {
    const index = lastAtOrBefore(this.columns, column);
    if (index < 0) return this.start;
    const length = this.lengthOf(index);
    return this.positions[index] + Math.min(column - this.columns[index], length);
  }

  /**
   * Visits, left to right, every run of residues inside the columns `[fromColumn, toColumn)`. A block
   * that crosses an edge of the window is reported cut to it. Allocates nothing.
   */
  forEachBlock(fromColumn: number, toColumn: number, visit: GapMapBlockVisitor): void {
    // Without this an empty window inside a block would be reported as a run of length 0.
    if (toColumn <= fromColumn) return;
    const count = this.columns.length;
    // The block starting at or before the window may still reach into it; if it does not, the first
    // one that can is its right neighbour.
    let index = Math.max(lastAtOrBefore(this.columns, fromColumn), 0);
    if (index < count && this.columns[index] + this.lengthOf(index) <= fromColumn) index++;
    for (; index < count && this.columns[index] < toColumn; index++) {
      const blockColumn = this.columns[index];
      const column = Math.max(blockColumn, fromColumn);
      const stop = Math.min(blockColumn + this.lengthOf(index), toColumn);
      visit(column, this.positions[index] + column - blockColumn, stop - column);
    }
  }

  private lengthOf(index: number): number {
    const next = index + 1 < this.positions.length ? this.positions[index + 1] : this.end;
    return next - this.positions[index];
  }

  private assertBlockIndex(index: number): void {
    assertTruthy(
      Number.isInteger(index) && index >= 0 && index < this.columns.length,
      `No block ${index} in a gap map of ${this.columns.length} blocks.`,
    );
  }
}

/**
 * Returns the smallest width that holds every row: the rightmost column any of them occupies, plus one.
 *
 * This is NOT the width of the alignment the rows came from. A file whose rows all end in gaps is
 * wider than this, and an alignment of nothing but gaps has a width while every map in it is empty —
 * the importer has to keep the width it read.
 */
export function occupiedWidth(maps: Iterable<GapMap>): number {
  let width = 0;
  for (const map of maps) {
    width = Math.max(width, map.endColumn);
  }
  return width;
}

function assertCoordinate(value: number, name: string): void {
  assertTruthy(
    Number.isInteger(value) && value >= 0 && value <= MAX_GAP_MAP_COORDINATE,
    `Gap map ${name} must be an integer from 0 to ${MAX_GAP_MAP_COORDINATE}, got ${value}.`,
  );
}

/** Returns the index of the last element that is less than or equal to the value, or -1. */
function lastAtOrBefore(sorted: Int32Array, value: number): number {
  let low = 0;
  let high = sorted.length;
  while (low < high) {
    const middle = (low + high) >>> 1;
    if (sorted[middle] <= value) {
      low = middle + 1;
    } else {
      high = middle;
    }
  }
  return low - 1;
}
