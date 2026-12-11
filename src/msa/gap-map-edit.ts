import { assertTruthy } from '@fishka/assertions';
import { GapMap, MAX_GAP_MAP_COORDINATE } from './gap-map';

/**
 * Edits of a gap map: the residues of a row moved among the columns. None of them touches a residue,
 * and none can: a map knows only where residues stand. Every edit gives a new map — or the same one,
 * when it changes nothing, which is how a caller tells.
 *
 * Residues never pass over one another and never land on one another. An edit that would do either,
 * or that would put a residue outside the columns a map can hold, is refused: the answer is null.
 */

/** A run of residues on its way to a map: runs are in the order of their residues, and may touch. */
interface Run {
  readonly column: number;
  readonly position: number;
  readonly length: number;
}

/** The map of these runs, or null when they are no map: out of order, on top of one another, out of bounds. */
function mapOfRuns(runs: readonly Run[]): GapMap | null {
  const columns: number[] = [];
  const positions: number[] = [];
  let nextColumn = 0;
  let end = 0;
  for (const { column, position, length } of runs) {
    if (length === 0) continue;
    if (column < nextColumn || column + length > MAX_GAP_MAP_COORDINATE) return null;
    // Runs that touch are one block.
    if (columns.length === 0 || column > nextColumn) {
      columns.push(column);
      positions.push(position);
    }
    nextColumn = column + length;
    end = position + length;
  }
  return GapMap.fromBlocks(columns, positions, end);
}

function runsOf(map: GapMap): Run[] {
  const runs: Run[] = [];
  for (let block = 0; block < map.blockCount; block++) {
    runs.push({ column: map.blockColumn(block), position: map.blockPosition(block), length: map.blockLength(block) });
  }
  return runs;
}

/** The runs cut at a column: none of what comes out has residues on both sides of it. */
function cutAt(runs: readonly Run[], column: number): Run[] {
  return runs.flatMap(run => {
    const left = column - run.column;
    if (left <= 0 || left >= run.length) return [run];
    return [
      { column: run.column, position: run.position, length: left },
      { column, position: run.position + left, length: run.length - left },
    ];
  });
}

function assertColumns(...columns: number[]): void {
  for (const column of columns) {
    assertTruthy(Number.isSafeInteger(column), `A column must be an integer, got ${column}.`);
  }
}

/**
 * Puts `count` gaps in front of the column: every residue in it or to the right of it moves right.
 * Null when that takes a residue past the last column a map can hold.
 */
export function insertRowGaps(map: GapMap, column: number, count: number): GapMap | null {
  assertColumns(column, count);
  assertTruthy(count >= 0, `The number of gaps to insert must not be negative, got ${count}.`);
  if (count === 0 || column >= map.endColumn) return map;
  return mapOfRuns(
    cutAt(runsOf(map), column).map(run => (run.column >= column ? { ...run, column: run.column + count } : run)),
  );
}

/**
 * Takes out the gaps that stand in the columns `[fromColumn, toColumn)`: the residues between them
 * close up to the left, and everything to the right of the window moves left by as many columns as
 * there were gaps in it.
 */
export function removeRowGaps(map: GapMap, fromColumn: number, toColumn: number): GapMap {
  assertColumns(fromColumn, toColumn);
  const from = Math.max(0, fromColumn);
  // Past the last residue there is nothing to move.
  const to = Math.min(toColumn, map.endColumn);
  if (to <= from) return map;
  let residues = 0;
  map.forEachBlock(from, to, (_column, _position, length) => (residues += length));
  const gaps = to - from - residues;
  if (gaps === 0) return map;
  let next = from;
  const runs = cutAt(cutAt(runsOf(map), from), to).map(run => {
    if (run.column < from) return run;
    if (run.column >= to) return { ...run, column: run.column - gaps };
    const closed = { ...run, column: next };
    next += run.length;
    return closed;
  });
  const edited = mapOfRuns(runs);
  assertTruthy(edited, 'Residues ran into one another while closing up.');
  return edited;
}

/**
 * How far the residues of the columns `[fromColumn, toColumn)` can move before one of them meets a
 * residue outside, or the edge: the first column on the left, the last a map can hold on the right.
 * Infinity for a row with no residue there: it is in nobody's way.
 */
export function roomToShift(map: GapMap, fromColumn: number, toColumn: number, direction: 'left' | 'right'): number {
  assertColumns(fromColumn, toColumn);
  let first = -1;
  let last = -1;
  map.forEachBlock(fromColumn, toColumn, (column, _position, length) => {
    if (first < 0) first = column;
    last = column + length - 1;
  });
  if (first < 0) return Infinity;
  if (direction === 'left') {
    // The last residue to the left of the window, if there is one.
    let neighbour = -1;
    map.forEachBlock(0, fromColumn, (column, _position, length) => (neighbour = column + length - 1));
    return first - neighbour - 1;
  }
  const after = map.positionAtOrAfter(toColumn);
  const neighbour = after < map.end ? map.columnOf(after) : null;
  return (neighbour ?? MAX_GAP_MAP_COORDINATE) - last - 1;
}

/**
 * Moves the residues of the columns `[fromColumn, toColumn)` by `delta` columns — right when it is
 * positive — and leaves the others where they are. Null when there is no room for that (see
 * {@link roomToShift}).
 */
export function shiftRowResidues(map: GapMap, fromColumn: number, toColumn: number, delta: number): GapMap | null {
  assertColumns(fromColumn, toColumn, delta);
  if (delta === 0 || toColumn <= fromColumn) return map;
  const room = roomToShift(map, fromColumn, toColumn, delta < 0 ? 'left' : 'right');
  if (room === Infinity) return map;
  if (Math.abs(delta) > room) return null;
  return mapOfRuns(
    cutAt(cutAt(runsOf(map), fromColumn), toColumn).map(run =>
      run.column >= fromColumn && run.column < toColumn ? { ...run, column: run.column + delta } : run,
    ),
  );
}

/** The columns, of the first `width`, in which no row has a residue, ascending. */
export function emptyColumns(maps: Iterable<GapMap>, width: number): number[] {
  assertTruthy(Number.isSafeInteger(width) && width >= 0, `The width must be a non-negative integer, got ${width}.`);
  const taken = new Uint8Array(width);
  for (const map of maps)
    map.forEachBlock(0, width, (column, _position, length) => taken.fill(1, column, column + length));
  const empty: number[] = [];
  for (let column = 0; column < width; column++) if (!taken[column]) empty.push(column);
  return empty;
}

/**
 * Takes whole columns out of a row: what is to the right of each moves left by one. The columns are
 * ascending, each once. Null when a residue of the row stands in one of them.
 */
export function removeRowColumns(map: GapMap, columns: ArrayLike<number>): GapMap | null {
  for (let index = 0; index < columns.length; index++) {
    assertColumns(columns[index]);
    assertTruthy(
      columns[index] > (index === 0 ? -1 : columns[index - 1]),
      'The columns to remove must ascend, from column 0 on.',
    );
  }
  // How many of the columns stand to the left of a run: the runs ascend, so one walk counts them all.
  let gone = 0;
  const runs: Run[] = [];
  for (const run of runsOf(map)) {
    while (gone < columns.length && columns[gone] < run.column) gone++;
    if (gone < columns.length && columns[gone] < run.column + run.length) return null;
    runs.push(gone === 0 ? run : { ...run, column: run.column - gone });
  }
  return gone === 0 ? map : mapOfRuns(runs);
}

/** The row with no gap at all: the same residues, from the first column on. */
export function removeAllRowGaps(map: GapMap): GapMap {
  if (map.blockCount === 0 || (map.blockCount === 1 && map.blockColumn(0) === 0)) return map;
  return GapMap.fromBlocks([0], [map.start], map.end);
}

/**
 * Keeps the residues that stand in the columns `[fromColumn, toColumn)`, where they stand, and
 * leaves the others out of the map: the row is trimmed. The residues themselves are still the
 * row's; the map just does not place them any more.
 */
export function trimRow(map: GapMap, fromColumn: number, toColumn: number): GapMap {
  assertColumns(fromColumn, toColumn);
  if (map.blockCount === 0 || (map.blockColumn(0) >= fromColumn && map.endColumn <= toColumn)) return map;
  const runs: Run[] = [];
  map.forEachBlock(fromColumn, toColumn, (column, position, length) => runs.push({ column, position, length }));
  const trimmed = mapOfRuns(runs);
  assertTruthy(trimmed, 'A part of a row is a row.');
  return trimmed;
}

/**
 * The map of the row read backwards — of its reverse complement, say: the last residue comes first.
 * The row stays in the columns it is in, and its gaps trade places within them.
 * @param residueCount How many residues the row has, the trimmed ones included.
 */
export function reverseRow(map: GapMap, residueCount: number): GapMap {
  assertTruthy(
    Number.isSafeInteger(residueCount) && residueCount >= map.end,
    `The row has ${residueCount} residues, and its map places ${map.end}.`,
  );
  if (map.blockCount === 0) return map;
  const mirror = map.blockColumn(0) + map.endColumn;
  const runs = runsOf(map)
    .reverse()
    .map(({ column, position, length }) => ({
      column: mirror - column - length,
      position: residueCount - position - length,
      length,
    }));
  const reversed = mapOfRuns(runs);
  assertTruthy(reversed, 'A row read backwards is a row.');
  return reversed;
}

/** The residues in the columns `[fromColumn, toColumn)` as a row of their own: counted from its first column and its first residue. */
export function rowWindow(map: GapMap, fromColumn: number, toColumn: number): GapMap {
  assertColumns(fromColumn, toColumn);
  const first = map.positionAtOrAfter(fromColumn);
  const runs: Run[] = [];
  map.forEachBlock(fromColumn, toColumn, (column, position, length) =>
    runs.push({ column: column - fromColumn, position: position - first, length }),
  );
  const window = mapOfRuns(runs);
  assertTruthy(window, 'A part of a row is a row.');
  return window;
}

/**
 * Lays the residues of the columns `[fromColumn, toColumn)` out anew, in `width` columns: the way
 * `inner` has them, which is a map of them alone (see {@link rowWindow}). What is to the right of
 * the window moves by as much as it has become wider or narrower.
 *
 * Null when `inner` is not a map of the residues that stand there, all of them, or does not fit the
 * width.
 */
export function replaceRowWindow(
  map: GapMap,
  fromColumn: number,
  toColumn: number,
  inner: GapMap,
  width: number,
): GapMap | null {
  assertColumns(fromColumn, toColumn, width);
  assertTruthy(fromColumn >= 0 && toColumn >= fromColumn, `Not a window: ${fromColumn} to ${toColumn}.`);
  const first = map.positionAtOrAfter(fromColumn);
  const count = map.positionAtOrAfter(toColumn) - first;
  if (inner.start !== 0 || inner.end !== count || inner.endColumn > width) return null;
  const grown = width - (toColumn - fromColumn);
  const outside = cutAt(cutAt(runsOf(map), fromColumn), toColumn);
  return mapOfRuns([
    ...outside.filter(run => run.column < fromColumn),
    ...runsOf(inner).map(run => ({ ...run, column: fromColumn + run.column, position: first + run.position })),
    ...outside.filter(run => run.column >= toColumn).map(run => ({ ...run, column: run.column + grown })),
  ]);
}
