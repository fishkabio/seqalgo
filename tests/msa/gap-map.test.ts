import { GapMap, MAX_GAP_MAP_COORDINATE, occupiedWidth } from '../../src/msa/gap-map';
import { gappedRowFromString } from '../../src/msa/gapped-row';

type Triple = [column: number, position: number, length: number];

function visited(map: GapMap, fromColumn: number, toColumn: number): Triple[] {
  const triples: Triple[] = [];
  map.forEachBlock(fromColumn, toColumn, (column, position, length) => triples.push([column, position, length]));
  return triples;
}

/** `--ACG---TACGT--`: residues 0..2 in columns 2..4, residues 3..7 in columns 8..12. */
const TWO_BLOCKS = GapMap.fromBlocks([2, 8], [0, 3], 8);

/** Residues 1..3 in columns 2..4 and 4..6 in columns 7..9; residues 0 and 7 are trimmed away. */
const TRIMMED = GapMap.fromBlocks([2, 7], [1, 4], 7);

describe('GapMap.fromBlocks', () => {
  it('describes its blocks', () => {
    expect(TWO_BLOCKS.blockCount).toBe(2);
    expect([TWO_BLOCKS.blockColumn(0), TWO_BLOCKS.blockPosition(0), TWO_BLOCKS.blockLength(0)]).toEqual([2, 0, 3]);
    expect([TWO_BLOCKS.blockColumn(1), TWO_BLOCKS.blockPosition(1), TWO_BLOCKS.blockLength(1)]).toEqual([8, 3, 5]);
    expect([TWO_BLOCKS.start, TWO_BLOCKS.end, TWO_BLOCKS.endColumn]).toEqual([0, 8, 13]);
  });

  it('places a residue range that does not start at 0', () => {
    expect([TRIMMED.start, TRIMMED.end, TRIMMED.endColumn]).toEqual([1, 7, 10]);
  });

  it('returns the shared empty map for no blocks', () => {
    const empty = GapMap.fromBlocks([], [], 0);
    expect(empty).toBe(GapMap.EMPTY);
    expect([empty.blockCount, empty.start, empty.end, empty.endColumn]).toEqual([0, 0, 0, 0]);
  });

  it('keeps its own copy of the block starts', () => {
    const columns = [2, 8];
    const positions = [0, 3];
    const map = GapMap.fromBlocks(columns, positions, 8);
    columns[0] = 0;
    positions[1] = 1;
    expect(visited(map, 0, 13)).toEqual([
      [2, 0, 3],
      [8, 3, 5],
    ]);
  });

  it('rejects block lists of different lengths', () => {
    expect(() => GapMap.fromBlocks([0, 5], [0], 4)).toThrow(
      new Error('Block columns and positions differ in length: 2 vs 1.'),
    );
  });

  it('rejects a block count that is not a whole number', () => {
    const starts: ArrayLike<number> = { length: -0.5 };
    expect(() => GapMap.fromBlocks(starts, starts, 1)).toThrow(
      new Error('Gap map block count must be an integer from 0 to 1073741824, got -0.5.'),
    );
  });

  it('rejects an empty map that does not end at 0', () => {
    expect(() => GapMap.fromBlocks([], [], 3)).toThrow(new Error('An empty gap map must end at 0, got 3.'));
  });

  it('rejects an empty block', () => {
    expect(() => GapMap.fromBlocks([0, 5], [0, 0], 4)).toThrow(
      new Error('Block 0 is empty: it starts at residue 0 and ends at 0.'),
    );
    expect(() => GapMap.fromBlocks([0], [4], 4)).toThrow(
      new Error('Block 0 is empty: it starts at residue 4 and ends at 4.'),
    );
  });

  it('rejects positions that go backwards', () => {
    expect(() => GapMap.fromBlocks([0, 9], [3, 1], 5)).toThrow(
      new Error('Block 0 is empty: it starts at residue 3 and ends at 1.'),
    );
  });

  it('rejects blocks with no gap between them', () => {
    expect(() => GapMap.fromBlocks([0, 3], [0, 3], 5)).toThrow(
      new Error('Block 0 ends at column 3 and block 1 starts at 3: no gap between them.'),
    );
  });

  it('rejects blocks that overlap or are out of order', () => {
    expect(() => GapMap.fromBlocks([0, 2], [0, 3], 5)).toThrow(
      new Error('Block 0 ends at column 3 and block 1 starts at 2: no gap between them.'),
    );
    expect(() => GapMap.fromBlocks([9, 0], [0, 3], 5)).toThrow(
      new Error('Block 0 ends at column 12 and block 1 starts at 0: no gap between them.'),
    );
  });

  it('rejects values a 32-bit array would silently rewrite', () => {
    const range = `must be an integer from 0 to ${MAX_GAP_MAP_COORDINATE}`;
    expect(() => GapMap.fromBlocks([1.5], [0], 2)).toThrow(new Error(`Gap map column of block 0 ${range}, got 1.5.`));
    expect(() => GapMap.fromBlocks([NaN], [0], 2)).toThrow(new Error(`Gap map column of block 0 ${range}, got NaN.`));
    expect(() => GapMap.fromBlocks([2 ** 32], [0], 2)).toThrow(
      new Error(`Gap map column of block 0 ${range}, got 4294967296.`),
    );
    expect(() => GapMap.fromBlocks([-1], [0], 2)).toThrow(new Error(`Gap map column of block 0 ${range}, got -1.`));
    expect(() => GapMap.fromBlocks([0], [0.5], 2)).toThrow(new Error(`Gap map position of block 0 ${range}, got 0.5.`));
    expect(() => GapMap.fromBlocks([0], [0], 2 ** 31)).toThrow(new Error(`Gap map end ${range}, got 2147483648.`));
  });

  it('accepts a row that reaches the last representable column and rejects one past it', () => {
    const map = GapMap.fromBlocks([MAX_GAP_MAP_COORDINATE - 3], [0], 3);
    expect(map.endColumn).toBe(MAX_GAP_MAP_COORDINATE);
    expect(map.positionAt(MAX_GAP_MAP_COORDINATE - 1)).toBe(2);
    expect(map.positionAt(MAX_GAP_MAP_COORDINATE)).toBeNull();
    expect(() => GapMap.fromBlocks([MAX_GAP_MAP_COORDINATE - 3], [0], 4)).toThrow(
      new Error(`Gap map end column must be an integer from 0 to ${MAX_GAP_MAP_COORDINATE}, got 2147483648.`),
    );
  });

  it('handles a residue whose column and position are both the last representable ones', () => {
    const last = MAX_GAP_MAP_COORDINATE - 1;
    const map = GapMap.fromBlocks([last], [last], MAX_GAP_MAP_COORDINATE);
    expect([map.start, map.end, map.endColumn]).toEqual([last, MAX_GAP_MAP_COORDINATE, MAX_GAP_MAP_COORDINATE]);
    expect(map.columnOf(last)).toBe(last);
    expect(map.positionAt(last)).toBe(last);
    expect(map.positionAtOrAfter(0)).toBe(last);
    expect(visited(map, 0, MAX_GAP_MAP_COORDINATE)).toEqual([[last, last, 1]]);
  });

  it('stores the values it checked, even when the input would answer differently through its iterator', () => {
    const columns = {
      length: 1,
      0: 0,
      *[Symbol.iterator](): Generator<number> {
        yield -1;
      },
    };
    expect(visited(GapMap.fromBlocks(columns, [0], 1), -5, 5)).toEqual([[0, 0, 1]]);
  });

  it('rejects a block index outside the map', () => {
    expect(() => TWO_BLOCKS.blockLength(2)).toThrow(new Error('No block 2 in a gap map of 2 blocks.'));
    expect(() => TWO_BLOCKS.blockColumn(-1)).toThrow(new Error('No block -1 in a gap map of 2 blocks.'));
    expect(() => GapMap.EMPTY.blockPosition(0)).toThrow(new Error('No block 0 in a gap map of 0 blocks.'));
  });
});

describe('GapMap.positionAt', () => {
  it('answers on both sides of every block edge', () => {
    const columns = [-1, 0, 1, 2, 4, 5, 7, 8, 12, 13, 1000];
    expect(columns.map(column => TWO_BLOCKS.positionAt(column))).toEqual([
      null,
      null,
      null,
      0,
      2,
      null,
      null,
      3,
      7,
      null,
      null,
    ]);
  });

  it('reports positions in the untrimmed sequence', () => {
    expect([1, 2, 4, 5, 7, 9, 10].map(column => TRIMMED.positionAt(column))).toEqual([null, 1, 3, null, 4, 6, null]);
  });

  it('finds nothing in an empty map', () => {
    expect(GapMap.EMPTY.positionAt(0)).toBeNull();
  });
});

describe('GapMap.columnOf', () => {
  it('returns the column of each placed residue', () => {
    expect([0, 2, 3, 7].map(position => TWO_BLOCKS.columnOf(position))).toEqual([2, 4, 8, 12]);
  });

  it('returns null outside the placed range', () => {
    expect([-1, 8].map(position => TWO_BLOCKS.columnOf(position))).toEqual([null, null]);
    expect([0, 1, 6, 7].map(position => TRIMMED.columnOf(position))).toEqual([null, 2, 9, null]);
    expect(GapMap.EMPTY.columnOf(0)).toBeNull();
  });
});

describe('GapMap.positionAtOrAfter', () => {
  it('returns the residue in the column, or the next one to the right', () => {
    const columns = [-5, 0, 2, 3, 5, 7, 8, 9, 13, 100];
    expect(columns.map(column => TWO_BLOCKS.positionAtOrAfter(column))).toEqual([0, 0, 0, 1, 3, 3, 3, 4, 8, 8]);
  });

  it('starts at the first placed residue and stops at the end of the placed range', () => {
    expect([0, 5, 10].map(column => TRIMMED.positionAtOrAfter(column))).toEqual([1, 4, 7]);
  });

  it('counts the residues between two columns', () => {
    expect(TWO_BLOCKS.positionAtOrAfter(10) - TWO_BLOCKS.positionAtOrAfter(3)).toBe(4);
    expect(TWO_BLOCKS.positionAtOrAfter(8) - TWO_BLOCKS.positionAtOrAfter(5)).toBe(0);
  });

  it('answers 0 in an empty map', () => {
    expect(GapMap.EMPTY.positionAtOrAfter(7)).toBe(0);
  });
});

describe('GapMap.forEachBlock', () => {
  it('visits every block when the window covers the row', () => {
    expect(visited(TWO_BLOCKS, 0, 13)).toEqual([
      [2, 0, 3],
      [8, 3, 5],
    ]);
  });

  it('cuts the blocks that cross the window edges', () => {
    expect(visited(TRIMMED, 3, 9)).toEqual([
      [3, 2, 2],
      [7, 4, 2],
    ]);
  });

  it('visits nothing in a window that lies inside a gap', () => {
    expect(visited(TRIMMED, 5, 7)).toEqual([]);
  });

  it('treats the window end as exclusive and the window start as inclusive', () => {
    expect(visited(TWO_BLOCKS, 0, 2)).toEqual([]);
    expect(visited(TWO_BLOCKS, 4, 8)).toEqual([[4, 2, 1]]);
    expect(visited(TWO_BLOCKS, 5, 9)).toEqual([[8, 3, 1]]);
  });

  it('visits nothing in an empty or reversed window', () => {
    expect(visited(TWO_BLOCKS, 3, 3)).toEqual([]);
    expect(visited(TWO_BLOCKS, 9, 3)).toEqual([]);
  });

  it('visits nothing in an empty map', () => {
    expect(visited(GapMap.EMPTY, 0, 10)).toEqual([]);
  });
});

describe('occupiedWidth', () => {
  it('is the rightmost occupied column plus one, not the width of the source rows', () => {
    // Both rows are 4 columns wide in the file; nothing sits right of column 1.
    const maps = ['A---', '-C--'].map(sequence => gappedRowFromString(sequence).gaps);
    expect(occupiedWidth(maps)).toBe(2);
  });

  it('is 0 for rows of nothing but gaps and for no rows at all', () => {
    expect(occupiedWidth(['----', '----'].map(sequence => gappedRowFromString(sequence).gaps))).toBe(0);
    expect(occupiedWidth([])).toBe(0);
  });
});

/**
 * Cross-check against a row spelled out cell by cell: `cells[column]` is the index of the residue in
 * that column, or null for a gap. Every answer the map gives is recomputed here by walking the cells.
 */
describe('GapMap against a cell-by-cell row', () => {
  /** Deterministic generator, so a failure names a row that can be reproduced. */
  function createRandom(seed: number): () => number {
    let state = seed;
    return () => {
      state = (state + 0x6d2b79f5) | 0;
      let t = Math.imul(state ^ (state >>> 15), 1 | state);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  /** Lays residues `first..` out over `width` columns, each column a gap with the given probability. */
  function randomCells(random: () => number, width: number, gapRate: number, first: number): (number | null)[] {
    const cells: (number | null)[] = [];
    let position = first;
    for (let column = 0; column < width; column++) {
      cells.push(random() < gapRate ? null : position++);
    }
    return cells;
  }

  function mapOfCells(cells: readonly (number | null)[]): GapMap {
    const columns: number[] = [];
    const positions: number[] = [];
    let end = 0;
    cells.forEach((cell, column) => {
      if (cell === null) return;
      if (column === 0 || cells[column - 1] === null) {
        columns.push(column);
        positions.push(cell);
      }
      end = cell + 1;
    });
    return GapMap.fromBlocks(columns, positions, end);
  }

  function runsOfCells(cells: readonly (number | null)[], fromColumn: number, toColumn: number): Triple[] {
    const runs: Triple[] = [];
    for (let column = Math.max(fromColumn, 0); column < Math.min(toColumn, cells.length); column++) {
      const cell = cells[column];
      if (cell === null) continue;
      const last = runs[runs.length - 1];
      if (last !== undefined && last[0] + last[2] === column) {
        last[2]++;
      } else {
        runs.push([column, cell, 1]);
      }
    }
    return runs;
  }

  const random = createRandom(20261204);
  const rows: (number | null)[][] = [];
  for (const gapRate of [0, 0.15, 0.5, 0.85, 1]) {
    for (let i = 0; i < 12; i++) {
      // Every other row starts at a residue other than 0, as a row with a trimmed start does.
      rows.push(
        randomCells(random, Math.floor(random() * 26), gapRate, i % 2 === 0 ? 0 : 1 + Math.floor(random() * 5)),
      );
    }
  }

  it.each(rows.map(cells => [cells.map(cell => (cell === null ? '-' : String(cell % 10))).join(''), cells]))(
    'agrees on row "%s"',
    (_label, cells) => {
      const map = mapOfCells(cells);
      const placed = cells.filter((cell): cell is number => cell !== null);
      const start = placed.length > 0 ? placed[0] : 0;
      const end = placed.length > 0 ? placed[placed.length - 1] + 1 : 0;
      expect([map.start, map.end]).toEqual([start, end]);
      expect(map.endColumn).toBe(
        cells.reduce((width: number, cell, column) => (cell === null ? width : column + 1), 0),
      );

      for (let column = -2; column <= cells.length + 2; column++) {
        const cell = column >= 0 && column < cells.length ? cells[column] : null;
        expect(map.positionAt(column)).toBe(cell);
        const next = cells.find((candidate, index) => index >= column && candidate !== null);
        expect(map.positionAtOrAfter(column)).toBe(next ?? end);
      }

      for (let position = start - 1; position <= end; position++) {
        const column = cells.indexOf(position);
        expect(map.columnOf(position)).toBe(column < 0 ? null : column);
      }

      for (let fromColumn = -1; fromColumn <= cells.length + 1; fromColumn++) {
        for (let toColumn = -1; toColumn <= cells.length + 1; toColumn++) {
          expect(visited(map, fromColumn, toColumn)).toEqual(runsOfCells(cells, fromColumn, toColumn));
        }
      }
    },
  );
});
