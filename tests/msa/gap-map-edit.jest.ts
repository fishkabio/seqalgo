import { GapMap, MAX_GAP_MAP_COORDINATE } from '../../src/msa/gap-map';
import {
  emptyColumns,
  insertRowGaps,
  removeAllRowGaps,
  removeRowColumns,
  removeRowGaps,
  replaceRowWindow,
  reverseRow,
  roomToShift,
  rowWindow,
  shiftRowResidues,
  trimRow,
} from '../../src/msa/gap-map-edit';
import { gappedRowFromString, gappedRowToString } from '../../src/msa/gapped-row';

/** The map of a row written with its gaps. */
const map = (row: string): GapMap => gappedRowFromString(row).gaps;

/** An edit of a written row, as the row it gives — with no trailing gaps, which a map does not know of. */
function edited(row: string, edit: (gaps: GapMap) => GapMap | null): string | null {
  const { residues, gaps } = gappedRowFromString(row);
  const result = edit(gaps);
  return result && gappedRowToString({ residues, gaps: result }, result.endColumn);
}

const trimmed = (row: string): string => row.replace(/-+$/, '');

describe('insertRowGaps', () => {
  it('moves what stands in the column, and to the right of it', () => {
    expect(edited('AC-GT', gaps => insertRowGaps(gaps, 1, 2))).toBe('A--C-GT');
    expect(edited('AC-GT', gaps => insertRowGaps(gaps, 0, 1))).toBe('-AC-GT');
    // In a gap: the gap grows.
    expect(edited('AC-GT', gaps => insertRowGaps(gaps, 2, 2))).toBe('AC---GT');
    expect(edited('AC-GT', gaps => insertRowGaps(gaps, 3, 2))).toBe('AC---GT');
  });

  it('changes nothing past the last residue, or when there is nothing to insert', () => {
    const row = map('AC-GT');
    expect(insertRowGaps(row, 5, 3)).toBe(row);
    expect(insertRowGaps(row, 1, 0)).toBe(row);
    expect(insertRowGaps(GapMap.EMPTY, 0, 4)).toBe(GapMap.EMPTY);
  });

  it('is refused when a residue would leave the columns a map can hold', () => {
    expect(insertRowGaps(map('AC'), 1, MAX_GAP_MAP_COORDINATE)).toBeNull();
    expect(insertRowGaps(map('AC'), 1, MAX_GAP_MAP_COORDINATE - 2)).not.toBeNull();
    expect(insertRowGaps(map('AC'), 1, MAX_GAP_MAP_COORDINATE - 1)).toBeNull();
  });

  it('takes no fraction and no negative count', () => {
    expect(() => insertRowGaps(map('AC'), 0.5, 1)).toThrow();
    expect(() => insertRowGaps(map('AC'), 0, -1)).toThrow();
  });
});

describe('removeRowGaps', () => {
  it('takes the gaps of the window out: the residues in it close up, the rest follows', () => {
    expect(edited('A--C-GT', gaps => removeRowGaps(gaps, 1, 3))).toBe('AC-GT');
    expect(edited('A--C-GT', gaps => removeRowGaps(gaps, 1, 2))).toBe('A-C-GT');
    // Residues in the window stay in it, and the gaps outside stay where they were among the residues.
    expect(edited('A--C-G-T', gaps => removeRowGaps(gaps, 0, 5))).toBe('ACG-T');
    expect(edited('--A-', gaps => removeRowGaps(gaps, 0, 9))).toBe('A');
  });

  it('changes nothing in a window with no gap before the last residue', () => {
    const row = map('AC-GT');
    expect(removeRowGaps(row, 0, 2)).toBe(row);
    expect(removeRowGaps(row, 5, 90)).toBe(row);
    expect(removeRowGaps(row, 3, 3)).toBe(row);
    expect(removeRowGaps(row, -4, 2)).toBe(row);
  });
});

describe('shiftRowResidues', () => {
  it('moves the residues of the window and no others', () => {
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 1, 2, 2))).toBe('A--CGT');
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 4, 5, -1))).toBe('AC-G-T');
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 4, 6, 3))).toBe('AC-----GT');
    // Two blocks in one window keep the gap between them.
    expect(edited('-A-C--G', gaps => shiftRowResidues(gaps, 1, 4, 2))).toBe('---A-CG');
  });

  it('is refused where a neighbour or the edge is in the way', () => {
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 1, 2, 3))).toBeNull();
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 0, 1, -1))).toBeNull();
    expect(edited('AC--GT', gaps => shiftRowResidues(gaps, 0, 1, 1))).toBeNull();
  });

  it('leaves a row with no residue in the window as it is, however far it is asked to go', () => {
    const row = map('AC--GT');
    expect(shiftRowResidues(row, 2, 4, 50)).toBe(row);
    expect(shiftRowResidues(row, 1, 3, 0)).toBe(row);
  });
});

describe('roomToShift', () => {
  it('counts the gaps up to the neighbour, or to the edge', () => {
    const row = map('--AC---GT');
    expect(roomToShift(row, 2, 4, 'left')).toBe(2);
    expect(roomToShift(row, 2, 4, 'right')).toBe(3);
    // Part of a block: the rest of it is the neighbour.
    expect(roomToShift(row, 3, 4, 'left')).toBe(0);
    expect(roomToShift(row, 3, 4, 'right')).toBe(3);
    expect(roomToShift(row, 7, 9, 'right')).toBe(MAX_GAP_MAP_COORDINATE - 9);
    // A window wider than what is in it: the room is the residues', not the window's.
    expect(roomToShift(row, 1, 6, 'left')).toBe(2);
    expect(roomToShift(row, 1, 6, 'right')).toBe(3);
    expect(roomToShift(row, 4, 7, 'left')).toBe(Infinity);
  });
});

describe('columns', () => {
  it('are empty where no row has a residue', () => {
    const rows = ['A-C--', '--CG-'].map(map);
    expect(emptyColumns(rows, 5)).toEqual([1, 4]);
    expect(emptyColumns([], 3)).toEqual([0, 1, 2]);
    expect(emptyColumns(rows, 0)).toEqual([]);
  });

  it('are taken out of a row, and what is to the right of them follows', () => {
    expect(edited('A--C-G', gaps => removeRowColumns(gaps, [1, 4]))).toBe('A-CG');
    expect(edited('A--C-G', gaps => removeRowColumns(gaps, [1, 2, 4]))).toBe('ACG');
    const row = map('A--C');
    expect(removeRowColumns(row, [])).toBe(row);
    expect(removeRowColumns(row, [4, 5])).toBe(row);
  });

  it('are not taken out from under a residue', () => {
    expect(removeRowColumns(map('A--C'), [3])).toBeNull();
    expect(removeRowColumns(map('ACG'), [1])).toBeNull();
    expect(() => removeRowColumns(map('A--C'), [2, 1])).toThrow();
    expect(() => removeRowColumns(map('--A'), [-1])).toThrow();
  });
});

describe('removeAllRowGaps', () => {
  it('leaves the residues, from the first column on', () => {
    expect(edited('--A-CG-T', removeAllRowGaps)).toBe('ACGT');
    const row = map('ACGT');
    expect(removeAllRowGaps(row)).toBe(row);
    expect(removeAllRowGaps(GapMap.EMPTY)).toBe(GapMap.EMPTY);
    // Trimmed ends stay trimmed.
    const ends = GapMap.fromBlocks([2, 7], [1, 4], 7);
    expect([removeAllRowGaps(ends).start, removeAllRowGaps(ends).end, removeAllRowGaps(ends).endColumn]).toEqual([
      1, 7, 6,
    ]);
  });
});

describe('trimRow', () => {
  it('keeps what stands in the window, and leaves the rest of the residues out of the map', () => {
    const { residues, gaps } = gappedRowFromString('AC-GT-A');
    const kept = trimRow(gaps, 1, 5);
    expect(gappedRowToString({ residues, gaps: kept }, 7)).toBe('-C-GT--');
    expect([kept.start, kept.end]).toEqual([1, 4]);
    expect(trimRow(gaps, 0, 7)).toBe(gaps);
    expect(trimRow(gaps, 2, 3)).toBe(GapMap.EMPTY);
    // Trimmed again, it is what is left of both.
    expect(gappedRowToString({ residues, gaps: trimRow(kept, 4, 7) }, 7)).toBe('----T--');
  });
});

describe('reverseRow', () => {
  it('is the row read backwards, in the columns it was in', () => {
    const read = (row: string): string => {
      const { residues, gaps } = gappedRowFromString(row);
      const backwards = residues.split('').reverse().join('');
      return gappedRowToString({ residues: backwards, gaps: reverseRow(gaps, residues.length) }, row.length);
    };
    expect(read('--AB-C--D-')).toBe('--D--C-BA-');
    expect(read('ABCD')).toBe('DCBA');
    expect(read('---')).toBe('---');
  });

  it('keeps trimmed ends trimmed, at the other end, and read twice is what it was', () => {
    // Residues 1..3 and 4..6 of eight: 0 and 7 are trimmed off.
    const row = GapMap.fromBlocks([2, 7], [1, 4], 6);
    const back = reverseRow(row, 8);
    expect([back.start, back.end]).toEqual([2, 7]);
    expect(reverseRow(back, 8)).toEqual(row);
    expect(() => reverseRow(row, 5)).toThrow();
  });
});

describe('a window of a row', () => {
  const row = map('AC-GTA-CG');

  it('is a row of its own', () => {
    expect(rowWindow(row, 1, 5)).toEqual(map('C-GT'));
    expect(rowWindow(row, 2, 3)).toBe(GapMap.EMPTY);
  });

  it('can be laid out anew, wider or narrower, and the rest follows', () => {
    expect(edited('AC-GTA-CG', gaps => replaceRowWindow(gaps, 1, 5, map('C--G-T'), 7))).toBe('AC--G-T-A-CG');
    expect(edited('AC-GTA-CG', gaps => replaceRowWindow(gaps, 1, 5, map('CGT'), 3))).toBe('ACGTA-CG');
    // A window past the last residue, and one with nothing in it.
    expect(edited('AC', gaps => replaceRowWindow(gaps, 5, 8, GapMap.EMPTY, 1))).toBe('AC');
    expect(edited('AC-GTA-CG', gaps => replaceRowWindow(gaps, 2, 3, GapMap.EMPTY, 4))).toBe('AC----GTA-CG');
  });

  it('only of the residues that are there, and in as many columns as they take', () => {
    expect(replaceRowWindow(row, 1, 5, map('CG'), 9)).toBeNull();
    expect(replaceRowWindow(row, 1, 5, map('CGTA'), 9)).toBeNull();
    expect(replaceRowWindow(row, 1, 5, map('C-GT'), 3)).toBeNull();
    expect(replaceRowWindow(row, 1, 5, GapMap.fromBlocks([0], [1], 4), 9)).toBeNull();
  });

  it('put back as it was changes nothing', () => {
    for (let from = 0; from < 9; from++) {
      for (let to = from; to < 12; to++) {
        expect(replaceRowWindow(row, from, to, rowWindow(row, from, to), to - from)).toEqual(row);
      }
    }
  });
});

/**
 * Against edits made by hand on the written row, one character at a time — a different way of doing
 * the same, with nothing in common with blocks.
 */
describe('every edit, on random rows', () => {
  let seed = 11;
  const random = (below: number): number => {
    seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
    return (seed >>> 8) % below;
  };
  const randomRow = (): string =>
    Array.from({ length: 1 + random(14) }, () => (random(3) === 0 ? '-' : 'ABCDEFGH'[random(8)])).join('');
  const pad = (row: string, length: number): string => row.padEnd(length, '-');

  it('gives the row the same edit by hand gives', () => {
    let shifted = 0;
    let refused = 0;
    for (let round = 0; round < 5000; round++) {
      const row = randomRow();
      const from = random(row.length + 2);
      const to = from + random(6);

      const count = random(4);
      const wide = pad(row, from);
      expect(edited(row, gaps => insertRowGaps(gaps, from, count))).toBe(
        trimmed(wide.slice(0, from) + '-'.repeat(count) + wide.slice(from)),
      );

      const window = pad(row, to);
      expect(edited(row, gaps => removeRowGaps(gaps, from, to))).toBe(
        trimmed(window.slice(0, from) + window.slice(from, to).replace(/-/g, '') + window.slice(to)),
      );

      // A shift by hand: one step at a time, each residue of the window to the next cell if that is free.
      const delta = random(9) - 4;
      const cells = pad(row, row.length + 10).split('');
      let moving = cells
        .map((cell, column) => ({ cell, column }))
        .filter(({ cell, column }) => cell !== '-' && column >= from && column < to);
      const step = Math.sign(delta);
      let blocked = false;
      for (let taken = 0; taken < Math.abs(delta) && moving.length > 0 && !blocked; taken++) {
        const still = cells.map((cell, column) => cell !== '-' && !moving.some(other => other.column === column));
        blocked = moving.some(({ column }) => column + step < 0 || still[column + step]);
        if (blocked) break;
        for (const { column } of moving) cells[column] = '-';
        moving = moving.map(({ cell, column }) => ({ cell, column: column + step }));
        for (const { cell, column } of moving) cells[column] = cell;
      }
      expect(edited(row, gaps => shiftRowResidues(gaps, from, to, delta))).toBe(
        blocked ? null : trimmed(cells.join('')),
      );
      if (blocked) refused++;
      else if (moving.length > 0 && delta !== 0) shifted++;

      const gone = [...new Set(Array.from({ length: random(4) }, () => random(row.length)))].sort((a, b) => a - b);
      expect(edited(row, gaps => removeRowColumns(gaps, gone))).toBe(
        gone.some(column => row[column] !== '-')
          ? null
          : trimmed(
              row
                .split('')
                .filter((_, column) => !gone.includes(column))
                .join(''),
            ),
      );
    }
    // The rounds were about something.
    expect(shifted).toBeGreaterThan(300);
    expect(refused).toBeGreaterThan(300);
  });

  it('trims, reverses and replaces a window the way it is done by hand', () => {
    const scatter = (residues: string): string =>
      residues
        .split('')
        .map(residue => '-'.repeat(random(3)) + residue)
        .join('') + '-'.repeat(random(3));
    for (let round = 0; round < 3000; round++) {
      const row = randomRow();
      const from = random(row.length + 2);
      const to = from + random(6);
      expect(edited(row, gaps => trimRow(gaps, from, to))).toBe(
        trimmed(row.replace(/./g, (cell, column: number) => (column >= from && column < to ? cell : '-'))),
      );

      const { residues, gaps } = gappedRowFromString(row);
      const backwards = residues.split('').reverse().join('');
      const [, lead = '', body = ''] = /^(-*)(.*?)-*$/.exec(row) ?? [];
      const reversed = reverseRow(gaps, residues.length);
      expect(gappedRowToString({ residues: backwards, gaps: reversed }, reversed.endColumn)).toBe(
        trimmed(lead + body.split('').reverse().join('')),
      );

      const wide = pad(row, to);
      const inner = scatter(wide.slice(from, to).replace(/-/g, ''));
      expect(edited(row, of => replaceRowWindow(of, from, to, map(inner), inner.length))).toBe(
        trimmed(wide.slice(0, from) + inner + wide.slice(to)),
      );
    }
  });

  it('can be taken back', () => {
    for (let round = 0; round < 2000; round++) {
      const row = randomRow();
      const gaps = map(row);
      const column = random(row.length);
      const count = 1 + random(3);
      const inserted = insertRowGaps(gaps, column, count);
      expect(inserted && removeRowGaps(inserted, column, column + count)).toEqual(gaps);
      const from = random(row.length);
      const to = from + 1 + random(5);
      const delta = random(7) - 3;
      const moved = shiftRowResidues(gaps, from, to, delta);
      if (!moved || moved === gaps) continue;
      // The window moved along holds the same residues only if none was in the way on that side.
      const first = gaps.columnOf(gaps.positionAtOrAfter(from)) ?? 0;
      let last = first;
      gaps.forEachBlock(from, to, (start, _position, length) => (last = start + length - 1));
      expect(shiftRowResidues(moved, first + delta, last + delta + 1, -delta)).toEqual(gaps);
    }
  });
});
