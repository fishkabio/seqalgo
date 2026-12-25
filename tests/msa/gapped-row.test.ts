import { GapMap } from '../../src/msa/gap-map';
import { gappedRowFromString, gappedRowToString } from '../../src/msa/gapped-row';

function blocksOf(map: GapMap): [column: number, position: number, length: number][] {
  const blocks: [number, number, number][] = [];
  for (let i = 0; i < map.blockCount; i++) {
    blocks.push([map.blockColumn(i), map.blockPosition(i), map.blockLength(i)]);
  }
  return blocks;
}

describe('gappedRowFromString', () => {
  it('splits a row into residues and blocks', () => {
    const row = gappedRowFromString('--ACG---TACGT--');
    expect(row.residues).toBe('ACGTACGT');
    expect(blocksOf(row.gaps)).toEqual([
      [2, 0, 3],
      [8, 3, 5],
    ]);
    expect(row.gaps.end).toBe(8);
  });

  it('reads a row without gaps as one block', () => {
    const row = gappedRowFromString('ACGT');
    expect(row.residues).toBe('ACGT');
    expect(blocksOf(row.gaps)).toEqual([[0, 0, 4]]);
  });

  it('reads an empty row and a row of gaps as the empty map', () => {
    expect(gappedRowFromString('')).toEqual({ residues: '', gaps: GapMap.EMPTY });
    expect(gappedRowFromString('----').gaps).toBe(GapMap.EMPTY);
    expect(gappedRowFromString('----').residues).toBe('');
  });

  it('keeps single residues apart and single gaps between them', () => {
    const row = gappedRowFromString('A-C--G');
    expect(row.residues).toBe('ACG');
    expect(blocksOf(row.gaps)).toEqual([
      [0, 0, 1],
      [2, 1, 1],
      [5, 2, 1],
    ]);
  });

  it('reads `-`, `.` and `~` alike', () => {
    const row = gappedRowFromString('.A~C-G.');
    expect(row.residues).toBe('ACG');
    expect(blocksOf(row.gaps)).toEqual([
      [1, 0, 1],
      [3, 1, 1],
      [5, 2, 1],
    ]);
  });

  it('keeps every other character as a residue, case included', () => {
    const row = gappedRowFromString('ac-GN?*Xn');
    expect(row.residues).toBe('acGN?*Xn');
    expect(blocksOf(row.gaps)).toEqual([
      [0, 0, 2],
      [3, 2, 6],
    ]);
  });
});

describe('gappedRowToString', () => {
  it('writes no trailing gap by default', () => {
    expect(gappedRowToString(gappedRowFromString('--ACG---TACGT--'))).toBe('--ACG---TACGT');
  });

  it('pads the row to the requested width', () => {
    expect(gappedRowToString(gappedRowFromString('--ACG---TACGT--'), 16)).toBe('--ACG---TACGT---');
    expect(gappedRowToString(gappedRowFromString(''), 3)).toBe('---');
  });

  it('writes an empty row as an empty string', () => {
    expect(gappedRowToString({ residues: '', gaps: GapMap.EMPTY })).toBe('');
  });

  it('writes only the residues the map places', () => {
    const row = { residues: 'xABCDEFy', gaps: GapMap.fromBlocks([2, 7], [1, 4], 7) };
    expect(gappedRowToString(row)).toBe('--ABC--DEF');
  });

  it('rejects a width that cuts the row', () => {
    expect(() => gappedRowToString(gappedRowFromString('--ACG'), 4)).toThrow(
      new Error('Width 4 does not hold a row that reaches column 5.'),
    );
    expect(() => gappedRowToString(gappedRowFromString('--ACG'), 5.5)).toThrow(
      new Error('Width 5.5 does not hold a row that reaches column 5.'),
    );
  });

  it('rejects a map that places more residues than the row has', () => {
    expect(() => gappedRowToString({ residues: 'AC', gaps: GapMap.fromBlocks([0], [0], 3) })).toThrow(
      new Error('Gap map places residues up to 3, the row has only 2.'),
    );
  });
});

describe('gapped row round trip', () => {
  const rows = [
    '',
    '-',
    'A',
    '----',
    'ACGT',
    '-ACGT',
    'ACGT-',
    '--AC--GT--',
    'A-C-G-T',
    '-A-C-G-T-',
    'A..C~~G--T',
    '~~~acgt...',
    'MKV--LL*--?X',
  ];

  it.each(rows)('returns "%s" with its gaps written as `-`', sequence => {
    const expected = sequence.replace(/[.~]/g, '-');
    expect(gappedRowToString(gappedRowFromString(sequence), sequence.length)).toBe(expected);
  });
});
