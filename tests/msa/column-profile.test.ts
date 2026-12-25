import {
  ColumnSummary,
  countColumns,
  summarizeColumns,
  thresholdConsensus,
  votingResidues,
} from '../../src/msa/column-profile';
import { GapMap } from '../../src/msa/gap-map';
import { gappedRowFromString } from '../../src/msa/gapped-row';

function rows(...sequences: string[]): ReturnType<typeof gappedRowFromString>[] {
  return sequences.map(gappedRowFromString);
}

/** Rows holding a letter in a column, read back out of the flat table. */
function letterCount(counts: ReturnType<typeof countColumns>, column: number, letter: string): number {
  return counts.letters[column * 26 + letter.charCodeAt(0) - 65];
}

function consensusOf(summary: ColumnSummary): string {
  return [...summary.consensus].map(code => (code === 0 ? ' ' : String.fromCharCode(code))).join('');
}

/** The most frequent residues of a column, spelled out. */
function modalOf(summary: ColumnSummary, column: number): string {
  let residues = '';
  for (let residue = 0; residue < 26; residue++) {
    if (summary.modal[column] & (1 << residue)) residues += String.fromCharCode(65 + residue);
  }
  return residues;
}

describe('countColumns', () => {
  it('counts letters with the case folded, and other residues apart', () => {
    const counts = countColumns(rows('Ac*', 'aG?', '-g1'), 3);
    expect(counts.width).toBe(3);
    expect(counts.rowCount).toBe(3);
    expect(letterCount(counts, 0, 'A')).toBe(2);
    expect(letterCount(counts, 1, 'C')).toBe(1);
    expect(letterCount(counts, 1, 'G')).toBe(2);
    expect([...counts.others]).toEqual([0, 0, 3]);
    // Nothing else was counted anywhere: 2 + 3 letters in all.
    expect(counts.letters.reduce((sum, value) => sum + value, 0)).toBe(5);
  });

  it('counts nothing where a row has a gap or has ended', () => {
    const counts = countColumns(rows('A--A', 'A', '.~AA'), 4);
    expect([0, 1, 2, 3].map(column => letterCount(counts, column, 'A'))).toEqual([2, 0, 1, 2]);
  });

  it('leaves out what stands past the width', () => {
    const counts = countColumns(rows('ACGT'), 2);
    expect(letterCount(counts, 0, 'A')).toBe(1);
    expect(letterCount(counts, 1, 'C')).toBe(1);
    expect(counts.letters.reduce((sum, value) => sum + value, 0)).toBe(2);
  });

  it('reads a row whose map starts past its first residue from where the map says', () => {
    // A row trimmed at the front: residues 3..5 of "TTTACG" stand in columns 2..4.
    const trimmed = { residues: 'TTTACG', gaps: GapMap.fromBlocks([2], [3], 6) };
    const counts = countColumns([trimmed], 4);
    expect([letterCount(counts, 2, 'A'), letterCount(counts, 3, 'C')]).toEqual([1, 1]);
    // Neither the residues before the map nor the one past the width.
    expect(counts.letters.reduce((sum, value) => sum + value, 0)).toBe(2);
  });

  it('refuses a row whose map places residues it does not have', () => {
    expect(() => countColumns([{ residues: 'AC', gaps: GapMap.fromBlocks([0], [0], 3) }], 3)).toThrow();
  });

  it('counts an alignment with no rows or no columns as empty', () => {
    expect(countColumns([], 3).letters.every(value => value === 0)).toBe(true);
    expect(countColumns(rows('ACGT'), 0).letters.length).toBe(0);
    expect(() => countColumns([], -1)).toThrow();
    expect(() => countColumns([], 1.5)).toThrow();
  });
});

describe('votingResidues', () => {
  it('lets the four bases vote, and U as T', () => {
    const votes = votingResidues('nucleotide');
    expect([...'ACGTU'].map(base => votes[base.charCodeAt(0)])).toEqual([0, 2, 6, 19, 19]);
    expect([...'acgtu'].map(base => votes[base.charCodeAt(0)])).toEqual([0, 2, 6, 19, 19]);
    expect([...'NRYKMSWBDHVX-?*'].every(code => votes[code.charCodeAt(0)] === -1)).toBe(true);
  });

  it('lets the twenty amino acids vote, with selenocysteine and pyrrolysine, and no ambiguity code', () => {
    const votes = votingResidues('protein');
    const voting = [...'ABCDEFGHIJKLMNOPQRSTUVWXYZ'].filter(residue => votes[residue.charCodeAt(0)] >= 0);
    expect(voting.join('')).toBe('ACDEFGHIKLMNOPQRSTUVWY');
    expect(votes['u'.charCodeAt(0)]).toBe(20);
    expect([...'BJXZ*?-'].every(code => votes[code.charCodeAt(0)] === -1)).toBe(true);
  });

  it("hands out a table of the caller's own", () => {
    votingResidues('nucleotide')['A'.charCodeAt(0)] = -1;
    expect(votingResidues('nucleotide')['A'.charCodeAt(0)]).toBe(0);
    expect(consensusOf(summarizeColumns(countColumns(rows('A'), 1), 'nucleotide'))).toBe('A');
  });
});

describe('summarizeColumns: nucleotides', () => {
  // Five rows, eight columns; the last row ends after two.
  const summary = summarizeColumns(
    countColumns(rows('ACGT-ACN', 'ACGA-ACG', 'aCTA--CG', 'ACTU-RC-', 'AC'), 8),
    'nucleotide',
  );

  it('names the most frequent residue, and the code of a tie', () => {
    // G and T tie in column 2 (K); A ties with T — one T and one U — in column 3 (W).
    expect(consensusOf(summary)).toBe('ACKW ACG');
    expect([0, 1, 2, 3, 4, 5, 6, 7].map(column => modalOf(summary, column))).toEqual([
      'A',
      'C',
      'GT',
      'AT',
      '',
      'A',
      'C',
      'G',
    ]);
    expect([...summary.modalCount]).toEqual([5, 5, 2, 2, 0, 2, 4, 2]);
  });

  it('tells the rows that vote from the rows that only hold something', () => {
    // R in column 5 and N in column 7 are rows with a residue and no vote.
    expect([...summary.voting]).toEqual([5, 5, 4, 4, 0, 2, 4, 2]);
    expect([...summary.occupied]).toEqual([5, 5, 4, 4, 0, 3, 4, 3]);
  });

  it('scores agreement among the votes, scaled by the share of rows that vote', () => {
    // Columns 2 and 3: two residues, two votes each — entropy 1 of a possible 2 — in 4 rows of 5.
    // Columns 5 and 7: two votes that agree, of 5 rows. Column 6: four that agree, of 5.
    expect([...summary.conservation]).toEqual([1, 1, 0.4, 0.4, 0, 0.4, 0.8, 0.4]);
  });

  it('writes a column of mostly U with U, and one of mostly T with T', () => {
    const rna = summarizeColumns(countColumns(rows('UT', 'UT', 'TU', 'uT'), 2), 'nucleotide');
    expect(consensusOf(rna)).toBe('UT');
    expect([modalOf(rna, 0), modalOf(rna, 1)]).toEqual(['T', 'T']);
    // T and U are one residue: every row agrees.
    expect([...rna.modalCount]).toEqual([4, 4]);
    expect([...rna.conservation]).toEqual([1, 1]);
    // As many of one as of the other: T.
    expect(consensusOf(summarizeColumns(countColumns(rows('U', 'T'), 1), 'nucleotide'))).toBe('T');
  });

  it('spells a winner with U only when the winner is T', () => {
    // U outnumbers T here, and neither wins: the consensus is A, as the modal set says.
    const summary = summarizeColumns(countColumns(rows('A', 'A', 'U'), 1), 'nucleotide');
    expect(consensusOf(summary)).toBe('A');
    expect(modalOf(summary, 0)).toBe('A');
    expect(summary.modalCount[0]).toBe(2);
    // A tie that T takes part in has a code, and the code has no U form.
    expect(consensusOf(summarizeColumns(countColumns(rows('A', 'U'), 1), 'nucleotide'))).toBe('W');
  });

  it('scores by depth as well as by proportions', () => {
    // Two rows that differ agree on nothing; twice the rows in the same proportions agree by half.
    const two = summarizeColumns(countColumns(rows('A', 'C'), 1), 'nucleotide');
    const four = summarizeColumns(countColumns(rows('A', 'A', 'C', 'C'), 1), 'nucleotide');
    expect([two.conservation[0], four.conservation[0]]).toEqual([0, 0.5]);
  });

  it('gives a tie of three bases its code, and of all four N', () => {
    const tied = summarizeColumns(countColumns(rows('AA', 'CC', 'GG', '-T'), 2), 'nucleotide');
    expect(consensusOf(tied)).toBe('VN');
    // No two rows agree: nothing is conserved, however many rows vote.
    expect([...tied.conservation]).toEqual([0, 0]);
  });
});

describe('summarizeColumns: proteins', () => {
  const counts = countColumns(rows('MKDIL*', 'MRNLL?', 'MKDXIB', 'mRNJ-U'), 6);
  const summary = summarizeColumns(counts, 'protein');

  it('names the most frequent residue; a tied pair by its code, any other tie by X', () => {
    // K/R have no code (X), D/N are B, I/L are J; the one vote of the last column is selenocysteine.
    expect(consensusOf(summary)).toBe('MXBJLU');
    expect([...summary.modalCount]).toEqual([4, 2, 2, 1, 2, 1]);
    expect([...summary.voting]).toEqual([4, 4, 4, 2, 3, 1]);
    expect([...summary.occupied]).toEqual([4, 4, 4, 4, 3, 4]);
  });

  it('scores the columns', () => {
    const scores = [...summary.conservation];
    // Two residues, two votes each, of four rows: entropy 1 of log2(4) = 2.
    expect(scores.slice(0, 3)).toEqual([1, 0.5, 0.5]);
    // I and L, one vote each: the two votes disagree as much as two votes can.
    expect(scores[3]).toBe(0);
    // L, L, I of four rows: entropy 0.918296 of log2(3) = 1.584963, times 3/4.
    expect(scores[4]).toBeCloseTo(0.3154649, 6);
    // One vote of four rows.
    expect(scores[5]).toBe(0.25);
  });

  it('reads the same counts differently as nucleotides', () => {
    const asBases = summarizeColumns(counts, 'nucleotide');
    // M, K, R, D, N are ambiguity codes there; of the rest only U (as T) is a base.
    expect(consensusOf(asBases)).toBe('     U');
    expect([...asBases.voting]).toEqual([0, 0, 0, 0, 0, 1]);
    expect([...asBases.occupied]).toEqual([4, 4, 4, 4, 3, 4]);
  });
});

describe('summarizeColumns: edges', () => {
  it('calls a single row conserved where it has a residue', () => {
    const summary = summarizeColumns(countColumns(rows('A-N'), 3), 'nucleotide');
    expect(consensusOf(summary)).toBe('A  ');
    expect([...summary.conservation]).toEqual([1, 0, 0]);
  });

  it('handles an alignment with no rows', () => {
    const summary = summarizeColumns(countColumns([], 2), 'protein');
    expect(consensusOf(summary)).toBe('  ');
    expect([...summary.conservation]).toEqual([0, 0]);
  });

  it('scores every column of all-different residues exactly zero', () => {
    for (let depth = 2; depth <= 20; depth++) {
      const summary = summarizeColumns(countColumns(rows(...'ACDEFGHIKLMNPQRSTVWY'.slice(0, depth)), 1), 'protein');
      expect(summary.conservation[0]).toBe(0);
    }
  });

  it('scores a column more diverse than twenty amino acids zero, like one exactly that diverse', () => {
    const all = summarizeColumns(countColumns(rows(...'ACDEFGHIKLMNPQRSTVWYUO'), 1), 'protein');
    expect(all.voting[0]).toBe(22);
    expect(all.conservation[0]).toBe(0);
    expect(consensusOf(all)).toBe('X');
    // One residue twice among the twenty-two: a winner, and still past the bottom of the scale.
    const leaning = summarizeColumns(countColumns(rows(...'AACDEFGHIKLMNPQRSTVWYUO'), 1), 'protein');
    expect(consensusOf(leaning)).toBe('A');
    expect(leaning.modalCount[0]).toBe(2);
    expect(leaning.conservation[0]).toBe(0);
  });
});

describe('thresholdConsensus', () => {
  const at = (percent: number, ...sequences: string[]): string => {
    const width = Math.max(...sequences.map(sequence => sequence.length));
    return thresholdConsensus(summarizeColumns(countColumns(rows(...sequences), width), 'nucleotide'), percent);
  };

  it('keeps a symbol held by the threshold of all rows, and puts N where it is not', () => {
    // Column 0: A in all four. Column 1: A in three of four, 75%. Column 2: A, A, C, G — 50%.
    expect(at(0, 'AAA', 'AAA', 'ACC', 'AAG')).toBe('AAA');
    expect(at(75, 'AAA', 'AAA', 'ACC', 'AAG')).toBe('AAN');
    expect(at(76, 'AAA', 'AAA', 'ACC', 'AAG')).toBe('ANN');
    expect(at(100, 'AAA', 'AAA', 'ACC', 'AAG')).toBe('ANN');
  });

  it('counts gaps against the symbol, and is a gap where more than half of the rows have one', () => {
    // Column 1: two gaps of four — not more than half — and A in the other two: 50% of all rows.
    expect(at(50, 'AA', 'AA', 'A-', 'A-')).toBe('AA');
    expect(at(51, 'AA', 'AA', 'A-', 'A-')).toBe('AN');
    // Three gaps of four.
    expect(at(0, 'AA', 'A-', 'A-', 'A-')).toBe('A-');
    // Nothing but gaps, and a column no row reaches.
    expect(at(0, 'A-', 'A-', 'A')).toBe('A-');
    expect(thresholdConsensus(summarizeColumns(countColumns([], 2), 'nucleotide'), 0)).toBe('--');
  });

  it('counts every row of a tie for the symbol that stands for them', () => {
    // Two A and two G: an R that all four rows hold.
    expect(at(100, 'A', 'A', 'G', 'G')).toBe('R');
  });

  it('is exact at a threshold that is a whole share of the rows', () => {
    const ten = [...'AAAAAAACCC'];
    expect(at(70, ...ten)).toBe('A');
    expect(at(71, ...ten)).toBe('N');
  });

  it('puts the unknown where no row votes, X of a protein', () => {
    expect(at(0, 'N', 'N')).toBe('N');
    const protein = summarizeColumns(countColumns(rows('MK', 'MR'), 2), 'protein');
    expect(thresholdConsensus(protein, 100)).toBe('MX');
  });

  it('takes a whole percentage only', () => {
    const summary = summarizeColumns(countColumns(rows('A'), 1), 'nucleotide');
    expect(() => thresholdConsensus(summary, 50.5)).toThrow();
    expect(() => thresholdConsensus(summary, 101)).toThrow();
  });
});
