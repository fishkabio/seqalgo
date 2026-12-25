import { DistanceError, identityTo, pairwiseDistances, pairwiseIdentity } from '../../src/msa/distance';
import { GapMap } from '../../src/msa/gap-map';
import { gappedRowFromString } from '../../src/msa/gapped-row';

function rows(...sequences: string[]): ReturnType<typeof gappedRowFromString>[] {
  return sequences.map(gappedRowFromString);
}

function thrown(run: () => unknown): DistanceError {
  try {
    run();
  } catch (error) {
    if (error instanceof DistanceError) return error;
    throw error;
  }
  throw new Error('nothing was thrown');
}

describe('pairwiseDistances', () => {
  it('compares each pair at the columns where both rows hold a residue', () => {
    // Every pair shares exactly one column: 0 and 1 agree there, 1 and 2 agree, 0 and 2 differ.
    const result = pairwiseDistances(rows('A-A', 'AA-', '-AC'), 3, 'nucleotide', 'p-distance');
    expect(result.size).toBe(3);
    expect(Array.from(result.compared)).toEqual([0, 1, 1, 1, 0, 1, 1, 1, 0]);
    expect(Array.from(result.mismatches)).toEqual([0, 0, 1, 0, 0, 0, 1, 0, 0]);
    expect(Array.from(result.values)).toEqual([0, 0, 1, 0, 0, 0, 1, 0, 0]);
  });

  it('counts the share of differing sites, folding case and taking T and U for one base', () => {
    // Ten columns compared, three differ.
    const result = pairwiseDistances(rows('ACGTACGTAC', 'acguTTTTAC'), 10, 'nucleotide', 'p-distance');
    expect([result.compared[1], result.mismatches[1], result.values[1]]).toEqual([10, 3, 0.3]);
  });

  it('leaves a column out for a pair when either row has an ambiguity code there', () => {
    // Columns 1 and 3 hold N or R in one row: eight columns compared, two of them differ.
    const result = pairwiseDistances(rows('ACGTACGTAC', 'ANGRACGTTT'), 10, 'nucleotide', 'p-distance');
    expect([result.compared[1], result.mismatches[1]]).toEqual([8, 2]);
  });

  it('corrects the share by the model', () => {
    const pair = rows('ACGTACGTAC', 'ACGTACGTTT');
    // p = 0.2. Jukes–Cantor: -3/4 · ln(1 - 4/3 · 0.2).
    expect(pairwiseDistances(pair, 10, 'nucleotide', 'jukes-cantor').values[1]).toBeCloseTo(0.2326161962, 9);
    // The same letters as amino acids, Poisson: -ln(1 - 0.2).
    expect(pairwiseDistances(pair, 10, 'protein', 'poisson').values[1]).toBeCloseTo(0.2231435513, 9);
    expect(pairwiseDistances(pair, 10, 'protein', 'p-distance').values[1]).toBe(0.2);
  });

  it('reads the letters by the alphabet: an amino acid that is no base is not compared as one', () => {
    // E and L are residues of a protein and nothing among nucleotides.
    expect(pairwiseDistances(rows('AEL', 'AEK'), 3, 'protein', 'p-distance').compared[1]).toBe(3);
    expect(pairwiseDistances(rows('AEL', 'AEK'), 3, 'nucleotide', 'p-distance').compared[1]).toBe(1);
  });

  it('refuses a pair with no column in common, and names it', () => {
    const error = thrown(() => pairwiseDistances(rows('AC--', 'ACGT', '--GT'), 4, 'nucleotide', 'p-distance'));
    expect([error.reason, error.first, error.second]).toEqual(['no-overlap', 0, 2]);
    // An ambiguity code is no common ground either.
    expect(thrown(() => pairwiseDistances(rows('NN', 'AC'), 2, 'nucleotide', 'p-distance')).reason).toBe('no-overlap');
  });

  it('refuses a pair too different for the model, exactly from where the model stops', () => {
    // Three of four sites differ: Jukes–Cantor has no distance from 3/4 on.
    const saturated = thrown(() => pairwiseDistances(rows('AAAA', 'ACGT'), 4, 'nucleotide', 'jukes-cantor'));
    expect([saturated.reason, saturated.first, saturated.second]).toEqual(['saturated', 0, 1]);
    // Just below it there is one: 11 of 16.
    const close = pairwiseDistances(rows('AAAAAAAAAAAAAAAA', 'AAAAACCCCCCCCCCC'), 16, 'nucleotide', 'jukes-cantor');
    expect(close.values[1]).toBeCloseTo(-0.75 * Math.log(1 - (4 / 3) * (11 / 16)), 9);
    // The plain share has a value wherever there is something to compare.
    expect(pairwiseDistances(rows('AAAA', 'ACGT'), 4, 'nucleotide', 'p-distance').values[1]).toBe(0.75);
    // Poisson stops only where nothing agrees.
    expect(thrown(() => pairwiseDistances(rows('KK', 'LL'), 2, 'protein', 'poisson')).reason).toBe('saturated');
    expect(pairwiseDistances(rows('KKK', 'KLL'), 3, 'protein', 'poisson').values[1]).toBeCloseTo(Math.log(3), 9);
  });

  it('measures nothing for no rows and for one', () => {
    expect(pairwiseDistances([], 4, 'protein', 'poisson').size).toBe(0);
    const one = pairwiseDistances(rows('ACGT'), 4, 'nucleotide', 'jukes-cantor');
    expect(Array.from(one.values)).toEqual([0]);
  });

  it('does not read past the width, and refuses a row its map does not fit', () => {
    // The rows differ only in the column past the width.
    expect(pairwiseDistances(rows('ACGT', 'ACGA'), 3, 'nucleotide', 'p-distance').values[1]).toBe(0);
    expect(() => pairwiseDistances(rows('AC'), -1, 'nucleotide', 'p-distance')).toThrow();
    // A map that places a residue the row does not have.
    const broken = { residues: 'AC', gaps: GapMap.fromBlocks([0], [0], 3) };
    expect(() => pairwiseDistances([broken, ...rows('ACG')], 3, 'nucleotide', 'p-distance')).toThrow();
  });

  it('reads a row whose map starts past its first residue from where the map says', () => {
    // Trimmed at the front: residues 3..5 of "TTTACG" stand in columns 1..3.
    const trimmed = { residues: 'TTTACG', gaps: GapMap.fromBlocks([1], [3], 6) };
    const result = pairwiseDistances([trimmed, ...rows('-ACT')], 4, 'nucleotide', 'p-distance');
    // A and C agree; G against T differs. The three T's before the map are not there at all.
    expect([result.compared[1], result.mismatches[1]]).toEqual([3, 1]);
  });

  it('refuses a correction that is not for the alphabet', () => {
    expect(() => pairwiseDistances(rows('AAAA', 'AAAE'), 4, 'protein', 'jukes-cantor')).toThrow();
    expect(() => pairwiseDistances(rows('ACGT', 'ACGA'), 4, 'nucleotide', 'poisson')).toThrow();
    // Even with nothing to measure.
    expect(() => pairwiseDistances([], 4, 'protein', 'jukes-cantor')).toThrow();
  });
});

describe('pairwiseIdentity', () => {
  it('counts matches, compared and covered columns of every pair', () => {
    // a and b: columns 0 and 1 compared, 0 matches; 2 is a residue against a gap; 3 is a gap in both.
    const result = pairwiseIdentity(rows('ACG-', 'AT--', '----'), 4, 'nucleotide');
    expect(result.size).toBe(3);
    const at = (i: number, j: number): number[] => {
      const k = i * 3 + j;
      return [result.matches[k], result.compared[k], result.covered[k]];
    };
    expect(at(0, 1)).toEqual([1, 2, 3]);
    expect(at(1, 0)).toEqual([1, 2, 3]);
    expect(at(0, 0)).toEqual([3, 3, 3]);
    // Nothing to compare with a row of gaps — an answer all the same, not a throw.
    expect(at(0, 2)).toEqual([0, 0, 3]);
  });

  it('covers a column with a residue that does not vote, and compares it with nothing', () => {
    // The N is there, so the column counts against identity with gaps, but it is no base to compare.
    const result = pairwiseIdentity(rows('AN', 'AA'), 2, 'nucleotide');
    expect([result.matches[1], result.compared[1], result.covered[1]]).toEqual([1, 1, 2]);
  });

  it('folds case and takes T and U for one base', () => {
    const result = pairwiseIdentity(rows('acgu', 'ACGT'), 4, 'nucleotide');
    expect(result.matches[1]).toBe(4);
  });
});

describe('pairwiseIdentity of proteins and of rows that end early', () => {
  it('counts a row that ends early as gaps after its end, and compares amino acids as they are', () => {
    // b ends after two columns: column 2 is covered by a alone, column 3 by neither.
    const result = pairwiseIdentity(rows('MKV', 'MR'), 4, 'protein');
    expect([result.matches[1], result.compared[1], result.covered[1]]).toEqual([1, 2, 3]);
  });
});

describe('identityTo', () => {
  it('counts each row against the reference as pairwiseIdentity counts the pair', () => {
    const all = rows('ACG-', 'AT--', 'A-GT');
    const pairs = pairwiseIdentity(all, 4, 'nucleotide');
    const counts = identityTo(all[0], all, 4, 'nucleotide');
    counts.forEach((count, j) => {
      expect([count.matches, count.compared, count.covered]).toEqual([
        pairs.matches[j],
        pairs.compared[j],
        pairs.covered[j],
      ]);
    });
  });
});
