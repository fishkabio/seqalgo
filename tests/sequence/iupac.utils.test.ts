import {
  findMinimalIupacCode,
  IUPAC_NUCLEOTIDES_LIST,
  iupacMatches,
  NUCLEOTIDES_TO_IUPAC,
} from '../../src/sequence/iupac.utils';

describe('IUPAC_NUCLEOTIDES_LIST', () => {
  it('maps each code to the bases it represents', () => {
    expect(IUPAC_NUCLEOTIDES_LIST.A).toEqual(['A']);
    expect(IUPAC_NUCLEOTIDES_LIST.R).toEqual(['A', 'G']);
    expect(IUPAC_NUCLEOTIDES_LIST.Y).toEqual(['C', 'T']);
    expect(IUPAC_NUCLEOTIDES_LIST.B).toEqual(['C', 'G', 'T']);
    expect(IUPAC_NUCLEOTIDES_LIST.N).toEqual(['A', 'C', 'G', 'T']);
  });
});

describe('NUCLEOTIDES_TO_IUPAC', () => {
  it('maps a sorted base set back to its IUPAC code', () => {
    expect(NUCLEOTIDES_TO_IUPAC.A).toBe('A');
    expect(NUCLEOTIDES_TO_IUPAC.AG).toBe('R'); // A,G -> R
    expect(NUCLEOTIDES_TO_IUPAC.CT).toBe('Y'); // C,T -> Y
    expect(NUCLEOTIDES_TO_IUPAC.CGT).toBe('B'); // C,G,T -> B
    expect(NUCLEOTIDES_TO_IUPAC.ACGT).toBe('N'); // A,C,G,T -> N
  });

  it('is the inverse of IUPAC_NUCLEOTIDES_LIST under sorted-join keys', () => {
    for (const [code, bases] of Object.entries(IUPAC_NUCLEOTIDES_LIST)) {
      const key = [...bases].sort().join('');
      expect(NUCLEOTIDES_TO_IUPAC[key]).toBe(code);
    }
  });
});

describe('iupacMatches', () => {
  it('matches identical bases, in any case', () => {
    expect(iupacMatches('A', 'A')).toBe(true);
    expect(iupacMatches('a', 'A')).toBe(true);
  });

  it('matches when the base sets intersect', () => {
    expect(iupacMatches('R', 'A')).toBe(true); // R = A/G
    expect(iupacMatches('A', 'N')).toBe(true);
    expect(iupacMatches('R', 'Y')).toBe(false); // A/G vs C/T
    expect(iupacMatches('A', 'C')).toBe(false);
  });

  it('never matches a gap, not even another gap', () => {
    expect(iupacMatches('-', 'A')).toBe(false);
    expect(iupacMatches('A', '-')).toBe(false);
    expect(iupacMatches('-', '-')).toBe(false);
  });

  it('lets a non-IUPAC character match only itself', () => {
    expect(iupacMatches('Z', 'Z')).toBe(true);
    expect(iupacMatches('Z', 'A')).toBe(false);
  });
});

describe('findMinimalIupacCode', () => {
  it('returns the exact code for a set that has one', () => {
    expect(findMinimalIupacCode(['A'])).toBe('A');
    expect(findMinimalIupacCode(['A', 'G'])).toBe('R');
    expect(findMinimalIupacCode(['G', 'A'])).toBe('R');
    expect(findMinimalIupacCode(['C', 'G', 'T'])).toBe('B');
    expect(findMinimalIupacCode(['A', 'C', 'G', 'T'])).toBe('N');
  });

  it('ignores duplicates and case', () => {
    expect(findMinimalIupacCode(['a', 'A', 'g'])).toBe('R');
  });

  it('falls back to the narrowest covering code for a set with no exact match', () => {
    // 'RY' is not a base set of any code; the narrowest code covering both R and Y is N.
    expect(findMinimalIupacCode(['R', 'Y'])).toBe('N');
  });

  it('returns N for nothing at all', () => {
    expect(findMinimalIupacCode([])).toBe('N');
  });
});
