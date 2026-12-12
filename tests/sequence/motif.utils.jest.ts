import { findMotif, findPeptideMotif, isIupacMotif, MotifMatch } from '../../src/sequence/motif.utils';

/** A forward-strand match, for terse expectations. */
function fwd(start: number, end: number, count = 1, mismatches = 0): MotifMatch {
  return { start, end, isReverseComplement: false, count, mismatches };
}

/** A reverse-complement-strand match. */
function rev(start: number, end: number, count = 1, mismatches = 0): MotifMatch {
  return { start, end, isReverseComplement: true, count, mismatches };
}

describe('isIupacMotif', () => {
  it('accepts non-empty IUPAC strings, case-insensitively', () => {
    expect(isIupacMotif('ACGTN')).toBe(true);
    expect(isIupacMotif('acgt')).toBe(true);
    expect(isIupacMotif('RYSWKMBDHVN')).toBe(true);
  });

  it('rejects an empty string and non-IUPAC characters', () => {
    expect(isIupacMotif('')).toBe(false);
    // U is read as T — an RNA motif is a motif — but a blank or another letter is no code.
    expect(isIupacMotif('AU')).toBe(true);
    expect(isIupacMotif('AZ')).toBe(false);
    expect(isIupacMotif('AC GT')).toBe(false);
  });
});

describe('findMotif — forward strand', () => {
  it('finds a single exact occurrence in forward coordinates', () => {
    expect(findMotif('AACGTAA', 'CGT')).toEqual([fwd(2, 5)]);
  });

  it('keeps back-to-back non-overlapping sites separate', () => {
    expect(findMotif('GAATTCGAATTC', 'GAATTC')).toEqual([fwd(0, 6), fwd(6, 12)]);
  });

  it('matches IUPAC degeneracy in the query (N matches any base)', () => {
    expect(findMotif('GGAACC', 'GGNNCC')).toEqual([fwd(0, 6)]);
  });

  it('matches a two-base ambiguity code (R = A/G)', () => {
    expect(findMotif('ATAGA', 'AR')).toEqual([fwd(2, 4)]);
  });

  it('normalizes a lowercase (soft-masked) read to uppercase', () => {
    expect(findMotif('acgt', 'ACGT')).toEqual([fwd(0, 4)]);
  });

  it('never matches across a gap character', () => {
    expect(findMotif('A-C', 'ANC')).toEqual([]);
  });

  it('lets a degenerate query match a concrete read, but not vice-versa', () => {
    // Query N matches any concrete read base.
    expect(findMotif('ACGT', 'ANGT')).toEqual([fwd(0, 4)]);
    // An ambiguous read base (N) does NOT match a concrete query position — no locator hit over unknowns.
    expect(findMotif('ANGT', 'ACGT')).toEqual([]);
    // N in both is fine (query N admits everything the read N could be).
    expect(findMotif('ANGT', 'ANGT')).toEqual([fwd(0, 4)]);
  });
});

describe('findMotif — homopolymer / periodic merging', () => {
  it('collapses overlapping hits of a homopolymer into one span with a count', () => {
    // AAA over AAAAAA hits at starts 0,1,2,3 — all overlap → a single 1..6 span.
    expect(findMotif('AAAAAA', 'AAA')).toEqual([fwd(0, 6, 4)]);
  });

  it('collapses an overlapping dinucleotide repeat', () => {
    // AT over ATATAT hits at 0,2,4 (non-overlapping) — stays three separate matches.
    expect(findMotif('ATATAT', 'AT')).toEqual([fwd(0, 2), fwd(2, 4), fwd(4, 6)]);
    // ATA over ATATAT hits at 0,2 which overlap (0..3 and 2..5) → merges 0..5, then 4? no room.
    expect(findMotif('ATATAT', 'ATA')).toEqual([fwd(0, 5, 2)]);
  });
});

describe('findMotif — reverse complement', () => {
  it('ignores the reverse strand by default', () => {
    // AAC has no forward hit here; its RC (GTT) is present but not searched.
    expect(findMotif('AACGTT', 'AAC')).toEqual([fwd(0, 3)]);
  });

  it('finds reverse-strand hits (as revcomp of the query) in forward coordinates', () => {
    // Query AAC: forward hit at 0..3; RC pattern GTT at 3..6, flagged reverse.
    expect(findMotif('AACGTT', 'AAC', { searchReverseComplement: true })).toEqual([fwd(0, 3), rev(3, 6)]);
  });

  it('merges overlapping reverse-strand hits within the reverse strand only', () => {
    // Query AA: forward none on TTTT; RC pattern TT hits 0,1,2 → one reverse span 0..4.
    expect(findMotif('TTTT', 'AA', { searchReverseComplement: true })).toEqual([rev(0, 4, 3)]);
  });
});

describe('findMotif — edge cases', () => {
  it('returns nothing for an empty query', () => {
    expect(findMotif('ACGT', '')).toEqual([]);
  });

  it('returns nothing when the query is longer than the sequence', () => {
    expect(findMotif('AC', 'ACGT')).toEqual([]);
  });

  it('throws on a non-IUPAC character in the query', () => {
    expect(() => findMotif('ACGT', 'AXG')).toThrow('Invalid IUPAC code: X');
  });

  it('throws on a letter that upper-cases to codes, as the validator rejects it', () => {
    expect(isIupacMotif('ß')).toBe(false);
    expect(() => findMotif('CC', 'ß')).toThrow();
  });

  it('validates the query before the length short-circuit (invalid + too long still throws)', () => {
    expect(() => findMotif('AC', 'AXG')).toThrow('Invalid IUPAC code: X');
  });
});

describe('findMotif — mismatches', () => {
  it('finds a site that differs in as many positions as allowed, and says how many', () => {
    // GATTC differs from GAATC in one position.
    expect(findMotif('CCGATTCCC', 'GAATC')).toEqual([]);
    expect(findMotif('CCGATTCCC', 'GAATC', { maxMismatches: 1 })).toEqual([fwd(2, 7, 1, 1)]);
  });

  it('counts a gap or an unknown symbol as a position that differs', () => {
    expect(findMotif('AC-T', 'ACGT', { maxMismatches: 1 })).toEqual([fwd(0, 4, 1, 1)]);
    expect(findMotif('AC-T', 'ACGT', { maxMismatches: 0 })).toEqual([]);
  });

  it('keeps the fewest mismatches of the hits it merges, an exact one among them', () => {
    // ACG at 0 and at 3 exactly; CGA at 1 and GAC at 2 differ from it in all three positions.
    expect(findMotif('ACGACG', 'ACG', { maxMismatches: 1 })).toEqual([fwd(0, 3, 1, 0), fwd(3, 6, 1, 0)]);
    // AAA at 0 and at 1 are each one off AAT: one span of two hits, one position off at best.
    expect(findMotif('AAAA', 'AAT', { maxMismatches: 2 })).toEqual([fwd(0, 4, 2, 1)]);
  });

  it('never lets the budget reach the length of the query: every window would be a hit', () => {
    expect(findMotif('GGGG', 'AA', { maxMismatches: 5 })).toEqual([]);
  });

  it('takes mismatches on the reverse strand too', () => {
    // The reverse complement of AAGT is ACTT; ACTA is one off it.
    expect(findMotif('GACTAG', 'AAGT', { searchReverseComplement: true, maxMismatches: 1 })).toEqual([rev(1, 5, 1, 1)]);
  });
});

describe('findMotif — RNA', () => {
  it('reads U as T, in the sequence and in the query', () => {
    expect(findMotif('GGAUCC', 'GATC')).toEqual([fwd(1, 5)]);
    expect(findMotif('GGATCC', 'GAUC')).toEqual([fwd(1, 5)]);
    expect(isIupacMotif('GAUC')).toBe(true);
  });
});

describe('findPeptideMotif', () => {
  it('finds a motif letter for letter, regardless of case', () => {
    expect(findPeptideMotif('mkTAYiak', 'TAY')).toEqual([fwd(2, 5)]);
  });

  it('lets an X of the query stand for any residue, and an X of the sequence fit only an X', () => {
    expect(findPeptideMotif('MKTAYIAK', 'TXY')).toEqual([fwd(2, 5)]);
    expect(findPeptideMotif('MKTXYIAK', 'TAY')).toEqual([]);
    expect(findPeptideMotif('MKTXYIAK', 'TXY')).toEqual([fwd(2, 5)]);
  });

  it('takes mismatches, and never across a gap or a stop without counting them', () => {
    expect(findPeptideMotif('MKTAWIAK', 'TAY', { maxMismatches: 1 })).toEqual([fwd(2, 5, 1, 1)]);
    expect(findPeptideMotif('MKT-YIAK', 'TAY', { maxMismatches: 1 })).toEqual([fwd(2, 5, 1, 1)]);
    expect(findPeptideMotif('MKT*YIAK', 'TAY')).toEqual([]);
  });

  it('returns nothing for an empty query, or one longer than the sequence', () => {
    expect(findPeptideMotif('MK', '')).toEqual([]);
    expect(findPeptideMotif('MK', 'MKT')).toEqual([]);
  });
});

describe('findMotif — RNA on both strands', () => {
  it('complements U as T: A on the other strand is a hit of U', () => {
    expect(findMotif('GAG', 'U', { searchReverseComplement: true })).toEqual([rev(1, 2)]);
    // AAGU reverse-complemented is ACTT, and ACTA is one off it.
    expect(findMotif('GACTAG', 'AAGU', { searchReverseComplement: true, maxMismatches: 1 })).toEqual([rev(1, 5, 1, 1)]);
  });

  it('reads a budget that is no number as none', () => {
    expect(findMotif('GATTC', 'GAATC', { maxMismatches: Number.NaN })).toEqual([]);
  });
});

describe('findMotif — the fewest mismatches of a merged span', () => {
  it('lowers the count of a span when a later hit in it is exact', () => {
    // CAA is one off AAA, AAA at 1 is exact: one span, no mismatch at best.
    expect(findMotif('CAAA', 'AAA', { maxMismatches: 1 })).toEqual([fwd(0, 4, 2, 0)]);
  });
});

describe('findPeptideMotif — characters outside ASCII', () => {
  it('keeps the indices of the sequence: a letter that upper-cases to two does not move them', () => {
    expect(findPeptideMotif('ßMK', 'mk')).toEqual([fwd(1, 3)]);
  });
});
