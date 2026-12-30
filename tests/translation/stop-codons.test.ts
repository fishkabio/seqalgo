import { getGeneticCode, hasStopCodon } from '../../src/translation';

describe('hasStopCodon', () => {
  it('finds the stops of the standard code in the first frame', () => {
    for (const stop of ['TAA', 'TAG', 'TGA', 'uaa']) expect(hasStopCodon(`ATG${stop}`)).toBe(true);
    expect(hasStopCodon('ATGAAA')).toBe(false);
    expect(hasStopCodon('ATGT')).toBe(false);
    expect(hasStopCodon('')).toBe(false);
  });

  it('looks through the frames it is asked for', () => {
    expect(hasStopCodon('GTAAG')).toBe(false);
    expect(hasStopCodon('GTAAG', { frames: 3 })).toBe(true);
    expect(hasStopCodon('TTACCC', { frames: 3 })).toBe(false);
    expect(hasStopCodon('TTACCC', { frames: 6 })).toBe(true); // The other strand is GGG TAA.
  });

  it('forgives only the stop the strand ends with', () => {
    expect(hasStopCodon('ATGTAA', { ignoreTerminal: true })).toBe(false);
    expect(hasStopCodon('ATGTAACCC', { ignoreTerminal: true })).toBe(true);
    expect(hasStopCodon('TTACCC', { frames: 6, ignoreTerminal: true })).toBe(false);
    // The last whole codon of the second frame, with a base after it.
    expect(hasStopCodon('ATAAC', { frames: 3, ignoreTerminal: true })).toBe(true);
  });

  it('reads the genetic code it is given', () => {
    // NCBI table 2, vertebrate mitochondria: TGA is Trp, AGA and AGG are stops.
    const geneticCode = getGeneticCode(2);
    expect(hasStopCodon('ATGTGA', { geneticCode })).toBe(false);
    expect(hasStopCodon('ATGAGA', { geneticCode })).toBe(true);
    expect(hasStopCodon('ATGAGA')).toBe(false);
  });

  it('drops gaps out of the frame, and keeps the place of a base that is not known', () => {
    expect(hasStopCodon('AT-G TA.A')).toBe(true);
    expect(hasStopCodon('ATG?TAAGG')).toBe(false);
    expect(hasStopCodon('ATGNTAA')).toBe(false);
    expect(hasStopCodon('ATGTRA')).toBe(false);
  });
});
