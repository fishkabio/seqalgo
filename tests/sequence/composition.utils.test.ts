import { detectSequenceType, gcContent } from '../../src/sequence';

describe('detectSequenceType', () => {
  it('tells the three apart', () => {
    expect(detectSequenceType('ACGTACGTACGT')).toBe('dna');
    expect(detectSequenceType('acguacgu')).toBe('rna');
    expect(detectSequenceType('MKLVINGKTLKGEITV')).toBe('protein');
  });

  it('takes ambiguity codes for nucleotides, and says DNA when neither T nor U is there', () => {
    expect(detectSequenceType('ACGTRYSWKMBDHVN')).toBe('dna');
    expect(detectSequenceType('ACGACG')).toBe('dna');
    expect(detectSequenceType('ACGTU')).toBe('dna');
  });

  it('forgives one stray letter in twenty, and not more', () => {
    expect(detectSequenceType('ACGT'.repeat(5).slice(1) + 'E')).toBe('dna');
    expect(detectSequenceType('ACGT'.repeat(5).slice(2) + 'E')).toBe('protein');
  });

  it('is told nothing by X, gaps and digits', () => {
    expect(detectSequenceType('ACGTXXXXXXXXXXXXXXXX')).toBe('dna');
    expect(detectSequenceType('MKLVXXXXXXXXXXXXXXXX')).toBe('protein');
    expect(detectSequenceType('XXXX')).toBeNull();
    expect(detectSequenceType('--..12*')).toBeNull();
    expect(detectSequenceType('')).toBeNull();
    expect(detectSequenceType([])).toBeNull();
  });

  it('judges several sequences as one, up to a number of letters', () => {
    expect(detectSequenceType(['GGGG', 'MKLVINGK'])).toBe('protein');
    expect(detectSequenceType(['GGGG', 'MKLVINGK'], { maxLetters: 4 })).toBe('dna');
  });
});

describe('gcContent', () => {
  it('is the share among the bases that are known', () => {
    expect(gcContent('GGCA')).toBe(0.75);
    expect(gcContent('auug')).toBe(0.25);
    expect(gcContent('GC--NNRYKM')).toBe(1);
  });

  it('counts S as G or C, and W as A or T', () => {
    expect(gcContent('SW')).toBe(0.5);
    expect(gcContent('SSSw')).toBe(0.75);
  });

  it('is null without a known base', () => {
    expect(gcContent('NNN')).toBeNull();
    expect(gcContent('')).toBeNull();
  });
});
