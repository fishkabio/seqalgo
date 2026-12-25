import { buildPileup } from '../../src/pileup/pileup';
import { PlacedRead, ReferenceAlignment } from '../../src/pileup/types';
import { callVariants } from '../../src/pileup/variants';

function alignmentOf(reference: string, ...reads: string[]): ReferenceAlignment {
  return {
    reference: { name: 'ref', sequence: reference },
    reads: reads.map<PlacedRead>((sequence, i) => ({
      id: `read${i + 1}`,
      name: `read${i + 1}`,
      sequence,
      isReverseComplement: false,
      score: 0,
    })),
  };
}

function columnsOf(reference: string, ...reads: string[]): ReturnType<typeof buildPileup> {
  return buildPileup(alignmentOf(reference, ...reads));
}

describe('callVariants', () => {
  it('calls a substitution with the fraction of the reads that carry it', () => {
    const variants = callVariants(columnsOf('ACGT', 'ACGT', 'AAGT', 'AAGT'));
    expect(variants.length).toBe(1);
    expect(variants[0].col).toBe(1);
    expect(variants[0].refPos).toBe(2);
    expect(variants[0].refBase).toBe('C');
    expect(variants[0].altBase).toBe('A');
    expect(variants[0].count).toBe(2);
    expect(variants[0].depth).toBe(3);
    expect(variants[0].fraction).toBe(2 / 3);
    expect(variants[0].kind).toBe('sub');
  });

  it('calls a deletion', () => {
    const variants = callVariants(columnsOf('ACGT', 'ACGT', 'A-GT'));
    expect(variants.length).toBe(1);
    expect(variants[0].kind).toBe('del');
    expect(variants[0].refPos).toBe(2);
    expect(variants[0].altBase).toBe('-');
    expect(variants[0].fraction).toBe(0.5);
  });

  it('calls an insertion, and does not call the reads that lack it', () => {
    const variants = callVariants(columnsOf('AC-GT', 'AC-GT', 'ACTGT'));
    expect(variants.length).toBe(1);
    expect(variants[0].kind).toBe('ins');
    expect(variants[0].refPos).toBeNull();
    expect(variants[0].refBase).toBe('-');
    expect(variants[0].altBase).toBe('T');
    expect(variants[0].fraction).toBe(0.5);
  });

  it('does not call an IUPAC-compatible base a substitution', () => {
    expect(callVariants(columnsOf('ACGT', 'AMGT'))).toEqual([]);
    expect(callVariants(columnsOf('AMGT', 'ACGT'))).toEqual([]);
  });

  it('returns every allele over threshold, strongest first within a column', () => {
    const variants = callVariants(columnsOf('ACGT', 'AAGT', 'AAGT', 'AGGT', 'ACGT'), { minFraction: 0.2 });
    expect(variants.map(v => v.altBase)).toEqual(['A', 'G']);
    expect(variants.map(v => v.count)).toEqual([2, 1]);
  });

  it('honours the fraction, count and depth thresholds', () => {
    const columns = columnsOf('ACGT', 'ACGT', 'ACGT', 'ACGT', 'AAGT');
    expect(callVariants(columns, { minFraction: 0.2 }).length).toBe(1);
    expect(callVariants(columns, { minFraction: 0.3 })).toEqual([]);
    expect(callVariants(columns, { minFraction: 0.2, minCount: 2 })).toEqual([]);
    expect(callVariants(columns, { minFraction: 0.2, minDepth: 5 })).toEqual([]);
  });

  it('ignores columns nothing covers', () => {
    expect(callVariants(columnsOf('ACGTAC', 'ACGT--'))).toEqual([]);
  });

  it('does not call a read overhanging the reference as a run of insertions', () => {
    // The single most misleading false positive available: a 1 kb Sanger read on a 400 bp amplicon
    // would otherwise report every base past the amplicon's end as its own insertion variant.
    expect(callVariants(columnsOf('--ACGT--', 'TTACGTTT'))).toEqual([]);
  });

  it('still calls a genuine insertion between two reference bases', () => {
    const variants = callVariants(columnsOf('--AC-GT--', 'TTACTGTTT'));
    expect(variants.length).toBe(1);
    expect(variants[0].kind).toBe('ins');
    expect(variants[0].altBase).toBe('T');
  });
});
