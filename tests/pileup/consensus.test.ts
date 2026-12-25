import { buildConsensus } from '../../src/pileup/consensus';
import { buildPileup } from '../../src/pileup/pileup';
import { PlacedRead, ReferenceAlignment } from '../../src/pileup/types';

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

describe('buildConsensus', () => {
  it('returns one character per alignment column', () => {
    expect(buildConsensus(columnsOf('ACGT', 'ACGT', 'ACGT'))).toBe('ACGT');
  });

  it('surfaces a real disagreement as an ambiguity code, and resolves it above threshold', () => {
    const columns = columnsOf('ACGT', 'ACGT', 'AAGT', 'AAGT');
    expect(buildConsensus(columns, { threshold: 0.25 })).toBe('AMGT');
    expect(buildConsensus(columns, { threshold: 0.5 })).toBe('AAGT');
  });

  it('splits an ambiguous read base evenly across the bases it stands for', () => {
    // R is half an A and half a G: against one clean A, A weighs 1.5 and G weighs 0.5 of baseDepth 2.
    const columns = columnsOf('AAAA', 'ARAA', 'AAAA');
    expect(buildConsensus(columns, { threshold: 0.25 })).toBe('ARAA');
    expect(buildConsensus(columns, { threshold: 0.5 })).toBe('AAAA');
  });

  it('deletes a column only on a strict majority of deletions', () => {
    expect(buildConsensus(columnsOf('ACGT', 'A-GT', 'A-GT', 'ACGT'))).toBe('A-GT');
    expect(buildConsensus(columnsOf('ACGT', 'A-GT', 'ACGT'))).toBe('ACGT');
  });

  it('marks uncovered columns rather than borrowing the reference', () => {
    expect(buildConsensus(columnsOf('ACGTAC', 'ACGT--'))).toBe('ACGTNN');
    expect(buildConsensus(columnsOf('ACGTAC', 'ACGT--'), { fillWithReference: true })).toBe('ACGTAC');
    expect(buildConsensus(columnsOf('ACGTAC', 'ACGT--'), { noCoverageChar: '-' })).toBe('ACGT--');
  });

  it('collapses an uncovered insertion column to a gap — there is no reference base to fall back on', () => {
    // Column 2 exists only because some other read carried an insertion; this read stops before it.
    expect(buildConsensus(columnsOf('AC-GT', 'AC---'), { fillWithReference: true })).toBe('AC-GT');
    expect(buildConsensus(columnsOf('AC-GT', 'AC---'))).toBe('AC-NN');
  });

  it('leaves read sequence past the end of the reference out of the consensus', () => {
    // The consensus is a consensus of the TARGET; the flanking bases are real, but not of it.
    expect(buildConsensus(columnsOf('--ACGT--', 'TTACGTTT'))).toBe('--ACGT--');
  });

  it('requires minDepth before calling a column', () => {
    expect(buildConsensus(columnsOf('ACGT', 'ACGT'), { minDepth: 2 })).toBe('NNNN');
  });
});
