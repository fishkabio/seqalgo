import { buildPileup } from '../../src/pileup/pileup';
import { PlacedRead, ReferenceAlignment } from '../../src/pileup/types';

function placed(name: string, sequence: string): PlacedRead {
  return { id: name, name, sequence, isReverseComplement: false, score: 0 };
}

function alignmentOf(reference: string, ...reads: string[]): ReferenceAlignment {
  return {
    reference: { name: 'ref', sequence: reference },
    reads: reads.map((sequence, i) => placed(`read${i + 1}`, sequence)),
  };
}

describe('buildPileup', () => {
  it('numbers reference positions 1-based and leaves insertion columns unnumbered', () => {
    const columns = buildPileup(alignmentOf('AC-GT', 'ACTGT'));
    expect(columns.map(c => c.refPos)).toEqual([1, 2, null, 3, 4]);
    expect(columns.map(c => c.refBase)).toEqual(['A', 'C', '-', 'G', 'T']);
  });

  it('counts only the columns a read actually spans', () => {
    const columns = buildPileup(alignmentOf('ACGT', 'AC--', '-CGT'));
    expect(columns.map(c => c.depth)).toEqual([1, 2, 1, 1]);
    expect(columns.map(c => c.counts)).toEqual([{ A: 1 }, { C: 2 }, { G: 1 }, { T: 1 }]);
  });

  it('counts an internal gap as a deletion, unlike the padding outside the read', () => {
    const columns = buildPileup(alignmentOf('ACGT', 'A-GT', '--GT'));
    expect(columns[1].depth).toBe(1);
    expect(columns[1].baseDepth).toBe(0);
    expect(columns[1].counts).toEqual({ '-': 1 });
    expect(columns[2].depth).toBe(2);
    expect(columns[2].baseDepth).toBe(2);
  });

  it('reports zero depth where no read reaches', () => {
    const columns = buildPileup(alignmentOf('ACGTAC', 'ACGT--'));
    expect(columns[4].depth).toBe(0);
    expect(columns[4].baseDepth).toBe(0);
    expect(columns[4].counts).toEqual({});
  });

  it('upper-cases the counted characters', () => {
    const columns = buildPileup(alignmentOf('ACGT', 'acgt'));
    expect(columns.map(c => c.counts)).toEqual([{ A: 1 }, { C: 1 }, { G: 1 }, { T: 1 }]);
  });

  it('keeps columns that only the reads reach, but marks them outside the reference', () => {
    const columns = buildPileup(alignmentOf('ACGT--', 'ACGTTT'));
    expect(columns.length).toBe(6);
    expect(columns[5].refBase).toBe('-');
    expect(columns[5].refPos).toBeNull();
    expect(columns[5].depth).toBe(1);
    expect(columns.map(c => c.withinReference)).toEqual([true, true, true, true, false, false]);
  });

  it('marks an insertion column BETWEEN reference bases as within the reference', () => {
    const columns = buildPileup(alignmentOf('AC-GT', 'ACTGT'));
    expect(columns.map(c => c.withinReference)).toEqual([true, true, true, true, true]);
  });

  it('marks a read overhanging the START of the reference as outside it too', () => {
    const columns = buildPileup(alignmentOf('--ACGT', 'TTACGT'));
    expect(columns.map(c => c.withinReference)).toEqual([false, false, true, true, true, true]);
  });

  it('returns bare reference columns when there are no reads', () => {
    const columns = buildPileup(alignmentOf('ACGT'));
    expect(columns.length).toBe(4);
    expect(columns.every(c => c.depth === 0)).toBe(true);
  });
});
