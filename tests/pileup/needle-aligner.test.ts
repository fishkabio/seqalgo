import { alignReadsToReference, createNeedleAligner } from '../../src/pileup/needle-aligner';
import { ReadSequence } from '../../src/pileup/types';
import { removeGaps, reverseComplement } from '../../src/sequence';
import { rowOf } from './rows';

const REFERENCE = { name: 'target', sequence: 'ATGGCACTTAGCCGTATTCAGGACTTGCCATGAGCTTACC' };

function read(name: string, sequence: string): ReadSequence {
  return { id: name, name, sequence };
}

describe('alignReadsToReference', () => {
  it('places a forward read on its own subregion, leaving the rest of the reference free', () => {
    const fragment = REFERENCE.sequence.slice(8, 30);
    const { alignment, unmapped } = alignReadsToReference(REFERENCE, [read('fwd', fragment)]);

    expect(unmapped).toEqual([]);
    expect(alignment.reads.length).toBe(1);
    expect(alignment.reads[0].isReverseComplement).toBe(false);
    expect(removeGaps(alignment.reads[0].gapped)).toBe(fragment);
    // The read occupies exactly the columns it came from; everything else is free end gap.
    expect(rowOf(alignment, 0)).toBe('-'.repeat(8) + fragment + '-'.repeat(10));
  });

  it('flips a reverse read and stores it in reference orientation', () => {
    const fragment = REFERENCE.sequence.slice(8, 30);
    const { alignment, unmapped } = alignReadsToReference(REFERENCE, [read('rev', reverseComplement(fragment))]);

    expect(unmapped).toEqual([]);
    expect(alignment.reads[0].isReverseComplement).toBe(true);
    expect(removeGaps(alignment.reads[0].gapped)).toBe(fragment);
  });

  it('does not flip a read when both orientations score the same', () => {
    // A palindrome aligns identically either way; the forward orientation must win the tie.
    const { alignment } = alignReadsToReference({ name: 'p', sequence: 'GAATTC' }, [read('pal', 'GAATTC')]);
    expect(alignment.reads[0].isReverseComplement).toBe(false);
  });

  it('gives every read the same column coordinate, opening a column for any read insertion', () => {
    const withInsertion = REFERENCE.sequence.slice(4, 24).slice(0, 10) + 'TTT' + REFERENCE.sequence.slice(14, 24);
    const { alignment } = alignReadsToReference(REFERENCE, [
      read('plain', REFERENCE.sequence.slice(2, 22)),
      read('ins', withInsertion),
    ]);

    const width = alignment.reference.sequence.length;
    expect(rowOf(alignment, 0)).toBe(
      '--' + REFERENCE.sequence.slice(2, 14) + '---' + REFERENCE.sequence.slice(14, 22) + '-'.repeat(18),
    );
    // The insertion widened the block past the plain reference length.
    expect(width).toBeGreaterThan(REFERENCE.sequence.length);
    expect(removeGaps(alignment.reference.sequence)).toBe(REFERENCE.sequence);
  });

  it('refuses a read that does not belong to this target instead of stacking it', () => {
    const { alignment, unmapped } = alignReadsToReference(REFERENCE, [read('alien', 'TTTTTTTTTTTTTTTTTTTT')]);
    expect(alignment.reads).toEqual([]);
    expect(unmapped.length).toBe(1);
    expect(unmapped[0].name).toBe('alien');
    expect(unmapped[0].reason === 'low-identity' || unmapped[0].reason === 'low-coverage').toBe(true);
  });

  it('reports an empty read without touching the aligner', () => {
    const { alignment, unmapped } = alignReadsToReference(REFERENCE, [read('blank', '')]);
    expect(alignment.reads).toEqual([]);
    expect(unmapped).toEqual([{ id: 'blank', name: 'blank', reason: 'empty', coverage: 0, identity: 0 }]);
  });

  it('keeps the reference and no reads for an empty read list', () => {
    const { alignment, unmapped } = alignReadsToReference(REFERENCE, []);
    expect(alignment.reference.sequence).toBe(REFERENCE.sequence);
    expect(alignment.reads).toEqual([]);
    expect(unmapped).toEqual([]);
  });

  it('preserves each read id through placement', () => {
    const { alignment } = alignReadsToReference(REFERENCE, [
      { id: 'id-1', name: 'same-name', sequence: REFERENCE.sequence.slice(0, 20) },
      { id: 'id-2', name: 'same-name', sequence: REFERENCE.sequence.slice(15, 35) },
    ]);
    expect(alignment.reads.map(r => r.id)).toEqual(['id-1', 'id-2']);
  });

  it('rejects an empty reference outright', () => {
    expect(() => alignReadsToReference({ name: 'empty', sequence: '' }, [])).toThrow();
  });
});

describe('createNeedleAligner', () => {
  it('exposes what was run so a result stays traceable', () => {
    const aligner = createNeedleAligner();
    expect(aligner.id).toBe('needle');
    expect(aligner.description).toContain('gapopen=10');
    expect(aligner.description).toContain('gapextend=0.5');
  });

  it('aligns through the interface exactly as the function does', () => {
    const fragment = REFERENCE.sequence.slice(8, 30);
    const direct = alignReadsToReference(REFERENCE, [read('fwd', fragment)]);
    const viaInterface = createNeedleAligner().align(REFERENCE, [read('fwd', fragment)]);
    expect(viaInterface).toEqual(direct);
  });

  it('carries the thresholds it was created with', () => {
    const fragment = REFERENCE.sequence.slice(0, 6);
    const permissive = createNeedleAligner({ thresholds: { minCoverage: 0.1 } }).align(REFERENCE, [
      read('tip', fragment),
    ]);
    const strict = createNeedleAligner({ thresholds: { minCoverage: 0.5 } }).align(REFERENCE, [read('tip', fragment)]);
    expect(permissive.alignment.reads.length).toBe(1);
    expect(strict.alignment.reads).toEqual([]);
    expect(strict.unmapped[0].reason).toBe('low-coverage');
  });
});
