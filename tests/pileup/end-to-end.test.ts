import { buildConsensus } from '../../src/pileup/consensus';
import { alignReadsToReference } from '../../src/pileup/needle-aligner';
import { buildPileup } from '../../src/pileup/pileup';
import { stretchEnd } from '../../src/pileup/stretch';
import { ReadSequence } from '../../src/pileup/types';
import { callVariants } from '../../src/pileup/variants';
import { removeGaps } from '../../src/sequence';

/**
 * The whole pipeline on the case that made the pieces disagree in practice: reads whose overhangs
 * differ in length at BOTH ends, plus a genuine insertion between two reference residues. The parts
 * are covered in isolation elsewhere; what is checked here is that the column coordinate they all
 * share still means the same thing after `combineAlignments` re-projects everything onto a reference
 * carrying the union of every read's insertions.
 */
const REFERENCE = { name: 'amplicon', sequence: 'ATGGCACTTAGCCGTATTCAGGACTTGCCATGAGCTTACC' };

function read(name: string, sequence: string): ReadSequence {
  return { id: name, name, sequence };
}

describe('align -> pileup -> variants/consensus', () => {
  // Overhangs of different lengths on each side, and only ONE of the reads carries the insertion.
  const insertionAt = 20; // after reference residue 20, between two residues — a real insertion.
  const withInsertion = REFERENCE.sequence.slice(0, insertionAt) + 'GG' + REFERENCE.sequence.slice(insertionAt);

  const reads = [
    read('long-both-ends', 'TTTTTTTT' + REFERENCE.sequence + 'AAAAAAAAAAAA'),
    read('short-left-long-right', 'TTT' + withInsertion + 'AAAAAA'),
    read('flush', REFERENCE.sequence),
  ];

  const { alignment, unmapped } = alignReadsToReference(REFERENCE, reads);
  const columns = buildPileup(alignment);

  it('places every read despite the overhangs', () => {
    expect(unmapped).toEqual([]);
    expect(alignment.reads.length).toBe(3);
  });

  it('keeps one column coordinate for every row', () => {
    const width = alignment.reference.sequence.length;
    expect(alignment.reads.every(r => stretchEnd(r) <= width)).toBe(true);
    expect(columns.length).toBe(width);
    expect(removeGaps(alignment.reference.sequence)).toBe(REFERENCE.sequence);
  });

  it('marks exactly the overhang columns as outside the reference', () => {
    const outside = columns.filter(c => !c.withinReference);
    const inside = columns.filter(c => c.withinReference);
    // The reference occupies its 40 residues plus the one insertion column opened between two of them.
    expect(inside.length).toBe(REFERENCE.sequence.length + 2);
    // The widest overhang on each side wins the flank: 8 left, 12 right.
    expect(outside.length).toBe(8 + 12);
    // And they are exactly the flanks — never a hole in the middle.
    expect(columns.findIndex(c => c.withinReference)).toBe(8);
    expect(columns.length - 1 - [...columns].reverse().findIndex(c => c.withinReference)).toBe(columns.length - 13);
  });

  it('reports the internal insertion and nothing else', () => {
    const variants = callVariants(columns, { minFraction: 0.2 });
    expect(variants.map(v => `${v.kind}:${v.altBase}:${v.count}/${v.depth}`)).toEqual(['ins:G:1/3', 'ins:G:1/3']);
  });

  it('does not let a shorter read take the blame for a longer read overhang', () => {
    // A flank is as wide as the WIDEST overhang, and a shorter one is butted against the reference
    // boundary — right-aligned on the left, left-aligned on the right. Both ends are pinned, because
    // an implementation that aligned the right flank the wrong way round would still satisfy every
    // count assertion above. Everywhere in a flank a shorter read is simply absent: padding, which
    // must reach neither depth nor the deletion counts.
    //
    //   left flank            right flank
    //   XXXXXXXX|ref|XXXXXXXXXXXX   long
    //   -----XXX|ref|XXXXXX------   short
    //   11111222       222222111111
    const leftFlank = columns.slice(0, 8);
    expect(leftFlank.map(c => c.counts['-'] ?? 0)).toEqual([0, 0, 0, 0, 0, 0, 0, 0]);
    expect(leftFlank.map(c => c.depth)).toEqual([1, 1, 1, 1, 1, 2, 2, 2]);

    const rightFlank = columns.slice(columns.length - 12);
    expect(rightFlank.map(c => c.counts['-'] ?? 0)).toEqual([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
    expect(rightFlank.map(c => c.depth)).toEqual([2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1]);
  });

  it('builds a consensus of the target only — overhangs out, minority insertion out', () => {
    const consensus = removeGaps(buildConsensus(columns, { threshold: 0.5 }));
    expect(consensus).toBe(REFERENCE.sequence);
  });

  it('carries a majority insertion into the consensus', () => {
    const majority = alignReadsToReference(REFERENCE, [
      read('a', 'TTT' + withInsertion + 'AAAAAA'),
      read('b', withInsertion + 'AA'),
      read('c', 'TTTTTTTT' + REFERENCE.sequence),
    ]);
    const consensus = removeGaps(buildConsensus(buildPileup(majority.alignment), { threshold: 0.5 }));
    expect(consensus).toBe(withInsertion);
  });
});
