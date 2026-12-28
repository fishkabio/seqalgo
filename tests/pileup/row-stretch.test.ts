import { Sequence } from '../../src/alignment/types';
import { needleAlign } from '../../src/needle';
import { buildBayesianConsensus } from '../../src/pileup/bayesian-consensus';
import { CigarPlacement, parseCigar, placeFromCigar } from '../../src/pileup/cigar-placement';
import { buildConsensus } from '../../src/pileup/consensus';
import { alignReadsToReference, toPlacement } from '../../src/pileup/needle-aligner';
import { buildPileup } from '../../src/pileup/pileup';
import { summarizePlacement } from '../../src/pileup/placement';
import { alignReadsBySeeding } from '../../src/pileup/seeded-aligner';
import { characterAt, frameReference, fullRow, trimStretch } from '../../src/pileup/stretch';
import { ReadSequence, ReferenceAlignment } from '../../src/pileup/types';
import { reverseComplement } from '../../src/sequence';
import * as fullWidth from './full-width';
import { rowsOf } from './rows';

/** Reproducible draws: a failure names its seed. */
class Draw {
  constructor(private state: number) {}

  /** A whole number below `limit`. */
  below(limit: number): number {
    this.state = (this.state + 0x6d2b79f5) | 0;
    let t = Math.imul(this.state ^ (this.state >>> 15), 1 | this.state);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return Math.floor((((t ^ (t >>> 14)) >>> 0) / 4294967296) * limit);
  }

  chance(percent: number): boolean {
    return this.below(100) < percent;
  }

  bases(length: number, alphabet = 'ACGT'): string {
    return Array.from({ length }, () => alphabet[this.below(alphabet.length)]).join('');
  }
}

/** A target; now and then with ambiguity codes, or in lower case. */
function drawReference(draw: Draw, length: number): string {
  const sequence = draw.bases(length, draw.chance(20) ? 'ACGTACGTACGTNRY' : 'ACGT');
  return draw.chance(15) ? sequence.toLowerCase() : sequence;
}

/** A piece of the target as a sequencer would return it: errors, foreign ends, either strand. */
function drawRead(draw: Draw, target: string, index: number): ReadSequence {
  const from = draw.chance(25) ? 0 : draw.below(target.length - 20);
  const length = 20 + draw.below(draw.chance(20) ? target.length : 80);
  let sequence = '';
  for (const base of target.slice(from, from + length)) {
    if (draw.chance(3)) continue;
    sequence += draw.chance(3) ? draw.bases(1, 'ACGTNR') : base;
    if (draw.chance(4)) sequence += draw.bases(1 + draw.below(4));
  }
  if (draw.chance(30)) sequence = draw.bases(1 + draw.below(30)) + sequence;
  if (draw.chance(30)) sequence += draw.bases(1 + draw.below(30));
  if (draw.chance(8)) sequence = draw.bases(40);
  if (draw.chance(2)) sequence = '';
  if (draw.chance(10)) sequence = sequence.toLowerCase();
  if (draw.chance(45)) sequence = reverseComplement(sequence);
  return { id: `r${index}`, name: `read ${index % 3}`, sequence };
}

/** A record a mapper could have written: clips, insertions and deletions, no deletion at an end. */
function drawPlacement(draw: Draw, target: string, index: number): CigarPlacement {
  const start = draw.chance(20) ? 0 : draw.below(target.length - 10);
  let residue = start;
  let sequence = '';
  let cigar = '';
  const insert = (op: string): void => {
    const length = 1 + draw.below(4);
    sequence += draw.bases(length);
    cigar += `${length}${op}`;
  };
  const match = (): void => {
    const length = Math.min(1 + draw.below(25), target.length - residue);
    for (const base of target.slice(residue, residue + length)) {
      sequence += draw.chance(4) ? draw.bases(1, 'ACGTN') : draw.chance(4) ? '=' : base;
    }
    cigar += `${length}${draw.chance(80) ? 'M' : draw.chance(50) ? '=' : 'X'}`;
    residue += length;
  };
  if (draw.chance(10)) cigar += '7H';
  if (draw.chance(15)) insert('S');
  if (draw.chance(15)) insert('I');
  match();
  while (residue < target.length && draw.chance(70)) {
    if (draw.chance(50)) insert('I');
    // A second run after the same residue: files hold such records too.
    if (draw.chance(10)) insert('I');
    const deleted = 1 + draw.below(4);
    if (draw.chance(40) && residue + deleted < target.length) {
      cigar += `${deleted}D`;
      residue += deleted;
      if (draw.chance(30)) insert('I');
    }
    match();
  }
  if (draw.chance(15)) insert('I');
  if (draw.chance(15)) insert('S');
  // Now and then a record that does not fit, to be refused by both.
  if (draw.chance(4)) sequence += 'A';
  return {
    id: `r${index}`,
    name: `read ${index}`,
    sequence,
    start,
    cigar: parseCigar(cigar),
    isReverseComplement: draw.chance(50),
  };
}

/** Everything read off a block: the same from the stretches as from the rows as wide as the block. */
function expectSameBlock(draw: Draw, block: ReferenceAlignment, old: fullWidth.ReferenceAlignment): void {
  expect(block.reference).toEqual(old.reference);
  expect(rowsOf(block)).toEqual(old.reads.map(row => row.sequence));
  expect(block.reads.map(({ id, name, isReverseComplement, score }) => [id, name, isReverseComplement, score])).toEqual(
    old.reads.map(({ id, name, isReverseComplement, score }) => [id, name, isReverseComplement, score]),
  );
  for (const { start, gapped } of block.reads) expect(trimStretch(start, gapped)).toEqual({ start, gapped });

  const frame = frameReference(block.reference.sequence);
  expect(block.reads.map(row => summarizePlacement(frame, row))).toEqual(
    old.reads.map(row => fullWidth.summarizePlacement(old.reference.sequence, row.sequence)),
  );

  const columns = buildPileup(block);
  expect(columns).toEqual(fullWidth.buildPileup(old));
  expect(buildConsensus(columns)).toBe(buildConsensus(fullWidth.buildPileup(old)));

  const qualities = block.reads.map(row =>
    draw.chance(20) ? undefined : Array.from({ length: row.gapped.length }, () => draw.below(45)),
  );
  const options = { minDepth: draw.below(3) };
  expect(
    buildBayesianConsensus(
      block.reference.sequence,
      block.reads.map((row, i) => ({ ...row, quality: qualities[i] })),
      options,
    ),
  ).toEqual(
    fullWidth.buildBayesianConsensus(
      old.reference.sequence,
      old.reads.map((row, i) => ({ sequence: row.sequence, quality: qualities[i] })),
      options,
    ),
  );
}

describe('rows kept on their own stretch say what rows as wide as the block said', () => {
  const OPTIONS = [
    {},
    { neutralN: true, thresholds: { minCoverage: 0 } },
    { thresholds: { minCoverage: 0, minIdentity: 0 } },
    { gapAnchor: '3-prime' as const, thresholds: { minCoverage: 0 } },
  ];

  function drawTarget(draw: Draw): Sequence {
    const sequence = drawReference(draw, 60 + draw.below(400));
    // A repeat, for the reads whose seeds cannot decide.
    return { name: 'target', sequence: draw.chance(25) ? sequence + sequence.slice(0, 50) : sequence };
  }

  it.each([
    ['aligned against the whole reference', alignReadsToReference, fullWidth.alignReadsToReference],
    ['placed by their seeds', alignReadsBySeeding, fullWidth.alignReadsBySeeding],
  ])('reads %s', (_, align, alignFullWidth) => {
    for (let seed = 1; seed <= 150; seed++) {
      const draw = new Draw(seed);
      const target = drawTarget(draw);
      const reads = Array.from({ length: draw.below(12) }, (__, i) => drawRead(draw, target.sequence, i));
      const options = OPTIONS[seed % OPTIONS.length];
      const result = align(target, reads, options);
      // The aligner reads a target in upper case; 1.20.0 mixed the two cases in one row.
      const old = alignFullWidth({ ...target, sequence: target.sequence.toUpperCase() }, reads, options);
      expect(result.unmapped, `seed ${seed}`).toEqual(old.unmapped);
      expectSameBlock(draw, result.alignment, old.alignment);
    }
  });

  it('a read hanging off the edge of the window it was aligned in', () => {
    for (let seed = 1; seed <= 500; seed++) {
      const draw = new Draw(seed);
      const target = { name: 'target', sequence: draw.bases(120) };
      const read = { ...drawRead(draw, target.sequence, 0), sequence: '' };
      const at = draw.below(80);
      read.sequence = draw.bases(draw.below(6)) + target.sequence.slice(at, at + 40) + draw.bases(draw.below(6));
      // Often narrower than the read, now and then up to an end of the reference.
      const from = draw.chance(20) ? 0 : Math.max(0, at - 5 + draw.below(15));
      const to = draw.chance(20) ? 120 : Math.min(120, at + 25 + draw.below(25));
      const aligned = needleAlign(target.sequence.slice(from, to), read.sequence);
      expect(toPlacement(target, read, aligned, from, false).stats, `seed ${seed}`).toEqual(
        fullWidth.summarizePlacement(
          target.sequence.slice(0, from) + aligned.seqA + target.sequence.slice(to),
          '-'.repeat(from) + aligned.seqB + '-'.repeat(120 - to),
        ),
      );
    }
  });

  it('reads a mapper placed', () => {
    for (let seed = 1; seed <= 500; seed++) {
      const draw = new Draw(seed);
      const target = { name: 'target', sequence: drawReference(draw, 30 + draw.below(200)) };
      const placements = Array.from({ length: draw.below(12) }, (__, i) => drawPlacement(draw, target.sequence, i));
      const result = placeFromCigar(target, placements);
      const old = fullWidth.placeFromCigar(target, placements);
      expect(result.rejected, `seed ${seed}`).toEqual(old.rejected);
      expect(result.stats).toEqual(old.stats);
      expectSameBlock(draw, result.alignment, old.alignment);
    }
  });
});

describe('a reference that comes with gaps', () => {
  it.each([
    ['whole', alignReadsToReference],
    ['by seeds', alignReadsBySeeding],
  ])('is aligned and laid out without them: %s', (_, align) => {
    const sequence = new Draw(3).bases(80);
    const target = { name: 'target', sequence: `${sequence.slice(0, 40)}-${sequence.slice(40)}` };
    const { alignment, unmapped } = align(target, [{ id: 'r', name: 'r', sequence }], {
      thresholds: { minCoverage: 1 },
    });
    expect(unmapped).toEqual([]);
    expect(alignment.reference.sequence).toBe(sequence);
    expect(rowsOf(alignment)).toEqual([sequence]);
  });
});

describe('a row on its own stretch', () => {
  it('starts and ends on a base', () => {
    expect(trimStretch(5, '--AC-G-')).toEqual({ start: 7, gapped: 'AC-G' });
    expect(trimStretch(5, '---')).toEqual({ start: 0, gapped: '' });
  });

  it('is a gap in every column it does not reach', () => {
    const row = { start: 2, gapped: 'A-C' };
    expect([0, 1, 2, 3, 4, 5].map(column => characterAt(row, column)).join('')).toBe('--A-C-');
  });

  it('is written as wide as the block', () => {
    expect(fullRow({ start: 2, gapped: 'A-C' }, 7)).toBe('--A-C--');
    expect(fullRow({ start: 0, gapped: '' }, 3)).toBe('---');
    expect(() => fullRow({ start: 2, gapped: 'A-C' }, 4)).toThrow();
  });
});
