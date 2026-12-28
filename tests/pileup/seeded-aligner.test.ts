import { needleAlign } from '../../src/needle';
import { alignReadsToReference } from '../../src/pileup/needle-aligner';
import { alignReadsBySeeding, buildSeedIndex, createSeededAligner, seedWindow } from '../../src/pileup/seeded-aligner';
import { ReadSequence } from '../../src/pileup/types';
import { removeGaps, reverseComplement } from '../../src/sequence';

vi.mock('../../src/needle', async importOriginal => {
  const original = await importOriginal<typeof import('../../src/needle')>();
  return { ...original, needleAlign: vi.fn(original.needleAlign) };
});

/**
 * A deterministic sequence: the same target every run, and no accidental repeats to trip the seeds.
 *
 * The bases come off the HIGH bits (mulberry32), not off `state % 4`: the low bits of a linear
 * congruential generator cycle with a period of four, which produces a sequence that looks random and
 * is in fact `ACGT` over and over — every k-mer of it occurs hundreds of times, and a test written on
 * it would be a test of the repeat fallback pretending to be a test of seeding.
 */
function synthetic(length: number, seed = 7): string {
  const bases = 'ACGT';
  let out = '';
  let state = seed >>> 0;
  for (let i = 0; i < length; i++) {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = Math.imul(state ^ (state >>> 15), 1 | state);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    out += bases[((t ^ (t >>> 14)) >>> 0) % 4];
  }
  return out;
}

const TARGET = { name: 'target', sequence: synthetic(4000) };

function read(name: string, sequence: string): ReadSequence {
  return { id: name, name, sequence };
}

/**
 * The acceptance rules are turned off in both aligners here.
 *
 * The library's default refuses a read that spans under a tenth of the reference, and every read in
 * this file is 150 bases on a 4 kb target — which is the case seeding is FOR. Left on, both aligners
 * would refuse everything, both helpers would return an empty list, and every "they agree" assertion
 * below would pass by agreeing about nothing.
 */
const OPEN = { thresholds: { minCoverage: 0, minIdentity: 0 } };

/** What the plain aligner says, as the answer the seeded one has to reproduce exactly. */
function unseeded(reference: { name: string; sequence: string }, reads: readonly ReadSequence[]): string[] {
  const rows = alignReadsToReference(reference, reads, OPEN).alignment.reads.map(row => row.sequence);
  expect(rows).toHaveLength(reads.length);
  return rows;
}

function seeded(reference: { name: string; sequence: string }, reads: readonly ReadSequence[]): string[] {
  const rows = alignReadsBySeeding(reference, reads, OPEN).alignment.reads.map(row => row.sequence);
  expect(rows).toHaveLength(reads.length);
  return rows;
}

describe('buildSeedIndex', () => {
  it('indexes every position a k-mer occurs at', () => {
    const index = buildSeedIndex('ACGTACGTAC', 4);

    expect(index.get('ACGT')).toEqual([0, 4]);
    expect(index.get('CGTA')).toEqual([1, 5]);
    expect(index.get('GTAC')).toEqual([2, 6]);
  });

  it('leaves out anything that is not a plain base', () => {
    // An `N` or an IUPAC code is not an exact k-mer: indexing it would seed reads at positions the
    // read never matched, and the alignment would then be trusted to sort out a window it was lied to
    // about.
    const index = buildSeedIndex('ACGNACGT', 4);

    expect(index.has('ACGN')).toBe(false);
    expect(index.has('ACGT')).toBe(true);
  });
});

describe('seedWindow', () => {
  it('finds the stretch a read came from, and holds the whole read plus slack', () => {
    const at = 1200;
    const fragment = TARGET.sequence.slice(at, at + 150);
    const window = seedWindow(TARGET.sequence, fragment);

    expect(window).not.toBeNull();
    expect(window?.from).toBeLessThanOrEqual(at);
    expect(window?.to).toBeGreaterThanOrEqual(at + 150);
    // Small enough to be worth doing: the point of seeding is not to align against 4 kb.
    expect((window?.to ?? 0) - (window?.from ?? 0)).toBeLessThan(600);
  });

  it('says nothing about a read made of a sequence the target repeats', () => {
    // Every k-mer of it occurs twice over, so no k-mer is evidence about which copy this read is.
    // The answer is "I cannot tell", which sends the read to the full alignment — not a guess.
    const repeated = { sequence: `${synthetic(300, 11)}${synthetic(300, 11)}` };
    const fragment = repeated.sequence.slice(20, 170);

    expect(seedWindow(repeated.sequence, fragment)).toBeNull();
  });

  it('says nothing about a read shorter than one seed', () => {
    expect(seedWindow(TARGET.sequence, TARGET.sequence.slice(0, 8))).toBeNull();
  });
});

describe('alignReadsBySeeding', () => {
  it('places a clean read exactly where the plain aligner does', () => {
    const reads = [900, 1700, 2500].map(at => read(`r${at}`, TARGET.sequence.slice(at, at + 150)));

    expect(seeded(TARGET, reads)).toEqual(unseeded(TARGET, reads));
  });

  it('agrees with the plain aligner on reads carrying substitutions and indels', () => {
    // The three things an aligner is for. Each read is a real fragment with one thing done to it, and
    // the seeded answer has to be the same string as the unseeded one — same gaps, same place.
    const at = 1500;
    const fragment = TARGET.sequence.slice(at, at + 150);
    const swapped = `${fragment.slice(0, 70)}${fragment[70] === 'A' ? 'C' : 'A'}${fragment.slice(71)}`;
    const deleted = fragment.slice(0, 60) + fragment.slice(64);
    const inserted = `${fragment.slice(0, 90)}GGGG${fragment.slice(90)}`;
    const reads = [read('sub', swapped), read('del', deleted), read('ins', inserted)];

    expect(seeded(TARGET, reads)).toEqual(unseeded(TARGET, reads));
  });

  it('flips a reverse read the same way, and says so', () => {
    const at = 800;
    const fragment = TARGET.sequence.slice(at, at + 150);
    const reads = [read('rev', reverseComplement(fragment))];

    const result = alignReadsBySeeding(TARGET, reads, OPEN);

    expect(result.alignment.reads[0].isReverseComplement).toBe(true);
    expect(removeGaps(result.alignment.reads[0].sequence)).toBe(fragment);
    expect(seeded(TARGET, reads)).toEqual(unseeded(TARGET, reads));
  });

  it('looks at no more of the target for a reverse read than for a forward one', () => {
    const fragment = TARGET.sequence.slice(800, 950);
    const longestReference = (sequence: string): number => {
      vi.mocked(needleAlign).mockClear();
      alignReadsBySeeding(TARGET, [read('r', sequence)], OPEN);
      return Math.max(...vi.mocked(needleAlign).mock.calls.map(([reference]) => reference.length));
    };

    // The read and 64 bases of slack at each end.
    expect(longestReference(fragment)).toBe(278);
    expect(longestReference(reverseComplement(fragment))).toBe(278);
  });

  it('does not lose a read to seeds that match the other strand by chance', () => {
    // A substitution every 11 bases leaves the read no 12-mer of its own; the 14 bases planted in the
    // target match its reverse complement, so the only seeds it has point at the wrong place.
    const source = synthetic(150, 21);
    const other: Record<string, string> = { A: 'C', C: 'A', G: 'T', T: 'G' };
    const noisy = [...source].map((base, i) => (i % 11 === 5 ? other[base] : base)).join('');
    const decoy = reverseComplement(noisy).slice(60, 74);
    const target = {
      name: 't',
      sequence: synthetic(500, 31) + source + synthetic(500, 32) + decoy + synthetic(300, 33),
    };
    const reads = [noisy, reverseComplement(noisy)].map((sequence, i) => read(`r${i}`, sequence));

    expect(seedWindow(target.sequence, noisy)).toBeNull();
    expect(seedWindow(target.sequence, reverseComplement(noisy))).not.toBeNull();
    const thresholds = { minCoverage: 0 };
    const result = alignReadsBySeeding(target, reads, { thresholds });
    expect(result.alignment).toEqual(alignReadsToReference(target, reads, { thresholds }).alignment);
    expect(result.alignment.reads.map(row => row.isReverseComplement)).toEqual([false, true]);
  });

  it('does not take the other strand because the target repeats the right one', () => {
    // Two nearly identical forward copies silence the forward seeds; the third copy, reversed and one
    // base off, has seeds of its own and fits at 99%. The exact forward copy is still the answer.
    const fragment = synthetic(150, 21);
    const swap = (sequence: string, at: number): string =>
      `${sequence.slice(0, at)}${sequence[at] === 'A' ? 'C' : 'A'}${sequence.slice(at + 1)}`;
    const target = {
      name: 't',
      sequence:
        synthetic(200, 31) +
        fragment +
        synthetic(200, 32) +
        swap(fragment, 0) +
        synthetic(200, 33) +
        swap(reverseComplement(fragment), 75) +
        synthetic(200, 34),
    };
    const reads = [read('r', fragment)];

    expect(seedWindow(target.sequence, fragment)).toBeNull();
    expect(seedWindow(target.sequence, reverseComplement(fragment))).not.toBeNull();
    const { alignment } = alignReadsBySeeding(target, reads, OPEN);
    expect(alignment).toEqual(alignReadsToReference(target, reads, OPEN).alignment);
    expect(alignment.reads[0].isReverseComplement).toBe(false);
  });

  it('does not hang a read off the edge by seeds while its place is elsewhere', () => {
    const source = synthetic(150, 21);
    const other: Record<string, string> = { A: 'C', C: 'A', G: 'T', T: 'G' };
    const noisy = [...source].map((base, i) => (i % 11 === 5 ? other[base] : base)).join('');
    const target = {
      name: 't',
      sequence: synthetic(500, 31) + source + synthetic(500, 32) + reverseComplement(noisy).slice(0, 20),
    };
    const reads = [read('r', noisy)];
    const thresholds = { minCoverage: 0 };

    const { alignment } = alignReadsBySeeding(target, reads, { thresholds });
    expect(alignment).toEqual(alignReadsToReference(target, reads, { thresholds }).alignment);
    expect(alignment.reads[0].isReverseComplement).toBe(false);
  });

  it('places a read that hangs off the end of the target', () => {
    // The window has to reach the reference's edge, or the overhang would be aligned into the middle
    // of the target instead of past its end.
    const tail = TARGET.sequence.slice(-80) + synthetic(70, 99);
    const head = synthetic(70, 98) + TARGET.sequence.slice(0, 80);
    const reads = [read('tail', tail), read('head', head)];

    expect(seeded(TARGET, reads)).toEqual(unseeded(TARGET, reads));
  });

  it('falls back to the whole reference when the seeds cannot decide', () => {
    // A read of a repeated stretch: no k-mer of it is unique, so nothing seeds. It still has to be
    // placed, and placed where the plain aligner places it.
    const repeated = { name: 'repeat', sequence: `${synthetic(400, 11)}${synthetic(400, 11)}` };
    const fragment = repeated.sequence.slice(30, 180);
    const reads = [read('ambiguous', fragment)];

    expect(seeded(repeated, reads)).toEqual(unseeded(repeated, reads));
    expect(seeded(repeated, reads)[0]).not.toBe(undefined);
  });

  it('agrees with the plain aligner over a whole synthetic run', () => {
    // The property that matters, at the scale it matters: a hundred reads scattered over the target,
    // every one of them noisy, and not one placement allowed to differ.
    const reads: ReadSequence[] = [];
    let state = 4242;
    const next = (): number => {
      state = (state * 1103515245 + 12345) & 0x7fffffff;
      return state / 0x7fffffff;
    };
    for (let i = 0; i < 100; i++) {
      const at = Math.floor(next() * (TARGET.sequence.length - 200));
      let fragment = TARGET.sequence.slice(at, at + 150);
      // ~2% substitutions, which is where a real short read lives.
      fragment = [...fragment].map(base => (next() < 0.02 ? 'ACGT'[Math.floor(next() * 4)] : base)).join('');
      reads.push(read(`r${i}`, next() < 0.5 ? fragment : reverseComplement(fragment)));
    }

    expect(seeded(TARGET, reads)).toEqual(unseeded(TARGET, reads));
  });

  it('reports what it is, so a session can say how it was aligned', () => {
    expect(createSeededAligner().description).toContain('seeded by exact 12-mers');
    expect(createSeededAligner().id).toBe('seeded-needle');
  });

  it('refuses an empty read rather than seeding it', () => {
    const { unmapped } = alignReadsBySeeding(TARGET, [read('empty', '')], OPEN);

    expect(unmapped).toEqual([{ id: 'empty', name: 'empty', reason: 'empty', coverage: 0, identity: 0 }]);
  });
});
