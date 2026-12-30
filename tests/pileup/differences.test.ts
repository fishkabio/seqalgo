import {
  buildPileup,
  callVariants,
  countDifferences,
  frameReference,
  PlacedRead,
  readDifferences,
  ReferenceAlignment,
  summarizePlacement,
  trimStretch,
} from '../../src/pileup';
import { placedRow } from './rows';

const differencesOf = (reference: string, row: string): unknown[] =>
  readDifferences(frameReference(reference), trimStretch(0, row)).map(
    ({ kind, from, to, refBases, readBases, column }) => [kind, from, to, refBases, readBases, column],
  );

const block = (reference: string, ...rows: (string | [string])[]): ReferenceAlignment => ({
  reference: { name: 'ref', sequence: reference },
  // A row in brackets is one that was reverse complemented.
  reads: rows.map((row, i): PlacedRead => {
    const isReverseComplement = typeof row !== 'string';
    return { ...placedRow(`r${i}`, isReverseComplement ? row[0] : row), isReverseComplement };
  }),
});

const counted = (alignment: ReferenceAlignment): unknown[] =>
  countDifferences(alignment).map(({ kind, from, to, readBases, count, depth, forward, forwardDepth }) => [
    kind,
    from,
    to,
    readBases,
    `${count}/${depth}`,
    `${forward}/${forwardDepth}`,
  ]);

describe('readDifferences', () => {
  it('is empty for a read that agrees, by its codes as well', () => {
    expect(differencesOf('ACGTACGT', 'ACGTACGT')).toEqual([]);
    expect(differencesOf('ACGTACGT', 'acgtacgt')).toEqual([]);
    expect(differencesOf('ACRTACGT', 'ACGTNCGT')).toEqual([]);
    expect(differencesOf('ACGTACGT', 'ACGUACGU')).toEqual([]);
  });

  it('tells a changed base, and keeps two in a row apart', () => {
    expect(differencesOf('ACGTACGT', 'ACCAACGT')).toEqual([
      ['sub', 3, 3, 'G', 'C', 2],
      ['sub', 4, 4, 'T', 'A', 3],
    ]);
  });

  it('takes bases lost or gained together as one', () => {
    expect(differencesOf('ACGTACGT', 'AC---CGT')).toEqual([['del', 3, 5, 'GTA', '', 2]]);
    expect(differencesOf('ACG--TAC', 'ACGCCTAC')).toEqual([['ins', 3, 3, '', 'CC', 3]]);
    expect(differencesOf('AC--GTAC', 'ACTT--AC')).toEqual([
      ['ins', 2, 2, '', 'TT', 2],
      ['del', 3, 4, 'GT', '', 4],
    ]);
  });

  it('does not break a deletion where another read has an insertion', () => {
    expect(differencesOf('ACG--TAC', 'AC----AC')).toEqual([['del', 3, 4, 'GT', '', 2]]);
  });

  it('makes nothing of what hangs off either end', () => {
    expect(differencesOf('ACGTACGT', '--GTAC--')).toEqual([]);
    expect(differencesOf('--ACGT--', 'TTACGTTT')).toEqual([]);
    expect(differencesOf('ACGT--', '----TT')).toEqual([]);
    expect(differencesOf('ACGT', '----')).toEqual([]);
  });

  it('makes nothing of a read inside the insertion of another', () => {
    expect(differencesOf('AC---GT', '--TTT--')).toEqual([]);
    expect(differencesOf('AC---GT', '--TTTG-')).toEqual([['ins', 2, 2, '', 'TTT', 2]]);
  });
});

describe('countDifferences', () => {
  it('counts the reads that show it, out of those that cover the place, on each strand', () => {
    expect(counted(block('ACGTACGT', 'ACGTACGT', 'ACCTACGT', ['ACCTACGT'], ['ACGTACGT'], '----ACGT'))).toEqual([
      ['sub', 3, 3, 'C', '2/4', '1/2'],
    ]);
  });

  it('keeps apart what differs at one place, the most frequent first, and names the first read', () => {
    const alignment = block('ACGTACGT', 'ACTTACGT', 'ACCTACGT', 'ACCTACGT', 'AC--ACGT', 'AC-TACGT');
    expect(counted(alignment)).toEqual([
      ['sub', 3, 3, 'C', '2/5', '2/5'],
      ['del', 3, 4, '', '1/5', '1/5'],
      ['del', 3, 3, '', '1/5', '1/5'],
      ['sub', 3, 3, 'T', '1/5', '1/5'],
    ]);
    expect(countDifferences(alignment)[0].firstReadId).toBe('r1');
  });

  it('counts the same insertion as one wherever in the gap it stands, in any order of the reads', () => {
    const rows = ['ACT-GT', '---TGT'];
    for (const order of [rows, [...rows].reverse()]) {
      expect(counted(block('AC--GT', ...order))).toEqual([['ins', 2, 2, 'T', '2/2', '2/2']]);
    }
  });

  it('never counts more reads with an insertion than reads that cover it', () => {
    // One read ends inside the gap and the other begins there: they have no column in common.
    expect(counted(block('AC--GT', 'ACT---', ['---TGT']))).toEqual([['ins', 2, 2, 'T', '2/2', '1/1']]);
  });

  it('takes U and T for one base', () => {
    expect(counted(block('ACA', 'ATA', 'AUA', 'aca'))).toEqual([['sub', 2, 2, 'T', '2/3', '2/3']]);
  });

  it('is empty without reads', () => {
    expect(countDifferences(block('ACGT'))).toEqual([]);
  });

  it('agrees with the counts of the columns and of each read', () => {
    // Made-up blocks from a fixed seed: 300 of them, 5 reads each, gaps on both sides.
    let seed = 7;
    const random = (n: number): number => (seed = (seed * 48271) % 2147483647) % n;
    for (let n = 0; n < 300; n++) {
      const width = 8 + random(12);
      const row = (gapShare: number): string =>
        Array.from({ length: width }, () => (random(100) < gapShare ? '-' : 'ACGT'[random(4)])).join('');
      const alignment = block(
        row(20),
        ...Array.from({ length: 5 }, (): string | [string] => (random(2) ? row(30) : [row(30)])),
      );
      const frame = frameReference(alignment.reference.sequence);
      const columns = buildPileup(alignment);
      const differences = countDifferences(alignment);
      for (const { kind, column, count, depth, forward, forwardDepth } of differences) {
        if (kind !== 'ins') expect(depth).toBe(columns[column].depth);
        expect(count).toBeLessThanOrEqual(depth);
        expect(forward).toBeLessThanOrEqual(forwardDepth);
        expect(count - forward).toBeLessThanOrEqual(depth - forwardDepth);
      }

      let changed = 0;
      let lost = 0;
      let gained = 0;
      for (const read of alignment.reads) {
        const stats = summarizePlacement(frame, read);
        if (stats.refStart === null) continue;
        changed += stats.mismatches;
        lost += stats.deletions;
        gained += stats.insertions;
      }
      const sum = (kind: string, length: (d: (typeof differences)[number]) => number): number =>
        differences.filter(d => d.kind === kind).reduce((total, d) => total + d.count * length(d), 0);
      expect(sum('sub', () => 1)).toBe(changed);
      expect(sum('del', d => d.refBases.length)).toBe(lost);
      expect(sum('ins', d => d.readBases.length)).toBe(gained);

      // Column by column it is the same substitutions.
      const bySite = callVariants(columns, { minFraction: 0 }).filter(({ kind }) => kind === 'sub');
      expect(
        differences.filter(({ kind }) => kind === 'sub').map(d => [d.column, d.readBases, d.count, d.depth]),
      ).toEqual(bySite.map(v => [v.col, v.altBase, v.count, v.depth]));
    }
  });
});
