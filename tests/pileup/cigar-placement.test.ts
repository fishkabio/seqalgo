import { Sequence } from '../../src/alignment/types';
import { CigarPlacement, parseCigar, placeFromCigar } from '../../src/pileup/cigar-placement';
import { buildPileup } from '../../src/pileup/pileup';

/** A 20 bp target, non-repeating, so every column is identifiable by eye in a failure message. */
const REFERENCE: Sequence = { name: 'target', sequence: 'ACGTTGCAAGGCTTACGATC' };

function placement(overrides: Omit<Partial<CigarPlacement>, 'cigar'> & { cigar: string }): CigarPlacement {
  return {
    id: overrides.id ?? 'r1',
    name: overrides.name ?? overrides.id ?? 'r1',
    sequence: overrides.sequence ?? '',
    start: overrides.start ?? 0,
    isReverseComplement: overrides.isReverseComplement ?? false,
    cigar: parseCigar(overrides.cigar),
  };
}

describe('parseCigar', () => {
  it('decodes a run of operations in order', () => {
    expect(parseCigar('5M2I3D1S')).toEqual([
      { op: 'M', length: 5 },
      { op: 'I', length: 2 },
      { op: 'D', length: 3 },
      { op: 'S', length: 1 },
    ]);
  });

  it('reads the whole alphabet, including the explicit match/mismatch pair', () => {
    expect(parseCigar('1M1I1D1N1S1H1P1=1X').map(o => o.op)).toEqual(['M', 'I', 'D', 'N', 'S', 'H', 'P', '=', 'X']);
  });

  it('treats an absent CIGAR as no operations rather than an error', () => {
    expect(parseCigar('*')).toEqual([]);
    expect(parseCigar('')).toEqual([]);
  });

  it('refuses a partial parse: garbage anywhere means the whole string is not a CIGAR', () => {
    // The dangerous case is the one that half-parses: `10M!5M` must not silently become 10M.
    expect(parseCigar('10M!5M')).toEqual([]);
    expect(parseCigar('10')).toEqual([]);
    expect(parseCigar('M10')).toEqual([]);
    expect(parseCigar('10Z')).toEqual([]);
  });
});

describe('placeFromCigar', () => {
  it('lays a full-length match straight onto the reference', () => {
    const result = placeFromCigar(REFERENCE, [placement({ sequence: REFERENCE.sequence, cigar: '20M' })]);

    expect(result.rejected).toEqual([]);
    expect(result.alignment.reference.sequence).toBe(REFERENCE.sequence);
    expect(result.alignment.reads[0].sequence).toBe(REFERENCE.sequence);
    expect(result.stats.get('r1')?.identity).toBe(1);
  });

  it('pads a read that starts inside the reference, so every row shares one column system', () => {
    const result = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence.slice(5, 12), start: 5, cigar: '7M' }),
    ]);

    expect(result.alignment.reads[0].sequence).toBe('-----GCAAGGC--------');
    expect(result.alignment.reads[0].sequence.length).toBe(REFERENCE.sequence.length);
  });

  it('draws a deletion as the absence it is, and keeps the columns after it aligned', () => {
    // 5M2D13M: the read skips reference positions 6 and 7.
    const read = REFERENCE.sequence.slice(0, 5) + REFERENCE.sequence.slice(7);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '5M2D13M' })]);

    expect(result.alignment.reads[0].sequence).toBe('ACGTT--AAGGCTTACGATC');
    expect(result.stats.get('r1')?.deletions).toBe(2);
  });

  it('refuses a spliced record instead of turning an intron into a deletion', () => {
    // Drawn as gaps, `5M2N13M` would hand the pileup two columns of deletion evidence that nobody
    // sequenced — and a real intron is hundreds of them, which would arrive as a deletion call.
    const read = REFERENCE.sequence.slice(0, 5) + REFERENCE.sequence.slice(7);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '5M2N13M' })]);

    expect(result.alignment.reads).toEqual([]);
    expect(result.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'spliced' }]);
  });

  it('refuses a padded record: its insertion columns were decided by somebody else', () => {
    const read = REFERENCE.sequence.slice(0, 5) + 'T' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '5M1I1P15M' })]);

    expect(result.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'padded' }]);
  });

  it('opens an insertion column, and gives the reference a gap in it', () => {
    // 5M1I15M: one base the reference does not have, after position 5.
    const read = REFERENCE.sequence.slice(0, 5) + 'T' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '5M1I15M' })]);

    expect(result.alignment.reference.sequence).toBe('ACGTT-GCAAGGCTTACGATC');
    expect(result.alignment.reads[0].sequence).toBe('ACGTTTGCAAGGCTTACGATC');
    expect(result.stats.get('r1')?.insertions).toBe(1);
  });

  it('widens the block to the LONGEST insertion, and gaps the reads that carry less', () => {
    // The reconciliation this module exists for: two reads disagree about how much was inserted at
    // the same place. The block has to hold both, and the shorter one is padded — not truncated, and
    // not given a column of its own.
    const long = REFERENCE.sequence.slice(0, 5) + 'TTT' + REFERENCE.sequence.slice(5);
    const short = REFERENCE.sequence.slice(0, 5) + 'T' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [
      placement({ id: 'long', sequence: long, cigar: '5M3I15M' }),
      placement({ id: 'short', sequence: short, cigar: '5M1I15M' }),
    ]);

    expect(result.alignment.reference.sequence).toBe('ACGTT---GCAAGGCTTACGATC');
    expect(result.alignment.reads[0].sequence).toBe('ACGTTTTTGCAAGGCTTACGATC');
    expect(result.alignment.reads[1].sequence).toBe('ACGTTT--GCAAGGCTTACGATC');
    // And a read with no insertion at all is gapped through the same columns.
    const plain = placeFromCigar(REFERENCE, [
      placement({ id: 'long', sequence: long, cigar: '5M3I15M' }),
      placement({ id: 'plain', sequence: REFERENCE.sequence, cigar: '20M' }),
    ]);
    expect(plain.alignment.reads[1].sequence).toBe('ACGTT---GCAAGGCTTACGATC');
  });

  it('keeps insertions at different positions in different columns', () => {
    const first = REFERENCE.sequence.slice(0, 5) + 'A' + REFERENCE.sequence.slice(5);
    const second = REFERENCE.sequence.slice(0, 12) + 'G' + REFERENCE.sequence.slice(12);
    const result = placeFromCigar(REFERENCE, [
      placement({ id: 'first', sequence: first, cigar: '5M1I15M' }),
      placement({ id: 'second', sequence: second, cigar: '12M1I8M' }),
    ]);

    expect(result.alignment.reference.sequence).toBe('ACGTT-GCAAGGC-TTACGATC');
    expect(result.alignment.reads[0].sequence).toBe('ACGTTAGCAAGGC-TTACGATC');
    expect(result.alignment.reads[1].sequence).toBe('ACGTT-GCAAGGCGTTACGATC');
  });

  it('anchors a leading insertion before the first base instead of losing it', () => {
    const read = 'AA' + REFERENCE.sequence;
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '2I20M' })]);

    expect(result.alignment.reference.sequence).toBe('--' + REFERENCE.sequence);
    expect(result.alignment.reads[0].sequence).toBe('AA' + REFERENCE.sequence);
  });

  it('drops soft-clipped bases: the mapper already decided they do not align', () => {
    // Putting them on screen would place sequence in columns no reference base stands under.
    const read = 'GGGG' + REFERENCE.sequence.slice(0, 10);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '4S10M' })]);

    expect(result.alignment.reads[0].sequence).toBe('ACGTTGCAAG----------');
    expect(result.alignment.reference.sequence).toBe(REFERENCE.sequence);
  });

  it('reads a hard-clipped record as the bases it actually carries', () => {
    // H consumes neither read nor reference — the bases are simply not in the record.
    const result = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence.slice(0, 10), cigar: '5H10M5H' }),
    ]);

    expect(result.alignment.reads[0].sequence).toBe('ACGTTGCAAG----------');
    expect(result.rejected).toEqual([]);
  });

  it('carries the strand through untouched — the sequence is already reference-oriented', () => {
    const result = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence, cigar: '20M', isReverseComplement: true }),
    ]);

    expect(result.alignment.reads[0].isReverseComplement).toBe(true);
    expect(result.alignment.reads[0].sequence).toBe(REFERENCE.sequence);
  });

  it('reports a record whose CIGAR does not describe its own sequence', () => {
    // 19 bases claimed, 20 carried: the two do not belong together, and choosing one would put every
    // base after the discrepancy in the wrong column.
    const result = placeFromCigar(REFERENCE, [placement({ sequence: REFERENCE.sequence, cigar: '19M' })]);

    expect(result.alignment.reads).toEqual([]);
    expect(result.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);
  });

  it('reports a record that runs off the end of the reference', () => {
    const result = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence.slice(0, 10), start: 15, cigar: '10M' }),
    ]);

    expect(result.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);
  });

  it('reports an unplaced record instead of stacking it at column zero', () => {
    const noCigar = placeFromCigar(REFERENCE, [placement({ sequence: REFERENCE.sequence, cigar: '*' })]);
    expect(noCigar.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'unplaced' }]);

    // A CIGAR that touches the read but never the reference says where nothing goes.
    const clipOnly = placeFromCigar(REFERENCE, [placement({ sequence: 'ACGTT', cigar: '5S' })]);
    expect(clipOnly.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'unplaced' }]);
  });

  it('keeps the good records when one of the batch is refused', () => {
    const result = placeFromCigar(REFERENCE, [
      placement({ id: 'bad', sequence: REFERENCE.sequence, cigar: '19M' }),
      placement({ id: 'good', sequence: REFERENCE.sequence, cigar: '20M' }),
    ]);

    expect(result.rejected.map(r => r.id)).toEqual(['bad']);
    expect(result.alignment.reads.map(r => r.id)).toEqual(['good']);
  });

  it('measures identity over the co-aligned window, so a mismatch shows and an overhang does not', () => {
    const mismatched = 'A' + REFERENCE.sequence.slice(1, 10).replace(REFERENCE.sequence[5], 'A');
    const result = placeFromCigar(REFERENCE, [placement({ sequence: mismatched, cigar: '10M' })]);
    const stats = result.stats.get('r1');

    expect(stats?.refStart).toBe(1);
    expect(stats?.refEnd).toBe(10);
    expect(stats?.identity).toBeLessThan(1);
    expect(stats?.coverage).toBe(10 / 20);
  });

  it('produces a block the pileup can read straight off', () => {
    // The contract that matters downstream: whatever comes out of here indexes like any other
    // alignment — one column per position, insertion columns marked as such.
    const inserted = REFERENCE.sequence.slice(0, 5) + 'T' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [
      placement({ id: 'ins', sequence: inserted, cigar: '5M1I15M' }),
      placement({ id: 'plain', sequence: REFERENCE.sequence, cigar: '20M' }),
    ]);
    const columns = buildPileup(result.alignment);

    expect(columns).toHaveLength(21);
    expect(columns[5].refBase).toBe('-');
    expect(columns[5].refPos).toBeNull();
    expect(columns[5].counts['T']).toBe(1);
    expect(columns[5].depth).toBe(2);
    // Every other column has both reads and the reference base they agree on.
    expect(columns[6].refPos).toBe(6);
    expect(columns[6].depth).toBe(2);
  });

  it('keeps an insertion and the deletion beside it in their own places, either order', () => {
    // I then D: two extra bases after position 5, then two reference bases the read does not have.
    const insertThenDelete = REFERENCE.sequence.slice(0, 5) + 'GG' + REFERENCE.sequence.slice(7);
    const first = placeFromCigar(REFERENCE, [placement({ sequence: insertThenDelete, cigar: '5M2I2D13M' })]);
    expect(first.alignment.reference.sequence).toBe('ACGTT--GCAAGGCTTACGATC');
    expect(first.alignment.reads[0].sequence).toBe('ACGTTGG--AAGGCTTACGATC');

    // D then I: the deletion moves the reference cursor first, so the insertion anchors AFTER it.
    const deleteThenInsert = REFERENCE.sequence.slice(0, 5) + 'GG' + REFERENCE.sequence.slice(7);
    const second = placeFromCigar(REFERENCE, [placement({ sequence: deleteThenInsert, cigar: '5M2D2I13M' })]);
    expect(second.alignment.reference.sequence).toBe('ACGTTGC--AAGGCTTACGATC');
    expect(second.alignment.reads[0].sequence).toBe('ACGTT--GGAAGGCTTACGATC');
  });

  it('anchors a leading insertion to the base before it, not to the start of the reference', () => {
    // A read that begins at position 5 with two extra bases: they belong after position 4, and the
    // reads that start earlier must keep their own columns there.
    const read = 'GG' + REFERENCE.sequence.slice(5, 12);
    const result = placeFromCigar(REFERENCE, [
      placement({ id: 'ins', sequence: read, start: 5, cigar: '2I7M' }),
      placement({ id: 'plain', sequence: REFERENCE.sequence, cigar: '20M' }),
    ]);

    expect(result.alignment.reference.sequence).toBe('ACGTT--GCAAGGCTTACGATC');
    expect(result.alignment.reads[0].sequence).toBe('-----GGGCAAGGC--------');
    expect(result.alignment.reads[1].sequence).toBe('ACGTT--GCAAGGCTTACGATC');
  });

  it('keeps a trailing insertion, inside the reference and past its last base', () => {
    const inside = REFERENCE.sequence.slice(0, 10) + 'TT';
    const atEnd = REFERENCE.sequence + 'TT';
    const first = placeFromCigar(REFERENCE, [placement({ sequence: inside, cigar: '10M2I' })]);
    expect(first.alignment.reference.sequence).toBe('ACGTTGCAAG--GCTTACGATC');
    expect(first.alignment.reads[0].sequence).toBe('ACGTTGCAAGTT----------');

    // Past the last base the columns exist too — buildPileup marks them outside the reference, so
    // they are drawn and never called.
    const second = placeFromCigar(REFERENCE, [placement({ sequence: atEnd, cigar: '20M2I' })]);
    expect(second.alignment.reference.sequence).toBe(REFERENCE.sequence + '--');
    expect(second.alignment.reads[0].sequence).toBe(REFERENCE.sequence + 'TT');
    expect(buildPileup(second.alignment)[20].withinReference).toBe(false);
  });

  it('expands SEQ’s "=" to the reference base it stands for', () => {
    // SAM lets a record write '=' for "same as the reference". Taken literally it would be an unknown
    // character sitting in the column, and read downstream as a difference from the base it agrees with.
    const read = '=' + REFERENCE.sequence.slice(1, 10);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '10M' })]);

    expect(result.alignment.reads[0].sequence).toBe('ACGTTGCAAG----------');
    expect(result.stats.get('r1')?.identity).toBe(1);
  });

  it('places both ends of a soft-clipped read from the middle', () => {
    const read = 'GGG' + REFERENCE.sequence.slice(5, 12) + 'CCC';
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, start: 5, cigar: '3S7M3S' })]);

    expect(result.alignment.reads[0].sequence).toBe('-----GCAAGGC--------');
  });

  it('refuses a length or a start that is not a whole number', () => {
    const badStart = placeFromCigar(REFERENCE, [
      {
        id: 'r1',
        name: 'r1',
        sequence: 'ACGTT',
        start: 1.5,
        cigar: [{ op: 'M', length: 5 }],
        isReverseComplement: false,
      },
    ]);
    expect(badStart.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);

    const badLength = placeFromCigar(REFERENCE, [
      {
        id: 'r2',
        name: 'r2',
        sequence: 'ACGTT',
        start: 0,
        cigar: [{ op: 'M', length: Number.NaN }],
        isReverseComplement: false,
      },
    ]);
    expect(badLength.rejected).toEqual([{ id: 'r2', name: 'r2', reason: 'inconsistent' }]);
  });

  it('reads = and X as the placements they are, not as unknown operations', () => {
    // A mismatch-explicit CIGAR: 4=1X15= describes the same geometry as 20M.
    const read = REFERENCE.sequence.slice(0, 4) + 'A' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '4=1X15=' })]);

    expect(result.alignment.reads[0].sequence).toBe(read);
    expect(result.stats.get('r1')?.mismatches).toBe(1);
  });

  it('keeps two insertion runs that land on the same anchor, one after the other', () => {
    // Valid SAM would merge these into one operation, but a file is not obliged to be valid, and the
    // failure mode is silent: the second run overwriting the first loses a base with no complaint.
    const read = REFERENCE.sequence.slice(0, 5) + 'GT' + REFERENCE.sequence.slice(5);
    const result = placeFromCigar(REFERENCE, [
      {
        id: 'r1',
        name: 'r1',
        sequence: read,
        start: 0,
        isReverseComplement: false,
        cigar: [
          { op: 'M', length: 5 },
          { op: 'I', length: 1 },
          { op: 'I', length: 1 },
          { op: 'M', length: 15 },
        ],
      },
    ]);

    expect(result.alignment.reference.sequence).toBe('ACGTT--GCAAGGCTTACGATC');
    expect(result.alignment.reads[0].sequence).toBe('ACGTTGTGCAAGGCTTACGATC');
  });

  it('refuses a deletion at either end of the placement, where it could not be read as one', () => {
    // Downstream, a gap outside a row's first and last base is padding — "the read is not here" — so
    // a terminal D would be silently demoted from evidence to absence. Better refused than miscounted.
    const leading = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence.slice(2), start: 0, cigar: '2D18M' }),
    ]);
    expect(leading.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);

    const trailing = placeFromCigar(REFERENCE, [
      placement({ sequence: REFERENCE.sequence.slice(0, 18), cigar: '18M2D' }),
    ]);
    expect(trailing.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);
  });

  it('refuses a zero-length operation and an unstored sequence', () => {
    const zero = placeFromCigar(REFERENCE, [placement({ sequence: REFERENCE.sequence, cigar: '0I20M' })]);
    expect(zero.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'inconsistent' }]);

    // '*' is SAM's "not stored", not a read one base long.
    const unstored = placeFromCigar(REFERENCE, [placement({ sequence: '*', cigar: '1M' })]);
    expect(unstored.rejected).toEqual([{ id: 'r1', name: 'r1', reason: 'unplaced' }]);
  });

  it('counts an internal deletion as evidence once it reaches the pileup', () => {
    // The reason terminal deletions are refused: an INTERNAL one has to arrive as depth and as a
    // deletion, and this is where that is checked rather than in the rendered row alone.
    const read = REFERENCE.sequence.slice(0, 5) + REFERENCE.sequence.slice(7);
    const result = placeFromCigar(REFERENCE, [placement({ sequence: read, cigar: '5M2D13M' })]);
    const columns = buildPileup(result.alignment);

    expect(columns[5].depth).toBe(1);
    expect(columns[5].counts['-']).toBe(1);
    expect(columns[6].counts['-']).toBe(1);
  });

  it('places nothing on an empty batch, and says so with an empty block', () => {
    const result = placeFromCigar(REFERENCE, []);

    expect(result.alignment.reads).toEqual([]);
    expect(result.alignment.reference.sequence).toBe(REFERENCE.sequence);
    expect(result.rejected).toEqual([]);
  });
});
