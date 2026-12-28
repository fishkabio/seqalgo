import { fullRow, trimStretch } from '../../src/pileup/stretch';
import { PlacedRead, ReferenceAlignment } from '../../src/pileup/types';

/** The n-th row of a block as it is read by eye: as wide as the reference, gaps included. */
export function rowOf(alignment: ReferenceAlignment, index: number): string {
  return fullRow(alignment.reads[index], alignment.reference.sequence.length);
}

/** Every row of a block, as wide as the reference. */
export function rowsOf(alignment: ReferenceAlignment): string[] {
  return alignment.reads.map((_, index) => rowOf(alignment, index));
}

/** A placed read written as a full-width row. */
export function placedRow(name: string, row: string): PlacedRead {
  return { id: name, name, ...trimStretch(0, row), isReverseComplement: false, score: 0 };
}
