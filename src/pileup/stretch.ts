import { ReferenceFrame, RowStretch } from './types';

const GAP = '-';

/**
 * The stretch of a row that holds bases. `from` is the column of the first character of `gapped`; gaps at
 * either end are padding and come off. A row of gaps alone is `{ start: 0, gapped: '' }`.
 */
export function trimStretch(from: number, gapped: string): RowStretch {
  let first = 0;
  while (first < gapped.length && gapped[first] === GAP) first++;
  if (first === gapped.length) return { start: 0, gapped: '' };
  let end = gapped.length;
  while (gapped[end - 1] === GAP) end--;
  return { start: from + first, gapped: gapped.slice(first, end) };
}

/** The column after the last base of the stretch. */
export function stretchEnd(row: RowStretch): number {
  return row.start + row.gapped.length;
}

/** The character of a row in a column of the block; '-' where the row has no base. */
export function characterAt(row: RowStretch, column: number): string {
  return row.gapped[column - row.start] ?? GAP;
}

/** The row as wide as the block, gaps on both sides — what an alignment file holds. */
export function fullRow(row: RowStretch, columnCount: number): string {
  const trailing = columnCount - stretchEnd(row);
  if (trailing < 0) throw new Error(`The row ends at column ${stretchEnd(row)} of a block of ${columnCount}`);
  return GAP.repeat(row.start) + row.gapped + GAP.repeat(trailing);
}

/**
 * Prepares a gapped reference for measuring any number of reads against it. The whole reference is walked
 * here, once; a read then costs only its own length.
 */
export function frameReference(gappedReference: string): ReferenceFrame {
  return frameWindow(gappedReference, 0, 0);
}

/**
 * The same for a part of the reference: `gappedWindow` starts at column `residuesBefore`, because the
 * reference has no gaps outside it, and `residuesAfter` residues follow it. A gap at an edge of the window
 * lies between two residues then, and is not an end of the reference.
 */
export function frameWindow(gappedWindow: string, residuesBefore: number, residuesAfter: number): ReferenceFrame {
  const residuesUpTo = new Int32Array(gappedWindow.length + 1);
  residuesUpTo[0] = residuesBefore;
  let first = -1;
  let last = -1;
  for (let i = 0; i < gappedWindow.length; i++) {
    const isResidue = gappedWindow[i] !== GAP;
    residuesUpTo[i + 1] = residuesUpTo[i] + (isResidue ? 1 : 0);
    if (!isResidue) continue;
    if (first === -1) first = i;
    last = i;
  }
  const windowEnd = residuesBefore + gappedWindow.length;
  const length = residuesUpTo[gappedWindow.length] + residuesAfter;
  const start = residuesBefore > 0 ? 0 : first === -1 ? windowEnd : first;
  const end = residuesAfter > 0 ? windowEnd + residuesAfter : last === -1 ? residuesBefore : residuesBefore + last + 1;
  return { gapped: gappedWindow, from: residuesBefore, residuesUpTo, start, end: length === 0 ? start : end, length };
}

/** Puts a row together from pieces that come in column order, with gaps between them. */
export class StretchBuilder {
  // Pieces, not one growing string: that costs about thirty bytes per character until it is flattened.
  private readonly pieces: string[] = [];
  private start = 0;
  private end = 0;

  /** `column` must not be before the end of the previous piece. */
  add(column: number, characters: string): void {
    if (this.pieces.length === 0) this.start = column;
    else if (column > this.end) this.pieces.push(GAP.repeat(column - this.end));
    this.pieces.push(characters);
    this.end = column + characters.length;
  }

  build(): RowStretch {
    return trimStretch(this.start, this.pieces.join(''));
  }
}
