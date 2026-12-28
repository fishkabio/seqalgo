/**
 * The columns of a block: every residue of the reference, and after a residue as many insertion columns
 * as the read that inserts most there needs.
 */
export interface BlockColumns {
  readonly gappedReference: string;
  /** The column of each residue of the reference. */
  readonly columnOf: Int32Array;
  /** The first column an insertion after residue `anchor` goes to; -1 stands before the first residue. */
  insertionColumn(anchor: number): number;
}

/** Lays the columns out. `insertions` is the widest insertion after each residue, -1 being before the first. */
export function layOutColumns(reference: string, insertions: ReadonlyMap<number, number>): BlockColumns {
  const columnOf = new Int32Array(reference.length);
  const leading = insertions.get(-1) ?? 0;
  const pieces: string[] = ['-'.repeat(leading)];
  let column = leading;
  let copied = 0;
  for (let residue = 0; residue < reference.length; residue++) {
    columnOf[residue] = column++;
    const opened = insertions.get(residue) ?? 0;
    if (opened === 0) continue;
    pieces.push(reference.slice(copied, residue + 1), '-'.repeat(opened));
    copied = residue + 1;
    column += opened;
  }
  pieces.push(reference.slice(copied));

  return {
    gappedReference: pieces.join(''),
    columnOf,
    insertionColumn: anchor => (anchor < 0 ? 0 : columnOf[anchor] + 1),
  };
}
