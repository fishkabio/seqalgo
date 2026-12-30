import { iupacMatches } from '../sequence/iupac.utils';
import { frameReference, stretchEnd } from './stretch';
import { ReferenceAlignment, ReferenceFrame, RowStretch, VariantKind } from './types';

/** One way a read differs from the reference. Bases lost or gained together are one difference. */
export interface ReadDifference {
  readonly kind: VariantKind;
  /** First and last reference residue it is about, 1-based. An insertion stands after `from`, and `to` equals it. */
  readonly from: number;
  readonly to: number;
  /** What the reference has there; empty for an insertion. */
  readonly refBases: string;
  /** What the read has instead, in upper case and with `T` for `U`; empty for a deletion. */
  readonly readBases: string;
  /** The alignment column it begins at, 0-based. */
  readonly column: number;
}

/** A difference with the reads of the block that show it. */
export interface CountedDifference extends ReadDifference {
  /**
   * Reads with exactly this difference, and all the reads that cover the place: the column it begins at or, for
   * an insertion the reads have in different columns of one gap, any from the first of those to the last.
   */
  readonly count: number;
  readonly depth: number;
  /** Those of both that lie in the orientation they were read in; the others were reverse complemented. */
  readonly forward: number;
  readonly forwardDepth: number;
  /** The first of the reads that show it, in the order of the block; {@link column} is that of this read. */
  readonly firstReadId: string;
}

/** The columns where neither side hangs off an end of the other: `[start, end)`, empty when they do not meet. */
function sharedColumns(reference: ReferenceFrame, read: RowStretch): { start: number; end: number } {
  const start = Math.max(read.start, reference.start);
  return { start, end: read.gapped === '' ? start : Math.max(start, Math.min(stretchEnd(read), reference.end)) };
}

/**
 * The differences of one read, in the order of the reference.
 *
 * What hangs off an end of either side is no difference (see `summarizePlacement`), and neither are characters
 * that agree by their IUPAC codes. A column another read has opened, where both have a gap, does not break a
 * deletion in two. The read must lie within the columns the frame holds.
 */
export function readDifferences(reference: ReferenceFrame, read: RowStretch): ReadDifference[] {
  const { start, end } = sharedColumns(reference, read);
  // A read that lies whole inside an insertion of another one has no residue to differ from.
  const residuesBefore = (column: number): number => reference.residuesUpTo[column - reference.from];
  if (start === end || residuesBefore(end) === residuesBefore(start)) return [];

  const differences: ReadDifference[] = [];
  let previous: VariantKind | undefined;
  let residue = residuesBefore(start);
  for (let column = start; column < end; column++) {
    const refCharacter = reference.gapped[column - reference.from];
    const readCharacter = read.gapped[column - read.start];
    // Nearly every column of a real read: worth not looking the codes up.
    if (refCharacter === readCharacter && refCharacter !== '-') {
      residue++;
      previous = undefined;
      continue;
    }
    const refBase = refCharacter.toUpperCase();
    const readBase = readCharacter.toUpperCase().replace('U', 'T');
    if (refBase === '-' && readBase === '-') continue;
    if (refBase !== '-') residue++;
    const kind = differenceKind(refBase, readBase);
    const last = differences[differences.length - 1];
    if (kind === 'del' && previous === 'del') {
      differences[differences.length - 1] = { ...last, to: residue, refBases: last.refBases + refBase };
    } else if (kind === 'ins' && previous === 'ins') {
      differences[differences.length - 1] = { ...last, readBases: last.readBases + readBase };
    } else if (kind) {
      const refBases = kind === 'ins' ? '' : refBase;
      const readBases = kind === 'del' ? '' : readBase;
      differences.push({ kind, from: residue, to: residue, refBases, readBases, column });
    }
    previous = kind;
  }
  return differences;
}

/**
 * Everything the reads of a block say against the reference, in its order, with how many of them say it and on
 * which strand; at one place, the most frequent first.
 *
 * Counted read by read, where `callVariants` counts column by column: a deletion of six bases is one difference
 * and not six. Nothing is left out as an error: which of them are worth a look is for the caller to say.
 */
export function countDifferences({ reference, reads }: ReferenceAlignment): CountedDifference[] {
  const frame = frameReference(reference.sequence);
  const all = new Coverage(reference.sequence.length);
  const onForward = new Coverage(reference.sequence.length);
  const found = new Map<string, FoundDifference>();
  for (const read of reads) {
    const { start, end } = sharedColumns(frame, read);
    const forward = read.isReverseComplement ? 0 : 1;
    if (start < end) {
      all.add(start, end);
      if (forward) onForward.add(start, end);
    }
    for (const difference of readDifferences(frame, read)) {
      const { kind, from, to, readBases, column } = difference;
      const key = `${kind}:${from}:${to}:${readBases}`;
      const known = found.get(key);
      if (known) {
        known.count++;
        known.forward += forward;
        known.firstColumn = Math.min(known.firstColumn, column);
        known.lastColumn = Math.max(known.lastColumn, column);
      } else {
        found.set(key, {
          difference,
          count: 1,
          forward,
          firstReadId: read.id,
          firstColumn: column,
          lastColumn: column,
        });
      }
    }
  }
  return [...found.values()]
    .map(({ difference, firstColumn, lastColumn, ...counts }) => ({
      ...difference,
      ...counts,
      depth: all.over(firstColumn, lastColumn),
      forwardDepth: onForward.over(firstColumn, lastColumn),
    }))
    .sort((a, b) => a.from - b.from || b.count - a.count || a.readBases.localeCompare(b.readBases));
}

interface FoundDifference {
  difference: ReadDifference;
  count: number;
  forward: number;
  firstReadId: string;
  /** The same inserted bases may stand in other columns of one gap: the first and the last they begin at. */
  firstColumn: number;
  lastColumn: number;
}

/** How many of the reads lie over a stretch of columns. All are added before the first question. */
class Coverage {
  /** Reads that begin, and that have ended, at a column or before it. */
  private readonly begun: Int32Array;
  private readonly ended: Int32Array;
  private isSummed = false;

  constructor(columnCount: number) {
    this.begun = new Int32Array(columnCount + 1);
    this.ended = new Int32Array(columnCount + 1);
  }

  /** `end` is the column after the last one. */
  add(start: number, end: number): void {
    this.begun[start]++;
    this.ended[end]++;
  }

  /** The reads that have at least one of the columns, both ends included. */
  over(first: number, last: number): number {
    if (!this.isSummed) {
      for (let column = 1; column < this.begun.length; column++) {
        this.begun[column] += this.begun[column - 1];
        this.ended[column] += this.ended[column - 1];
      }
      this.isSummed = true;
    }
    return this.begun[last] - this.ended[first];
  }
}

function differenceKind(refBase: string, readBase: string): VariantKind | undefined {
  if (refBase === '-') return 'ins';
  if (readBase === '-') return 'del';
  return iupacMatches(refBase, readBase) ? undefined : 'sub';
}
