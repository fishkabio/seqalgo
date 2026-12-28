import { PileupColumn, ReferenceAlignment } from './types';

/**
 * Stacks a reference alignment into per-column base counts.
 *
 * The one rule that matters here is what counts as coverage. A read row is padded with '-' outside
 * its own span, and those padding gaps are NOT deletions — they are the absence of an observation. A
 * gap INSIDE the span is a deletion, a real statement by that read about that position. Conflating
 * the two inflates depth everywhere and turns every read's flanks into phantom deletions, so each
 * read contributes only to the columns between its first and last base.
 *
 * Counting walks each read over its own span, so it costs the bases that were read, not columns × reads.
 */
export function buildPileup(alignment: ReferenceAlignment): PileupColumn[] {
  const referenceRow = alignment.reference.sequence;
  const columnCount = alignment.reads.reduce((max, read) => Math.max(max, read.sequence.length), referenceRow.length);

  const columnCounts = Array.from({ length: columnCount }, (): Record<string, number> => ({}));
  const depths = new Uint32Array(columnCount);
  const gapDepths = new Uint32Array(columnCount);
  for (const { sequence } of alignment.reads) {
    // The read's own window, so padding gaps never reach the counts.
    const span = nonGapSpan(sequence);
    for (let col = span.start; col < span.end; col++) {
      const char = sequence[col].toUpperCase();
      const counts = columnCounts[col];
      counts[char] = (counts[char] ?? 0) + 1;
      depths[col]++;
      if (char === '-') gapDepths[col]++;
    }
  }

  // The reference's bounding interval, first base to last. Columns outside it exist only because a
  // read ran past an end of the target, and nothing there can be judged against a reference that
  // isn't there. Inside it, gap columns are genuine insertions and stay in scope — see
  // `PileupColumn.withinReference`.
  const referenceSpan = nonGapSpan(referenceRow);

  const columns: PileupColumn[] = [];
  let refPos = 0;

  for (let col = 0; col < columnCount; col++) {
    const refBase = referenceRow[col] ?? '-';
    const refIsBase = refBase !== '-';
    if (refIsBase) refPos++;

    columns.push({
      col,
      refBase: refIsBase ? refBase.toUpperCase() : '-',
      refPos: refIsBase ? refPos : null,
      withinReference: col >= referenceSpan.start && col < referenceSpan.end,
      counts: columnCounts[col],
      depth: depths[col],
      baseDepth: depths[col] - gapDepths[col],
    });
  }

  return columns;
}

/** First and last non-gap column of a row, `[start, end)`; `{0, 0}` when there is none. */
function nonGapSpan(sequence: string): { start: number; end: number } {
  let start = -1;
  let end = 0;
  for (let i = 0; i < sequence.length; i++) {
    if (sequence[i] !== '-') {
      if (start === -1) start = i;
      end = i + 1;
    }
  }
  return start === -1 ? { start: 0, end: 0 } : { start, end };
}
