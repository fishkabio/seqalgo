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
 * Cost is O(columns × reads): honest for a short target and Sanger-scale read counts, which is the
 * envelope this pipeline is built for.
 */
export function buildPileup(alignment: ReferenceAlignment): PileupColumn[] {
  const referenceRow = alignment.reference.sequence;
  const columnCount = alignment.reads.reduce((max, read) => Math.max(max, read.sequence.length), referenceRow.length);

  // Each read's own window, so padding gaps never reach the counts.
  const spans = alignment.reads.map(read => nonGapSpan(read.sequence));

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

    const counts: Record<string, number> = {};
    let depth = 0;
    let gaps = 0;

    for (let r = 0; r < alignment.reads.length; r++) {
      if (col < spans[r].start || col >= spans[r].end) continue;
      depth++;
      const char = (alignment.reads[r].sequence[col] ?? '-').toUpperCase();
      counts[char] = (counts[char] ?? 0) + 1;
      if (char === '-') gaps++;
    }

    columns.push({
      col,
      refBase: refIsBase ? refBase.toUpperCase() : '-',
      refPos: refIsBase ? refPos : null,
      withinReference: col >= referenceSpan.start && col < referenceSpan.end,
      counts,
      depth,
      baseDepth: depth - gaps,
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
