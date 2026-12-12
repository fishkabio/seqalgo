/** IUPAC-aware motif search over a nucleotide sequence (primer/motif locator). */

import { IUPAC_NUCLEOTIDES_LIST } from './iupac.utils';
import { reverseComplement } from './sequence.utils';

/** A merged hit of a motif on a sequence, in forward-sequence coordinates (half-open `[start, end)`). */
export interface MotifMatch {
  /** 0-based index of the first matched base. */
  start: number;
  /** 0-based index one past the last matched base. */
  end: number;
  /** Whether the hit is on the reverse-complement strand (query annealing to the reverse strand). */
  isReverseComplement: boolean;
  /** Number of raw overlapping hits merged into this span (≥1; >1 only for periodic motifs). */
  count: number;
  /** The fewest positions that differ from the query among the hits merged into this span (0 for an exact hit). */
  mismatches: number;
}

export interface FindMotifOptions {
  /** Also search the reverse-complement strand (default: forward strand only). */
  searchReverseComplement?: boolean;
  /**
   * How many positions of a hit may differ from the query (default 0: exact). A position differs when
   * the read base is not one the query admits there — a gap or an unknown symbol always differs.
   */
  maxMismatches?: number;
}

/** The bases a symbol stands for, U read as T: RNA is searched like DNA. Undefined for a non-IUPAC symbol. */
function basesOf(symbol: string): string[] | undefined {
  const upper = symbol.toUpperCase();
  return IUPAC_NUCLEOTIDES_LIST[upper === 'U' ? 'T' : upper];
}

/** Tells whether `query` is a non-empty string of IUPAC nucleotide codes (case-insensitive). */
export function isIupacMotif(query: string): boolean {
  if (query.length === 0) return false;
  for (const ch of query) {
    if (!basesOf(ch)) return false;
  }
  return true;
}

/** Compiles a query into a per-position set of the bases each IUPAC code admits. Throws on an unknown code. */
function compileMotif(query: string): Set<string>[] {
  // Letter by letter: upper-casing the whole query can make one letter two (ß is SS).
  return [...query].map(ch => {
    const bases = basesOf(ch);
    if (!bases) throw new Error(`Invalid IUPAC code: ${ch}`);
    return new Set(bases);
  });
}

/**
 * Tells whether a read base matches an allowed (query) set. Subset semantics: the query may be degenerate,
 * but an ambiguous read base (e.g. `N` = A/C/G/T) does NOT match a more specific query position — a locator
 * must not report unresolved bases as hits. A concrete read base matches iff the query admits it.
 */
function baseMatches(base: string, allowed: Set<string>): boolean {
  const bases = basesOf(base);
  if (!bases) return false; // Gaps and unknown symbols match nothing.
  for (const b of bases) {
    if (!allowed.has(b)) return false;
  }
  return true;
}

/** A start index where a motif matches, and how many of its positions differ there. */
interface Start {
  readonly at: number;
  readonly mismatches: number;
}

/**
 * Collects every start index where a motif matches with at most `maxMismatches` positions differing,
 * allowing overlaps. `matches(i, j)` tells whether the symbol at `i` fits position `j` of the motif.
 */
function scanStarts(
  length: number,
  motifLength: number,
  maxMismatches: number,
  matches: (index: number, position: number) => boolean,
): Start[] {
  const starts: Start[] = [];
  const last = length - motifLength;
  for (let i = 0; i <= last; i++) {
    let mismatches = 0;
    for (let j = 0; j < motifLength && mismatches <= maxMismatches; j++) {
      if (!matches(i + j, j)) mismatches++;
    }
    if (mismatches <= maxMismatches) starts.push({ at: i, mismatches });
  }
  return starts;
}

/** The mismatch budget asked for, as a whole number no less than 0 and less than the query is long. */
function budget(maxMismatches: number | undefined, queryLength: number): number {
  const asked = Number.isFinite(maxMismatches) ? Math.max(0, Math.floor(maxMismatches ?? 0)) : 0;
  // A budget as large as the query would make every window a hit.
  return Math.min(asked, Math.max(0, queryLength - 1));
}

/**
 * Merges overlapping hits (of one strand) into single spans; adjacent-but-not-overlapping hits stay
 * separate. Overlap only happens for periodic motifs, so a poly-A run collapses to one span while two
 * back-to-back distinct sites remain two matches. `starts` must be ascending.
 */
function mergeOverlapping(starts: readonly Start[], width: number, isReverseComplement: boolean): MotifMatch[] {
  const matches: MotifMatch[] = [];
  for (const { at, mismatches } of starts) {
    const prev = matches[matches.length - 1];
    if (prev && at < prev.end) {
      prev.end = at + width;
      prev.count += 1;
      prev.mismatches = Math.min(prev.mismatches, mismatches);
    } else {
      matches.push({ start: at, end: at + width, isReverseComplement, count: 1, mismatches });
    }
  }
  return matches;
}

/**
 * Finds every occurrence of an IUPAC motif in `sequence` (forward strand, plus the reverse-complement
 * strand when {@link FindMotifOptions.searchReverseComplement} is set). Matching is per position and
 * fixed-length, exact unless {@link FindMotifOptions.maxMismatches} lets some positions differ; U is
 * read as T in the query and in the sequence. Overlapping hits of the same strand are merged into one
 * span (see {@link mergeOverlapping}). Results are in forward-sequence coordinates, sorted by `start`
 * then forward-before-reverse. Throws when `query` contains a non-IUPAC character.
 */
export function findMotif(sequence: string, query: string, options: FindMotifOptions = {}): MotifMatch[] {
  // Compile (and thereby validate the IUPAC codes) before any length short-circuit, so an invalid
  // query throws even when it is longer than the sequence — matching the documented contract.
  const forwardMotif = compileMotif(query);
  if (query.length === 0 || query.length > sequence.length) return [];
  // U is T before the query is complemented too: the complement of U is A, not U.
  const dnaQuery = query.replace(/u/gi, 'T');

  const allowed = budget(options.maxMismatches, query.length);
  const scan = (motif: Set<string>[]): Start[] =>
    scanStarts(sequence.length, motif.length, allowed, (i, j) => baseMatches(sequence[i], motif[j]));
  const forward = mergeOverlapping(scan(forwardMotif), query.length, false);
  if (!options.searchReverseComplement) return forward;

  const reverse = mergeOverlapping(scan(compileMotif(reverseComplement(dnaQuery))), query.length, true);
  return [...forward, ...reverse].sort(
    (a, b) => a.start - b.start || Number(a.isReverseComplement) - Number(b.isReverseComplement),
  );
}

export interface FindPeptideMotifOptions {
  /** How many positions of a hit may differ from the query (default 0: exact). */
  maxMismatches?: number;
}

/**
 * Finds every occurrence of a motif in a protein sequence: letter for letter, regardless of case, with
 * `X` in the query standing for any residue. An `X` in the sequence — a residue not known — fits only
 * an `X` of the query, and a gap or a stop (`-`, `*`) fits nothing. Overlapping hits are merged into
 * one span, as {@link findMotif} merges them; there is no reverse strand.
 */
export function findPeptideMotif(sequence: string, query: string, options: FindPeptideMotifOptions = {}): MotifMatch[] {
  if (query.length === 0 || query.length > sequence.length) return [];
  const allowed = budget(options.maxMismatches, query.length);
  // Case folded letter by letter, in ASCII: upper-casing the whole string can make one character two
  // (ß is SS) and move every index after it.
  const fits = (i: number, j: number): boolean => {
    const residue = asciiUpper(sequence.charCodeAt(i));
    if (residue === 45 || residue === 42 || residue === 46) return false; // - * .
    const wanted = asciiUpper(query.charCodeAt(j));
    return wanted === 88 || residue === wanted; // X
  };
  return mergeOverlapping(scanStarts(sequence.length, query.length, allowed, fits), query.length, false);
}

/** The code of a letter in upper case, of ASCII letters only. */
function asciiUpper(code: number): number {
  return code >= 97 && code <= 122 ? code - 32 : code;
}
