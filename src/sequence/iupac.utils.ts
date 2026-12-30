/**
 * IUPAC nucleotide code mapping.
 * Maps each IUPAC code to the list of nucleotides it represents.
 */
export const IUPAC_NUCLEOTIDES_LIST: Record<string, string[]> = {
  A: ['A'],
  C: ['C'],
  G: ['G'],
  T: ['T'],
  R: ['A', 'G'], // puRine
  Y: ['C', 'T'], // pYrimidine
  S: ['G', 'C'], // Strong
  W: ['A', 'T'], // Weak
  K: ['G', 'T'], // Keto
  M: ['A', 'C'], // aMino
  B: ['C', 'G', 'T'], // not A
  D: ['A', 'G', 'T'], // not C
  H: ['A', 'C', 'T'], // not G
  V: ['A', 'C', 'G'], // not T
  N: ['A', 'C', 'G', 'T'], // aNy
};

/** Maps a sorted-and-joined set of nucleotides to its IUPAC code (e.g. 'AG' -> 'R'). */
export const NUCLEOTIDES_TO_IUPAC: Record<string, string> = ((): Record<string, string> => {
  const map: Record<string, string> = {};
  for (const [code, bases] of Object.entries(IUPAC_NUCLEOTIDES_LIST)) {
    const key = [...bases].sort().join('');
    map[key] = code;
  }
  return map;
})();

/**
 * Tells whether two nucleotide characters are IUPAC-compatible — i.e. the base sets they stand for
 * intersect, which is the honest test for "the same base" once ambiguity codes are in play (`R` vs
 * `A` is a match, `R` vs `C` is not). A gap never matches anything, not even another gap, and a
 * character outside the IUPAC alphabet only matches itself. `U` is read as `T`.
 */
export function iupacMatches(a: string, b: string): boolean {
  if (a === '-' || b === '-') return false;
  const upperA = asDna(a);
  const upperB = asDna(b);
  if (upperA === upperB) return true;
  const setA = IUPAC_NUCLEOTIDES_LIST[upperA];
  const setB = IUPAC_NUCLEOTIDES_LIST[upperB];
  if (!setA || !setB) return false;
  return setA.some(base => setB.includes(base));
}

function asDna(base: string): string {
  const upper = base.toUpperCase();
  return upper === 'U' ? 'T' : upper;
}

/**
 * Finds the narrowest IUPAC code covering every base in `bases`. An exact set hits the reverse table
 * ({A,G} -> 'R'); anything else falls back to the smallest code that still covers all of them, and
 * to 'N' when nothing narrower does (including an empty input).
 */
export function findMinimalIupacCode(bases: Iterable<string>): string {
  const wanted = [...new Set([...bases].map(base => base.toUpperCase()))].sort();
  if (wanted.length === 0) return 'N';

  const exact = NUCLEOTIDES_TO_IUPAC[wanted.join('')];
  if (exact) return exact;

  let bestCode = 'N';
  let bestSize = IUPAC_NUCLEOTIDES_LIST['N'].length + 1;
  for (const [code, covered] of Object.entries(IUPAC_NUCLEOTIDES_LIST)) {
    if (covered.length < bestSize && wanted.every(base => covered.includes(base))) {
      bestCode = code;
      bestSize = covered.length;
    }
  }
  return bestCode;
}
