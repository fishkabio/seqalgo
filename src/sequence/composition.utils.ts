/** What a sequence is a sequence of. */
export type SequenceType = 'dna' | 'rna' | 'protein';

export interface DetectSequenceTypeOptions {
  /** Look at no more than this many letters: a long file is settled by its beginning. Default: all of them. */
  readonly maxLetters?: number;
}

/** The amino acids whose letters stand for no nucleotide. Every nucleotide code is an amino acid as well. */
const PROTEIN_ONLY = new Set('EFILOPQZJ');
/** Above this share of such letters it is a protein: in real ones they are about a third. */
const PROTEIN_SHARE = 0.05;

/**
 * Guesses by the letters whether sequences are DNA, RNA or protein; several, such as the rows of an alignment, are
 * judged as one. Null when there is nothing to judge by: no letters, or only `X`.
 *
 * Counted are the letters no nucleotide has, as the ambiguity codes make every nucleotide letter an amino acid too.
 * `X` says nothing: it is any residue in a protein and masked bases in DNA. So a peptide of nothing but nucleotide
 * letters (`GGGGSGGGGS`) is taken for DNA. RNA has more `U` than `T`.
 */
export function detectSequenceType(
  sequences: string | Iterable<string>,
  { maxLetters = Infinity }: DetectSequenceTypeOptions = {},
): SequenceType | null {
  let letters = 0;
  let proteinOnly = 0;
  let t = 0;
  let u = 0;
  scan: for (const sequence of typeof sequences === 'string' ? [sequences] : sequences) {
    for (let i = 0; i < sequence.length; i++) {
      if (letters >= maxLetters) break scan;
      const letter = sequence[i].toUpperCase();
      if (letter < 'A' || letter > 'Z' || letter === 'X') continue;
      letters++;
      if (PROTEIN_ONLY.has(letter)) proteinOnly++;
      else if (letter === 'T') t++;
      else if (letter === 'U') u++;
    }
  }
  if (letters === 0) return null;
  if (proteinOnly / letters > PROTEIN_SHARE) return 'protein';
  return u > t ? 'rna' : 'dna';
}

/**
 * The share of G and C, 0..1, among the bases known to be one or the other: `S` is G or C and `W` is A or T, while
 * the other ambiguity codes, gaps and anything else are left out. Null when no base is left.
 */
export function gcContent(sequence: string): number | null {
  let gc = 0;
  let at = 0;
  for (let i = 0; i < sequence.length; i++) {
    switch (sequence[i]) {
      case 'G':
      case 'C':
      case 'S':
      case 'g':
      case 'c':
      case 's':
        gc++;
        break;
      case 'A':
      case 'T':
      case 'U':
      case 'W':
      case 'a':
      case 't':
      case 'u':
      case 'w':
        at++;
        break;
    }
  }
  return gc + at === 0 ? null : gc / (gc + at);
}
