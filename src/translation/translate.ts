import { IUPAC_NUCLEOTIDES_LIST } from '../sequence/iupac.utils';
import { GeneticCode, STANDARD_GENETIC_CODE } from './genetic-code';

/** Options for {@link translate}. */
export interface TranslateOptions {
  /** Genetic code to use; defaults to the Standard Code. */
  geneticCode?: GeneticCode;
  /** Stop at the first stop codon instead of translating through it. */
  toStop?: boolean;
  /** Amino-acid symbol for a codon that names no residue: `NNN`, a gap, any other character. */
  unknown?: string;
}

/** The IUPAC letters that stand for a pair of amino acids, by the pair in alphabetical order. */
const AMINO_ACID_PAIR: Readonly<Record<string, string>> = { DN: 'B', EQ: 'Z', IL: 'J' };

/**
 * The residue a codon with ambiguity codes still names: the one every codon it can be reads as (`GTK` is
 * GTG or GTT, both V), or the letter of a pair (`RAY` is N or D: B). Undefined when it is neither.
 */
function translateAmbiguousCodon(codon: string, code: GeneticCode): string | undefined {
  const residues = new Set<string>();
  for (const first of IUPAC_NUCLEOTIDES_LIST[codon[0]] ?? []) {
    for (const second of IUPAC_NUCLEOTIDES_LIST[codon[1]] ?? []) {
      for (const third of IUPAC_NUCLEOTIDES_LIST[codon[2]] ?? []) {
        const residue = code[first + second + third];
        if (residue === undefined) return undefined;
        residues.add(residue);
        if (residues.size > 2) return undefined;
      }
    }
  }
  const letters = [...residues].sort().join('');
  return letters.length === 1 ? letters : AMINO_ACID_PAIR[letters];
}

/**
 * Translate a nucleotide sequence to a one-letter amino-acid string, reading frame 0.
 * A trailing partial codon is ignored; `U`/`u` are read as `T`. A codon with IUPAC ambiguity codes is the
 * residue it names whichever base is meant, or `B`/`Z`/`J` for a pair, as GenBank writes its own proteins;
 * one that names no residue becomes {@link TranslateOptions.unknown} (default `X`). Slice the input yourself
 * to translate a different frame.
 */
export function translate(sequence: string, options: TranslateOptions = {}): string {
  const code = options.geneticCode ?? STANDARD_GENETIC_CODE;
  const unknown = options.unknown ?? 'X';
  // Drop whitespace so formatted input (newlines, spaces) never silently shifts the reading frame.
  const dna = sequence.toUpperCase().replace(/\s/g, '').replace(/U/g, 'T');
  const codons = Math.floor(dna.length / 3);
  let protein = '';
  for (let i = 0; i < codons; i++) {
    const codon = dna.substr(i * 3, 3);
    const aminoAcid = code[codon] ?? translateAmbiguousCodon(codon, code) ?? unknown;
    if (options.toStop && aminoAcid === '*') break;
    protein += aminoAcid;
  }
  return protein;
}
