import { reverseComplement } from '../sequence/sequence.utils';
import { GeneticCode, STANDARD_GENETIC_CODE } from './genetic-code';

export interface HasStopCodonOptions {
  /** The reading frames looked through: the first, the three of the strand, or all six. Default 1. */
  readonly frames?: 1 | 3 | 6;
  /** Default {@link STANDARD_GENETIC_CODE}. */
  readonly geneticCode?: GeneticCode;
  /** Forgive a stop at the very end of the strand, where a coding sequence has its own. Default false. */
  readonly ignoreTerminal?: boolean;
}

/**
 * Tells whether a nucleotide sequence has a stop codon in any of the frames looked through.
 *
 * `U` is read as `T`. Everything that is no letter is dropped first, so that a row of an alignment is read in the
 * frame of its own sequence; `?`, a base that is there but not known, keeps its place. Ambiguity codes are not
 * resolved: `TRA` is a stop whichever base is meant, but is not counted as one.
 */
export function hasStopCodon(sequence: string, options: HasStopCodonOptions = {}): boolean {
  const { frames = 1, geneticCode = STANDARD_GENETIC_CODE, ignoreTerminal = false } = options;
  const dna = sequence
    .toUpperCase()
    .replace(/\?/g, 'N')
    .replace(/[^A-Z]/g, '')
    .replace(/U/g, 'T');
  const inStrand = (strand: string): boolean => {
    // Only a codon that ends the strand is forgiven, not the last whole one of a shifted frame.
    const end = ignoreTerminal ? strand.length - 1 : strand.length;
    for (let frame = 0; frame < Math.min(frames, 3); frame++) {
      for (let at = frame; at + 3 <= end; at += 3) {
        if (geneticCode[strand.slice(at, at + 3)] === '*') return true;
      }
    }
    return false;
  };
  return inStrand(dna) || (frames === 6 && inStrand(reverseComplement(dna)));
}
