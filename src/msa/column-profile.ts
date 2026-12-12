import { assertTruthy } from '@fishka/assertions';
import { findMinimalIupacCode } from '../sequence/iupac.utils';
import { GappedRow } from './gapped-row';

/** What the residues of an alignment are: decides which symbols are residues and which are doubts. */
export type ResidueAlphabet = 'nucleotide' | 'protein';

const LETTERS = 26;
const CODE_A = 65;
const LOWER_A = 97;
const LETTER_T = 19;
const LETTER_U = 20;

/** What the rows of an alignment hold in each column: plain counts, with no reading of the symbols. */
export interface ColumnCounts {
  readonly width: number;
  readonly rowCount: number;
  /**
   * `letters[column * 26 + letter]` rows hold that letter in that column — `letter` is 0 for A, case
   * folded.
   */
  readonly letters: Uint32Array;
  /** Rows that hold, in each column, a residue that is no letter: `*`, `?`, a digit. */
  readonly others: Uint32Array;
}

/**
 * Counts what stands in every column of an alignment.
 *
 * A row that does not reach a column — a gap inside it, or the row ending earlier — adds nothing
 * there: the gaps of a column are `rowCount` less everything counted in it. Residues past `width`
 * are not counted.
 */
export function countColumns(rows: readonly GappedRow[], width: number): ColumnCounts {
  assertTruthy(Number.isInteger(width) && width >= 0, `Not a number of columns: ${width}.`);
  const letters = new Uint32Array(width * LETTERS);
  const others = new Uint32Array(width);
  let residues = '';
  const count = (column: number, position: number, length: number): void => {
    for (let offset = 0; offset < length; offset++) {
      // Setting the case bit folds A–Z onto a–z and maps nothing else into that range.
      const letter = (residues.charCodeAt(position + offset) | 0x20) - LOWER_A;
      if (letter >= 0 && letter < LETTERS) letters[(column + offset) * LETTERS + letter]++;
      else others[column + offset]++;
    }
  };
  for (const row of rows) {
    residues = row.residues;
    assertTruthy(
      row.gaps.end <= residues.length,
      `Gap map places residues up to ${row.gaps.end}, the row has only ${residues.length}.`,
    );
    row.gaps.forEachBlock(0, width, count);
  }
  return { width, rowCount: rows.length, letters, others };
}

/**
 * The residues that VOTE in a column: the ones that say what stands there. An ambiguity code (`N`,
 * `R`, `X`, `B`), a stop, a `?` is a row that has something in the column and does not say what —
 * it votes for nothing, and it is still a row that is not a gap.
 *
 * Indexed by character code below 128; the value is the residue's number (0 for A), or -1 for a
 * symbol that does not vote. In a nucleotide alignment `U` is the same residue as `T` and carries
 * T's number: an RNA row and a DNA row agree where one has U and the other T.
 */
export function votingResidues(alphabet: ResidueAlphabet): Int8Array {
  // A copy: the table behind it decides every summary, and is not the caller's to write to.
  return votesOf(alphabet).slice();
}

function votesOf(alphabet: ResidueAlphabet): Int8Array {
  return alphabet === 'protein' ? PROTEIN_VOTES : NUCLEOTIDE_VOTES;
}

function votes(residues: string, same: Record<string, string> = {}): Int8Array {
  const table = new Int8Array(128).fill(-1);
  for (const residue of residues) {
    const number = (same[residue] ?? residue).charCodeAt(0) - CODE_A;
    table[residue.charCodeAt(0)] = number;
    table[residue.toLowerCase().charCodeAt(0)] = number;
  }
  return table;
}

const NUCLEOTIDE_VOTES = votes('ACGTU', { U: 'T' });
/** The twenty, and the two that are coded for like them: selenocysteine (U) and pyrrolysine (O). */
const PROTEIN_VOTES = votes('ACDEFGHIKLMNPQRSTVWYUO');

/**
 * Residues a column is taken to spread its votes over when it is as diverse as it gets — the
 * reference its entropy is measured against. Twenty for a protein, though twenty-two symbols vote:
 * "every amino acid equally often" is the bottom of the scale as anybody reads it, and
 * selenocysteine and pyrrolysine do not move it. A column more diverse than the reference — the
 * twenty and one of those two, each once, already is — scores 0 like one exactly that diverse.
 */
const ALPHABET_SIZE: Record<ResidueAlphabet, number> = { nucleotide: 4, protein: 20 };

/** What a column of an alignment agrees on, and how well. */
export interface ColumnSummary {
  readonly alphabet: ResidueAlphabet;
  readonly width: number;
  readonly rowCount: number;
  /**
   * Character code of each column's consensus symbol, 0 where no row votes.
   *
   * The most frequent residue. On a tie — several residues equally frequent — the symbol that stands
   * for all of them: an IUPAC code for bases (`R` for A and G), `B`, `Z` or `J` for the amino acid
   * pairs that have a code, `X` for any other set of amino acids.
   */
  readonly consensus: Uint8Array;
  /**
   * The most frequent residues of each column, as a set of bits: bit `n` is the residue numbered `n`
   * by {@link votingResidues}. One bit as a rule, several on a tie, none where no row votes.
   */
  readonly modal: Uint32Array;
  /** Rows that hold the most frequent residue — each one of them, on a tie. */
  readonly modalCount: Uint32Array;
  /** Rows whose residue votes (see {@link votingResidues}). */
  readonly voting: Uint32Array;
  /** Rows that hold anything but a gap. */
  readonly occupied: Uint32Array;
  /**
   * How conserved each column is, from 0 to 1: `max(0, 1 - H / Href) × voting / rowCount`.
   *
   * `H` is the Shannon entropy of the residues that vote, and `Href` the reference it is measured
   * against: `log2(min(alphabet, voting))`, the alphabet being 4 bases or 20 amino acids. So
   * a column where every vote is for one residue scores 1 on the first factor and a column where no
   * two rows agree scores 0, however few rows there are — two rows that differ are not "half
   * conserved". The price is that the score depends on depth as well as on proportions: `A, C` is 0
   * and `A, A, C, C` is 0.5. The second factor is the share of rows that vote at all: a residue
   * shared by two rows of a hundred is not a conserved column, and an ambiguity code supports
   * nothing, like a gap.
   *
   * No row counts for more than another (no sequence weighting), and two residues are either the
   * same or different (no substitution matrix).
   */
  readonly conservation: Float64Array;
}

/** Reads the counts of the columns as residues of the given alphabet. */
export function summarizeColumns(counts: ColumnCounts, alphabet: ResidueAlphabet): ColumnSummary {
  const { width, rowCount, letters, others } = counts;
  const votingByLetter = votesOf(alphabet);
  const maxStates = ALPHABET_SIZE[alphabet];
  const consensus = new Uint8Array(width);
  const modal = new Uint32Array(width);
  const modalCount = new Uint32Array(width);
  const voting = new Uint32Array(width);
  const occupied = new Uint32Array(width);
  const conservation = new Float64Array(width);
  /** Votes per residue number, for the column in hand. */
  const tally = new Uint32Array(LETTERS);

  for (let column = 0; column < width; column++) {
    const base = column * LETTERS;
    tally.fill(0);
    let present = others[column];
    for (let letter = 0; letter < LETTERS; letter++) {
      const rows = letters[base + letter];
      if (rows === 0) continue;
      present += rows;
      const residue = votingByLetter[CODE_A + letter];
      if (residue >= 0) tally[residue] += rows;
    }
    occupied[column] = present;

    let votesCast = 0;
    let top = 0;
    for (let residue = 0; residue < LETTERS; residue++) {
      votesCast += tally[residue];
      if (tally[residue] > top) top = tally[residue];
    }
    voting[column] = votesCast;
    if (votesCast === 0) continue;

    let set = 0;
    let entropy = 0;
    for (let residue = 0; residue < LETTERS; residue++) {
      const rows = tally[residue];
      if (rows === 0) continue;
      if (rows === top) set |= 1 << residue;
      const share = rows / votesCast;
      entropy -= share * Math.log2(share);
    }
    modal[column] = set;
    modalCount[column] = top;
    // T and U share a number; where that residue wins alone, it is written with the letter more of
    // its rows use.
    const uracil =
      alphabet === 'nucleotide' && set === 1 << LETTER_T && letters[base + LETTER_U] > letters[base + LETTER_T];
    consensus[column] = consensusCode(set, alphabet, uracil);

    let agreement: number;
    if (votesCast === 1) {
      // One vote leaves nothing to disagree about.
      agreement = 1;
    } else if (top === 1) {
      // No two votes agree. Said outright: the entropy of that is the bound only up to rounding.
      agreement = 0;
    } else {
      agreement = Math.max(0, 1 - entropy / Math.log2(Math.min(maxStates, votesCast)));
    }
    conservation[column] = (agreement * votesCast) / rowCount;
  }
  return { alphabet, width, rowCount, consensus, modal, modalCount, voting, occupied, conservation };
}

/**
 * The consensus of an alignment as a sequence — one symbol per column — at a threshold: the
 * consensus symbol of {@link summarizeColumns} where its residues are held by at least `percent` of
 * ALL the rows, gaps counting against it; the alphabet's unknown (`N`, `X`) where they are not, or
 * where no row votes; and a gap (`-`) where more than half of the rows have a gap, and in every
 * column of an alignment of no rows. A threshold of 0
 * keeps the symbol of every column most rows reach.
 *
 * On a tie the symbol stands for several residues, and the rows holding any of them count: two A
 * and two G of four rows are an `R` held by all four.
 * @param percent An integer from 0 to 100.
 */
export function thresholdConsensus(summary: ColumnSummary, percent: number): string {
  assertTruthy(Number.isInteger(percent) && percent >= 0 && percent <= 100, `Not a percentage: ${percent}.`);
  const { width, rowCount, consensus, modal, modalCount, occupied } = summary;
  const unknown = summary.alphabet === 'protein' ? 'X' : 'N';
  let out = '';
  for (let column = 0; column < width; column++) {
    // More gaps than residues of any kind: the column is mostly not there. Of no rows, not at all.
    if (rowCount === 0 || 2 * (rowCount - occupied[column]) > rowCount) {
      out += '-';
      continue;
    }
    const held = modalCount[column] * bitCount(modal[column]);
    // Counted in whole rows, so that 7 of 10 is 70% exactly.
    out +=
      consensus[column] !== 0 && held * 100 >= percent * rowCount ? String.fromCharCode(consensus[column]) : unknown;
  }
  return out;
}

function bitCount(bits: number): number {
  let count = 0;
  for (let rest = bits; rest !== 0; rest &= rest - 1) count++;
  return count;
}

/** Amino acid pairs that have a code of their own. */
const AMINO_ACID_PAIRS: Record<string, string | undefined> = { DN: 'B', EQ: 'Z', IL: 'J' };

/** The character code of the one symbol that stands for a set of most frequent residues. */
function consensusCode(set: number, alphabet: ResidueAlphabet, uracil: boolean): number {
  const residues: string[] = [];
  for (let residue = 0; residue < LETTERS; residue++) {
    if (set & (1 << residue)) residues.push(String.fromCharCode(CODE_A + residue));
  }
  if (residues.length === 1) return uracil ? CODE_A + LETTER_U : residues[0].charCodeAt(0);
  const symbol = alphabet === 'protein' ? (AMINO_ACID_PAIRS[residues.join('')] ?? 'X') : findMinimalIupacCode(residues);
  return symbol.charCodeAt(0);
}
