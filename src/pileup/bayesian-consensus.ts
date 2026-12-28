import { findMinimalIupacCode, IUPAC_NUCLEOTIDES_LIST } from '../sequence/iupac.utils';
import { stretchEnd } from './stretch';
import { RowStretch } from './types';

/** The five things a column can be: a base, or the absence of one. */
const BASES = ['A', 'C', 'G', 'T'] as const;
const GAP = '-';
const CANDIDATES = [...BASES, GAP] as const;

type Candidate = (typeof CANDIDATES)[number];

/** One placed read, as the alignment block shows it. */
export interface BayesianConsensusRead extends Readonly<RowStretch> {
  /**
   * Phred qualities of the row's own bases: index `k` is the `k`-th non-gap of {@link gapped}.
   * Absent for a read that came without any (FASTA), which is scored at `defaultQuality` instead.
   */
  readonly quality?: readonly number[];
}

export interface BayesianConsensusOptions {
  /** Expected rate of substitution against the reference — the prior's width. Default 0.001. */
  mutationTheta?: number;
  /** Expected rate of indels. Default 0.0001: rarer than a substitution, and costlier if wrong. */
  indelTheta?: number;
  /** Quality assumed for a read that carries none. Default 30 — see {@link buildBayesianConsensus}. */
  defaultQuality?: number;
  /** Below this posterior margin (in phred units) the column is written as an IUPAC code. Default 10. */
  iupacThreshold?: number;
  /** Reads a column needs before it is called at all. Default 1. */
  minDepth?: number;
  /** Written where the column has less than `minDepth` reads. Default 'N'. */
  noCoverageChar?: string;
}

export interface BayesianConsensusResult {
  /** One character per column: a base, an IUPAC code, a gap, or the no-coverage character. */
  readonly sequence: string;
  /** Phred confidence of each column of {@link sequence}, rounded. */
  readonly confidences: readonly number[];
}

const DEFAULTS: Required<BayesianConsensusOptions> = {
  mutationTheta: 0.001,
  indelTheta: 0.0001,
  defaultQuality: 30,
  iupacThreshold: 10,
  minDepth: 1,
  noCoverageChar: 'N',
};

/**
 * The probability of an error is never taken as 1: a Q0 base means "no idea", not "certainly wrong",
 * and log(1 - 1) is -Infinity, which would erase the column rather than leave it undecided.
 */
const MAX_ERROR_PROBABILITY = 0.75;

/**
 * Builds a consensus by Bayesian inference over five hypotheses per column — the four bases and a
 * deletion — instead of counting votes.
 *
 * Why it is worth the arithmetic: a count treats every read alike, so two reads whose bases were
 * called at Q10 outvote one clean Q50 read, which is the opposite of what the evidence says. Here
 * every read contributes `log(1 - p_err)` to the base it read and `log(p_err / 3)` to the others, so
 * a confident read is worth many uncertain ones, and the answer is what the phred scores actually
 * imply. The reference is the prior, not a vote: it starts the column at `1 - θ` and only moves the
 * result where the reads are too weak to say anything of their own.
 *
 * A read with no qualities at all (FASTA, a plain consensus sequence) is scored at
 * `defaultQuality` — Q30, one error in a thousand. That is an assumption, not a measurement, and it
 * cuts both ways: it sits well below a clean capillary peak (Q50+ is routine mid-read), so a scored
 * read outweighs an unscored one base for base, but it is above a mediocre measured base, so an
 * unscored read is not free either. Callers holding files of unknown provenance should lower it.
 *
 * Gaps are read the same way but scored differently: a gap has no phred score of its own, so it
 * borrows the WEAKER of its two neighbours in the read. A deletion between two solid bases is solid;
 * one next to a doubtful base is doubtful.
 *
 * Columns with fewer than `minDepth` reads are not called at all: the prior alone would answer with
 * the reference, and a consensus that quietly repeats the reference where nothing was read is the
 * one output nobody can check.
 *
 * Two kinds of column produce no call, and they are deliberately different characters. Beyond the
 * reference's own span — where reads overhang a short target — the result is a gap, because the
 * consensus is a consensus of the TARGET and nothing out there has a place in it. Inside the span,
 * an unread column is `noCoverageChar`: it belongs to the target, and what is missing is evidence.
 */
export function buildBayesianConsensus(
  reference: string,
  reads: readonly BayesianConsensusRead[],
  options: BayesianConsensusOptions = {},
): BayesianConsensusResult {
  const { mutationTheta, indelTheta, defaultQuality, iupacThreshold, minDepth, noCoverageChar } = {
    ...DEFAULTS,
    ...options,
  };

  const columns = reads.reduce((max, read) => Math.max(max, stretchEnd(read)), reference.length);
  if (columns === 0) return { sequence: '', confidences: [] };

  const target = spanOf(reference);

  const logRefBase = Math.log(1 - mutationTheta - indelTheta);
  const logOtherBase = Math.log(mutationTheta / 3);
  const logDeletion = Math.log(indelTheta);
  const logInsertedBase = Math.log(indelTheta / 4);
  const logUniform = Math.log(1 / CANDIDATES.length);
  const iupacLogMargin = (iupacThreshold * Math.LN10) / 10;

  // Read by read, each over its own stretch: asking every read about every column would cost the whole
  // reference per read. A column still hears its reads in the order they were given.
  const observed: (Map<Candidate, number> | undefined)[] = new Array(columns);
  const depths = new Uint32Array(columns);
  for (const read of reads) {
    const row = prepareRow(read, defaultQuality);
    const to = Math.min(row.end, target.end);
    for (let col = Math.max(row.start, target.start); col < to; col++) {
      const scores = (observed[col] ??= priorAt(reference[col], {
        logRefBase,
        logOtherBase,
        logDeletion,
        logInsertedBase,
        logUniform,
      }));
      depths[col]++;
      observe(scores, row, col);
    }
  }

  let sequence = '';
  const confidences: number[] = [];

  for (let col = 0; col < columns; col++) {
    // Outside the target there is nothing to be a consensus OF. Reads run past both ends of a short
    // reference all the time (a 1 kb capillary read on a 400 bp amplicon), and those bases are real
    // sequence — but they are not part of what was being sequenced here, and a gap out there is the
    // reference's absence rather than an insertion some read carries.
    if (col < target.start || col >= target.end) {
      sequence += GAP;
      confidences.push(0);
      continue;
    }

    const scores = observed[col];
    // An unread column on its own, not only against the floor: a caller passing `minDepth: 0` is asking
    // for every covered column to be called, not for uncovered ones to be answered from the prior —
    // which would quietly write the reference where no read reached.
    if (!scores || depths[col] < minDepth) {
      sequence += noCoverageChar;
      confidences.push(0);
      continue;
    }

    const call = callColumn(scores, iupacThreshold, iupacLogMargin);
    sequence += call.character;
    confidences.push(call.confidence);
  }

  return { sequence, confidences };
}

/** First and last non-gap column of a row, `[start, end)` — the stretch it actually occupies. */
function spanOf(sequence: string): { start: number; end: number } {
  let start = -1;
  let end = 0;
  for (let col = 0; col < sequence.length; col++) {
    if (sequence[col] !== GAP) {
      if (start === -1) start = col;
      end = col + 1;
    }
  }
  return start === -1 ? { start: 0, end: sequence.length } : { start, end };
}

/** A read with everything the column loop needs precomputed: its span, and a quality per column. */
interface PreparedRow {
  readonly gapped: string;
  readonly start: number;
  readonly end: number;
  /** Phred score to use at a character of the row — the base's own, or a gap's borrowed one. */
  readonly qualityAt: (index: number) => number;
}

function prepareRow(read: BayesianConsensusRead, defaultQuality: number): PreparedRow {
  const { start, gapped, quality } = read;
  const basesBefore = new Int32Array(gapped.length);
  let bases = 0;
  for (let i = 0; i < gapped.length; i++) {
    basesBefore[i] = bases;
    if (gapped[i] !== GAP) bases++;
  }
  const qualityOf = (base: number): number => quality?.[base] ?? defaultQuality;

  return {
    gapped,
    start,
    end: stretchEnd(read),
    qualityAt: (index: number): number => {
      if (gapped[index] !== GAP) return qualityOf(basesBefore[index]);
      // A gap is only as trustworthy as the bases it sits between (both exist: a stretch starts and ends
      // on a base), so the weaker neighbour decides.
      const right = basesBefore[index];
      return Math.min(qualityOf(right - 1), qualityOf(right));
    },
  };
}

interface PriorLogs {
  readonly logRefBase: number;
  readonly logOtherBase: number;
  readonly logDeletion: number;
  readonly logInsertedBase: number;
  readonly logUniform: number;
}

/**
 * The column's starting belief, taken from the reference.
 *
 * An insertion column — one the reference does not have — gets the mirror image of the substitution
 * prior: the gap is the expected outcome and a base there costs `indelTheta`, because a column only
 * some reads carry is a claim about an insertion, not a free position.
 */
function priorAt(referenceChar: string | undefined, logs: PriorLogs): Map<Candidate, number> {
  const scores = new Map<Candidate, number>();
  const refBase = referenceChar?.toUpperCase();

  if (refBase === GAP) {
    for (const base of BASES) scores.set(base, logs.logInsertedBase);
    scores.set(GAP, logs.logRefBase);
    return scores;
  }
  if (refBase !== undefined && (BASES as readonly string[]).includes(refBase)) {
    for (const base of BASES) scores.set(base, base === refBase ? logs.logRefBase : logs.logOtherBase);
    scores.set(GAP, logs.logDeletion);
    return scores;
  }

  // No reference to lean on — off its ends, or an ambiguity code it would be wrong to take literally.
  for (const candidate of CANDIDATES) scores.set(candidate, logs.logUniform);
  return scores;
}

/** Folds one read's character at one column into the running log-scores. */
function observe(scores: Map<Candidate, number>, row: PreparedRow, col: number): void {
  const index = col - row.start;
  const character = row.gapped[index].toUpperCase();
  const errorProbability = Math.min(Math.pow(10, -row.qualityAt(index) / 10), MAX_ERROR_PROBABILITY);
  const logCorrect = Math.log(1 - errorProbability);

  if (character === GAP) {
    // A gap votes for the deletion and against every base — spread over four, since any of them
    // being the truth is a way for this gap to be a mistake.
    add(scores, GAP, logCorrect);
    const logWrong = Math.log(errorProbability / 4);
    for (const base of BASES) add(scores, base, logWrong);
    return;
  }

  const observed = IUPAC_NUCLEOTIDES_LIST[character];
  if (!observed || observed.length === 0) return; // Not a nucleotide at all — it says nothing.

  const logWrong = Math.log(errorProbability / 3);
  if (observed.length === 1) {
    for (const base of BASES) add(scores, base, base === observed[0] ? logCorrect : logWrong);
    add(scores, GAP, logWrong);
    return;
  }

  // An ambiguity code splits its correct-call probability across the bases it stands for, and keeps
  // the error mass for the ones it does not: an `R` is real evidence for A and for G, and evidence
  // against C and T, but it is not as strong for either as a plain `A` would be.
  const width = observed.length;
  const logAmbiguous = Math.log((1 - errorProbability) / width + (errorProbability * (width - 1)) / (3 * width));
  for (const base of BASES) add(scores, base, observed.includes(base) ? logAmbiguous : logWrong);
  add(scores, GAP, logWrong);
}

function add(scores: Map<Candidate, number>, candidate: Candidate, delta: number): void {
  scores.set(candidate, (scores.get(candidate) ?? Number.NEGATIVE_INFINITY) + delta);
}

/**
 * Turns the finished scores into a character and a confidence.
 *
 * The margin between the best candidate and the runner-up IS the phred confidence: a log-odds ratio
 * in base 10, times ten. Where that margin is too small to name one base, the column is written as
 * the narrowest IUPAC code covering everything still in contention — a real disagreement surfaces as
 * `R` or `Y` instead of being resolved by a rounding rule. A deletion never joins such a code: there
 * is no letter for "either a base or nothing".
 */
function callColumn(
  scores: Map<Candidate, number>,
  iupacThreshold: number,
  iupacLogMargin: number,
): { character: string; confidence: number } {
  const ranked = [...CANDIDATES].sort(
    (a, b) => (scores.get(b) ?? Number.NEGATIVE_INFINITY) - (scores.get(a) ?? Number.NEGATIVE_INFINITY),
  );
  const best = ranked[0];
  const bestScore = scores.get(best) ?? Number.NEGATIVE_INFINITY;
  const runnerUp = scores.get(ranked[1]) ?? Number.NEGATIVE_INFINITY;
  const margin = (10 * (bestScore - runnerUp)) / Math.LN10;

  if (best === GAP) return { character: GAP, confidence: Math.round(margin) };
  if (margin >= iupacThreshold) return { character: best, confidence: Math.round(margin) };

  const contenders = BASES.filter(base => bestScore - (scores.get(base) ?? Number.NEGATIVE_INFINITY) < iupacLogMargin);
  const probabilities = posteriors(scores);
  const covered = contenders.reduce((total, base) => total + (probabilities.get(base) ?? 0), 0);
  const missed = Math.max(1 - covered, 1e-10);

  return { character: findMinimalIupacCode(contenders), confidence: Math.round(-10 * Math.log10(missed)) };
}

/** Normalises the log-scores into posterior probabilities, in log space so nothing underflows. */
function posteriors(scores: Map<Candidate, number>): Map<Candidate, number> {
  const values = CANDIDATES.map(candidate => scores.get(candidate) ?? Number.NEGATIVE_INFINITY);
  const total = logSumExp(values);

  const probabilities = new Map<Candidate, number>();
  for (const candidate of CANDIDATES) {
    probabilities.set(candidate, Math.exp((scores.get(candidate) ?? Number.NEGATIVE_INFINITY) - total));
  }
  return probabilities;
}

/** log(Σ exp(x)), computed against the maximum so a column of tiny probabilities does not underflow. */
function logSumExp(values: readonly number[]): number {
  const max = Math.max(...values);
  if (!Number.isFinite(max)) return max;
  return max + Math.log(values.reduce((sum, value) => sum + Math.exp(value - max), 0));
}
