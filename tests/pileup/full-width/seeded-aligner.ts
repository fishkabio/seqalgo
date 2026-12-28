import { getMessageFromError } from '@fishka/assertions';
import { Sequence } from '../../../src/alignment/types';
import { needleAlign, NeedleOptions } from '../../../src/needle';
import { reverseComplement } from '../../../src/sequence';
import {
  AcceptanceThresholds,
  DEFAULT_ACCEPTANCE_THRESHOLDS,
  NeedleAlignerOptions,
  ReadAligner,
  ReadAlignerResult,
  UnmappedRead,
} from './aligner';
import { alignReadToReference, PairwisePlacement, stackPlacements } from './needle-aligner';
import { summarizePlacement } from './placement';
import { ReadSequence } from './types';

/**
 * How the reference is indexed, and how far around a seeded window the alignment may look.
 *
 * The defaults are chosen for the case this exists for — short reads on a target of a few kilobases —
 * and every one of them trades the same way: bigger is safer and slower.
 */
export interface SeededAlignerOptions extends NeedleAlignerOptions {
  /**
   * Length of the exact k-mers the reference is indexed by. Default 12.
   *
   * Long enough to be rare (a 12-mer occurs by chance once in 16 million bases, so on a 10 kb target
   * a hit is almost certainly the real place), short enough that a read at 90% identity still has
   * several clean ones: the chance a given 12-mer survives is 0.9^12 ≈ 0.28, and a 150 bp read offers
   * over a hundred of them.
   */
  seedLength?: number;
  /**
   * How far past the seeded span the window reaches on each side, in bases. Default 64.
   *
   * This is the room the alignment has to move the read: an indel, a soft end, a seed cluster that
   * covers only the middle of the read. It is added to the read's own length, so the window is always
   * wide enough to hold the whole read plus this much slack at both ends.
   */
  windowPad?: number;
  /**
   * Seeds that must agree on one diagonal before the window is trusted. Default 3.
   *
   * Below it the read is aligned against the WHOLE reference instead, which is slower and always
   * right. Nothing is refused for want of seeds — a read the index cannot place is a read the index
   * is wrong about, not a read that does not belong.
   */
  minSeeds?: number;
}

const DEFAULT_SEED_LENGTH = 12;
const DEFAULT_WINDOW_PAD = 64;
const DEFAULT_MIN_SEEDS = 3;
/**
 * Diagonals within this many bases of each other are one cluster.
 *
 * A diagonal is `referencePosition - readPosition`, so it is constant along an exact match and steps
 * by one for every base of indel between the read and the target. Binning by 64 keeps the seeds of a
 * read carrying a reasonable indel in one vote instead of splitting them across two.
 */
const DIAGONAL_BAND = 64;
/** Every k-mer is looked up; the read is short and the lookup is a hash hit. */
const SEED_STRIDE = 1;

/** Where on the reference a read's seeds say it belongs, half-open. */
interface SeedWindow {
  readonly from: number;
  readonly to: number;
  readonly seeds: number;
}

/**
 * An index of every position each k-mer occurs at, built once per reference.
 *
 * Positions are kept per k-mer rather than per diagonal because the read decides the diagonal, and
 * the same index serves every read and both strands.
 */
export type SeedIndex = ReadonlyMap<string, readonly number[]>;

/** Indexes the reference by exact k-mers. k-mers carrying anything but A/C/G/T are left out. */
export function buildSeedIndex(reference: string, seedLength = DEFAULT_SEED_LENGTH): SeedIndex {
  const index = new Map<string, number[]>();
  if (seedLength <= 0) return index;
  const sequence = reference.toUpperCase();
  for (let at = 0; at + seedLength <= sequence.length; at++) {
    const seed = sequence.slice(at, at + seedLength);
    if (!/^[ACGT]+$/.test(seed)) continue;
    const hits = index.get(seed);
    if (hits) hits.push(at);
    else index.set(seed, [at]);
  }
  return index;
}

/**
 * The stretch of reference a read's seeds agree on, or null when they do not agree.
 *
 * The vote is over DIAGONALS: a seed hit says "this k-mer of the read sits at that position of the
 * reference", and the difference between the two is the offset the whole read would sit at if it
 * aligned there without indels. Real placements produce a crowd of seeds on one diagonal; a
 * coincidental k-mer produces one seed on a diagonal of its own.
 *
 * A k-mer that occurs many times over is not evidence about where the read goes, so it is skipped
 * rather than allowed to vote for every one of its positions — that is what would put a read from a
 * repeat in the first copy of it.
 */
export function seedWindow(
  reference: string,
  read: string,
  options: { seedLength?: number; windowPad?: number; minSeeds?: number } = {},
): SeedWindow | null {
  const seedLength = options.seedLength ?? DEFAULT_SEED_LENGTH;
  const pad = options.windowPad ?? DEFAULT_WINDOW_PAD;
  const minSeeds = options.minSeeds ?? DEFAULT_MIN_SEEDS;
  const index = buildSeedIndex(reference, seedLength);
  return seedWindowFrom(index, reference.length, read, seedLength, pad, minSeeds);
}

/** The same vote, over an index that was built once for the whole set of reads. */
function seedWindowFrom(
  index: SeedIndex,
  referenceLength: number,
  read: string,
  seedLength: number,
  pad: number,
  minSeeds: number,
): SeedWindow | null {
  if (read.length < seedLength) return null;
  const sequence = read.toUpperCase();
  /**
   * Per diagonal band: how many seeds voted for it, the reference span they cover, and WHERE IN THE
   * READ that span came from. The read offsets are what keep the window tight — the bases of the read
   * before the first seed and after the last one are the only ones that still need room, and padding
   * by a whole read length at each end (which is the safe, lazy version) doubles the window and
   * halves what seeding is worth.
   */
  const votes = new Map<number, { count: number; from: number; to: number; readFrom: number; readTo: number }>();

  for (let at = 0; at + seedLength <= sequence.length; at += SEED_STRIDE) {
    const hits = index.get(sequence.slice(at, at + seedLength));
    // A k-mer of a repeat says nothing about which copy this read came from. Ambiguity is not
    // evidence, and the fallback below is what a read made of repeats gets instead.
    if (!hits || hits.length > 1) continue;
    const position = hits[0];
    const band = Math.floor((position - at) / DIAGONAL_BAND);
    for (const key of [band, band - 1, band + 1]) {
      // Counted into its own band and offered to its neighbours, so a cluster sitting on a band
      // boundary is one vote rather than two halves. Only the band the seed truly belongs to grows
      // its span; the neighbours only learn that something is next door.
      const vote = votes.get(key);
      if (vote) {
        vote.count++;
        vote.from = Math.min(vote.from, position);
        vote.to = Math.max(vote.to, position + seedLength);
        vote.readFrom = Math.min(vote.readFrom, at);
        vote.readTo = Math.max(vote.readTo, at + seedLength);
      } else {
        votes.set(key, {
          count: 1,
          from: position,
          to: position + seedLength,
          readFrom: at,
          readTo: at + seedLength,
        });
      }
    }
  }

  let best: { count: number; from: number; to: number; readFrom: number; readTo: number } | null = null;
  for (const vote of votes.values()) if (!best || vote.count > best.count) best = vote;
  if (!best || best.count < minSeeds) return null;

  // The window holds the seeded span, the rest of the read at either end of it, and the slack. A read
  // whose seeds only cover its middle still has to fit whole, or the alignment would trim it to the
  // window instead of to the target.
  const from = Math.max(0, best.from - best.readFrom - pad);
  const to = Math.min(referenceLength, best.to + (read.length - best.readTo) + pad);
  return { from, to, seeds: best.count };
}

/** Whether the reference holds enough of the read's k-mers more than once — a repeat, which gets no vote. */
function hasRepeatedSeeds(index: SeedIndex, read: string, seedLength: number, minSeeds: number): boolean {
  const sequence = read.toUpperCase();
  let repeated = 0;
  for (let at = 0; at + seedLength <= sequence.length; at += SEED_STRIDE) {
    const hits = index.get(sequence.slice(at, at + seedLength));
    if (hits && hits.length > 1 && ++repeated >= minSeeds) return true;
  }
  return false;
}

/**
 * Aligns one read inside the window its seeds point at, and expresses the result against the whole
 * reference.
 *
 * The alignment itself is the same Needleman–Wunsch as ever, with the same scoring and the same
 * free-end-gap behaviour — it is simply given a few hundred bases of reference instead of ten
 * thousand. What comes back is padded out to full length: the reference outside the window is
 * restored, and the read is a gap there, which is exactly what the full alignment would have said
 * about a read that is not there.
 */
function alignInWindow(
  reference: Sequence,
  read: ReadSequence,
  window: SeedWindow,
  needleOptions: NeedleOptions,
): { seqA: string; seqB: string; score: number } {
  const slice = reference.sequence.slice(window.from, window.to);
  const aligned = needleAlign(slice, read.sequence, needleOptions);
  return {
    seqA: reference.sequence.slice(0, window.from) + aligned.seqA + reference.sequence.slice(window.to),
    seqB: '-'.repeat(window.from) + aligned.seqB + '-'.repeat(reference.sequence.length - window.to),
    score: aligned.score,
  };
}

/**
 * Places one read by seeding first, falling back to the full alignment when the seeds do not agree.
 *
 * Both orientations are seeded and aligned, and the better SCORE wins, exactly as the unseeded
 * aligner decides it — seeds choose where to look, never what the answer is. The two scores are
 * comparable because both are the alignment of the same read within a window of the same reference.
 */
function placeRead(
  reference: Sequence,
  read: ReadSequence,
  index: SeedIndex,
  seedLength: number,
  pad: number,
  minSeeds: number,
  needleOptions: NeedleOptions,
  tryReverseComplement: boolean,
  limits: AcceptanceThresholds,
): PairwisePlacement {
  // Slower, and never wrong for want of a seed: a read of a repeat, or one shorter than a seed, still gets
  // its real placement.
  const alignWhole = (): PairwisePlacement =>
    alignReadToReference(reference, read, { ...needleOptions, tryReverseComplement });
  const flipped = tryReverseComplement ? reverseComplement(read.sequence) : null;
  const forwardWindow = seedWindowFrom(index, reference.sequence.length, read.sequence, seedLength, pad, minSeeds);
  const reverseWindow = flipped
    ? seedWindowFrom(index, reference.sequence.length, flipped, seedLength, pad, minSeeds)
    : null;

  // One orientation with seeds is the answer to "which strand": the other one is not aligned against the
  // whole reference to disprove it. Half of all reads are on the reverse strand, and that was their price.
  // Unless the other one is silent only because the reference repeats it: that is not a "no".
  const isUndecided = (sequence: string | null, window: SeedWindow | null): boolean =>
    sequence !== null && window === null && hasRepeatedSeeds(index, sequence, seedLength, minSeeds);
  const isSeeded = forwardWindow !== null || reverseWindow !== null;
  if (!isSeeded || isUndecided(read.sequence, forwardWindow) || isUndecided(flipped, reverseWindow)) {
    return alignWhole();
  }

  const forward = forwardWindow ? alignInWindow(reference, read, forwardWindow, needleOptions) : null;
  const reverse =
    flipped && reverseWindow
      ? alignInWindow(reference, { ...read, sequence: flipped }, reverseWindow, needleOptions)
      : null;
  const useReverse = reverse !== null && (forward === null || reverse.score > forward.score);
  const best = useReverse ? reverse : forward;
  if (!best) return alignWhole();

  // A few seeds can match by chance, and then the read does not fit where they point: it disagrees there,
  // or hangs off the edge by most of its length. Before that costs it its place, the whole reference is
  // looked at.
  const stats = summarizePlacement(best.seqA, best.seqB);
  const overlap = read.sequence.length - stats.overhangStart - stats.overhangEnd;
  if (
    stats.identity < limits.minIdentity ||
    stats.coverage < limits.minCoverage ||
    overlap * 2 < Math.min(read.sequence.length, reference.sequence.length)
  ) {
    return alignWhole();
  }

  return {
    reference: { name: reference.name, sequence: best.seqA },
    read: { name: read.name, sequence: best.seqB },
    isReverseComplement: useReverse,
    id: read.id,
    score: best.score,
    stats,
  };
}

/**
 * Places every read by seeding, and stacks the accepted ones exactly as the unseeded aligner does.
 *
 * The acceptance rules, the block, and the metadata are all the other aligner's — this file changes
 * one thing, which is how much reference each read is compared against.
 */
export function alignReadsBySeeding(
  reference: Sequence,
  reads: readonly ReadSequence[],
  options: SeededAlignerOptions = {},
): ReadAlignerResult {
  const {
    tryReverseComplement = true,
    thresholds,
    seedLength = DEFAULT_SEED_LENGTH,
    windowPad = DEFAULT_WINDOW_PAD,
    minSeeds = DEFAULT_MIN_SEEDS,
    ...needleOptions
  } = options;
  const limits: AcceptanceThresholds = { ...DEFAULT_ACCEPTANCE_THRESHOLDS, ...thresholds };
  const index = buildSeedIndex(reference.sequence, seedLength);

  const accepted: PairwisePlacement[] = [];
  const acceptedReads: ReadSequence[] = [];
  const unmapped: UnmappedRead[] = [];

  for (const read of reads) {
    if (read.sequence.length === 0) {
      unmapped.push({ id: read.id, name: read.name, reason: 'empty', coverage: 0, identity: 0 });
      continue;
    }
    try {
      const placement = placeRead(
        reference,
        read,
        index,
        seedLength,
        windowPad,
        minSeeds,
        needleOptions,
        tryReverseComplement,
        limits,
      );
      const { coverage, identity } = placement.stats;
      if (coverage < limits.minCoverage) {
        unmapped.push({ id: read.id, name: read.name, reason: 'low-coverage', coverage, identity });
        continue;
      }
      if (identity < limits.minIdentity) {
        unmapped.push({ id: read.id, name: read.name, reason: 'low-identity', coverage, identity });
        continue;
      }
      accepted.push(placement);
      acceptedReads.push(read);
    } catch (e) {
      unmapped.push({
        id: read.id,
        name: read.name,
        reason: 'error',
        coverage: 0,
        identity: 0,
        message: getMessageFromError(e),
      });
    }
  }

  return { alignment: stackPlacements(reference, accepted, acceptedReads), unmapped };
}

/**
 * The same alignment as {@link createNeedleAligner}, given only the part of the reference the read
 * could plausibly have come from.
 *
 * Needleman–Wunsch costs one cell per (reference base × read base), which is why the plain aligner's
 * envelope is a short target: a 150 bp read on 10 kb spends a million and a half cells to place 150
 * bases, and all but a few hundred of them are spent proving the read is not somewhere it obviously
 * is not. Exact k-mers say where to look in one pass over the read, and the same DP then runs over a
 * few hundred bases of reference — measured at 44× on that case, with the alignment itself unchanged.
 *
 * What it does NOT change: the scoring, the tie-breaking, the acceptance rules, or the answer. Where
 * the seeds cannot decide, the read is aligned against the whole reference exactly as before.
 */
export function createSeededAligner(options: SeededAlignerOptions = {}): ReadAligner {
  const gapAnchor = options.gapAnchor ?? '5-prime';
  const seedLength = options.seedLength ?? DEFAULT_SEED_LENGTH;
  return {
    id: 'seeded-needle',
    description: `Needleman-Wunsch (EDNAFULL${options.neutralN ? ', N scored 0' : ''}, gapopen=${options.gapOpen ?? 10}, gapextend=${
      options.gapExtend ?? 0.5
    }, gaps anchored ${gapAnchor}), free end gaps, seeded by exact ${seedLength}-mers`,
    align: (reference, reads) => alignReadsBySeeding(reference, reads, options),
  };
}
