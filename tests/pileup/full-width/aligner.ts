import { Sequence } from '../../../src/alignment/types';
import { NeedleOptions } from '../../../src/needle';
import { ReadSequence, ReferenceAlignment } from './types';

/** Why a read did not make it into the alignment. */
export type UnmappedReason =
  /** The read carried no sequence at all. */
  | 'empty'
  /** It aligned, but over too little of the reference. */
  | 'low-coverage'
  /** It aligned over enough of the reference, but disagreed with it too much. */
  | 'low-identity'
  /** The aligner threw. */
  | 'error';

/** A read the aligner refused, with enough detail to explain the refusal to a person. */
export interface UnmappedRead {
  id: string;
  name: string;
  reason: UnmappedReason;
  /** Measured values for a threshold refusal (0..1); both 0 when the read never aligned. */
  coverage: number;
  identity: number;
  /** Error text for `reason: 'error'`. */
  message?: string;
}

/** What an aligner returns: the reads it placed, and the ones it would not. */
export interface ReadAlignerResult {
  alignment: ReferenceAlignment;
  unmapped: UnmappedRead[];
}

/**
 * Acceptance thresholds applied to a read after it is aligned. A read must clear BOTH to be placed;
 * anything else is reported as {@link UnmappedRead} rather than quietly stacked onto the reference,
 * because a read that does not belong to this target is far more misleading inside the pileup than
 * outside it.
 */
export interface AcceptanceThresholds {
  /** Minimum share of the reference the read must span, 0..1. */
  minCoverage: number;
  /** Minimum identity within that span, 0..1. */
  minIdentity: number;
}

/**
 * Deliberately permissive defaults: this is a viewer first, and a read that covers a tenth of a
 * short target at 70% identity is still something the user wants to SEE (and decide about) rather
 * than have silently withheld. Callers with a stricter contract pass their own.
 */
export const DEFAULT_ACCEPTANCE_THRESHOLDS: AcceptanceThresholds = {
  minCoverage: 0.1,
  minIdentity: 0.7,
};

/**
 * The one swappable step of the pipeline: reads + reference in, placed reads out.
 *
 * Everything downstream — pileup, variants, consensus — works off {@link ReferenceAlignment} and
 * knows nothing about how the placement was produced. That is the whole reason this is an interface:
 * the in-browser Needleman–Wunsch implementation is right for a short target and a handful of
 * Sanger-scale reads, and a WASM mapper is right for hundreds of thousands of short ones. Swapping
 * between them must stay a choice of implementation, not a rewrite.
 */
export interface ReadAligner {
  /** Stable identifier for the implementation, e.g. 'needle'. Shown in exports so a result is traceable. */
  readonly id: string;
  /** Human-facing description of exactly what was run, for the methods line of a report. */
  readonly description: string;
  align(reference: Sequence, reads: readonly ReadSequence[]): ReadAlignerResult;
}

/** Options for the built-in Needleman–Wunsch aligner. */
export interface NeedleAlignerOptions extends NeedleOptions {
  /**
   * Align each read in both orientations and keep the better-scoring one. Default true: strand is a
   * property of how the sample was sequenced, not something the user should have to declare, and on
   * a short reference the wrong orientation loses by a wide margin.
   */
  tryReverseComplement?: boolean;
  /** Acceptance thresholds; defaults to {@link DEFAULT_ACCEPTANCE_THRESHOLDS}. */
  thresholds?: Partial<AcceptanceThresholds>;
}
