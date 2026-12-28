import { BayesianConsensusRead, buildBayesianConsensus } from '../../src/pileup/bayesian-consensus';
import { trimStretch } from '../../src/pileup/stretch';

/** A read of `sequence` whose every base carries the same phred score. */
function read(sequence: string, quality?: number): BayesianConsensusRead {
  if (quality === undefined) return trimStretch(0, sequence);
  const bases = [...sequence].filter(character => character !== '-').length;
  return { ...trimStretch(0, sequence), quality: Array<number>(bases).fill(quality) };
}

describe('buildBayesianConsensus', () => {
  it('lets one confident read outweigh two doubtful ones — which counting votes cannot do', () => {
    // Q40 says one error in ten thousand; Q10 says one in ten. Two reads at Q10 agreeing on G is far
    // weaker evidence than a single Q40 read reading A, and a majority vote gets this exactly wrong.
    const consensus = buildBayesianConsensus('ACGT', [read('AAAA', 40), read('AGAA', 10), read('AGAA', 10)]);

    expect(consensus.sequence).toBe('AAAA');
  });

  it('lets doubtful reads win once there are enough of them', () => {
    // The same shape at a smaller quality gap: three Q20 reads (one error in a hundred each) do
    // outweigh one Q30. The method is a scale, not a veto for the best-scored read.
    const consensus = buildBayesianConsensus('ACGT', [
      read('AAAA', 30),
      read('AGAA', 20),
      read('AGAA', 20),
      read('AGAA', 20),
    ]);

    expect(consensus.sequence).toBe('AGAA');
  });

  it('scores a read that carries no quality at Q30 by default', () => {
    // A FASTA read is evidence, but weaker than a measured one. Its default is an option, so the two
    // ends of that scale are checked here rather than assumed: at Q50 the measured read wins the
    // column outright, and at Q10 the unscored pair wins it.
    const unscored = [read('AGAA'), read('AGAA')];

    expect(buildBayesianConsensus('ACGT', [read('AAAA', 50), ...unscored]).sequence).toBe('AGAA');
    expect(buildBayesianConsensus('ACGT', [read('AAAA', 50), ...unscored], { defaultQuality: 10 }).sequence).toBe(
      'AAAA',
    );
  });

  it('writes an IUPAC code where the reads cannot settle the column', () => {
    // Two reads of the same quality, disagreeing at a column the reference calls C. The code covers
    // THREE bases, not two, and that is the arithmetic rather than a bug: each read makes the other's
    // base an error of the same size, so A and G end up exactly where the reference's own C sits —
    // one read contradicting another is also evidence that neither of them read it right.
    const consensus = buildBayesianConsensus('ACGT', [read('AAAA', 30), read('AGAA', 30)]);

    expect(consensus.sequence).toBe('AVAA');
  });

  it('names one base as soon as the two sides of a disagreement differ in quality', () => {
    const consensus = buildBayesianConsensus('ACGT', [read('AAAA', 40), read('AGAA', 20)]);

    expect(consensus.sequence).toBe('AAAA');
  });

  it('calls a deletion when the reads carry one, and keeps the reference base when they do not', () => {
    expect(buildBayesianConsensus('ACGT', [read('A-GT', 30), read('A-GT', 30)]).sequence).toBe('A-GT');
    expect(buildBayesianConsensus('ACGT', [read('ACGT', 30), read('ACGT', 30)]).sequence).toBe('ACGT');
  });

  it('does not read a read’s padding as a deletion', () => {
    // The row is gapped either side of the read — those columns were never sequenced by it. Counted
    // as deletions they would delete the whole target the moment one short read was added.
    const consensus = buildBayesianConsensus('ACGTACGT', [read('--GTAC--', 30)]);

    expect(consensus.sequence).toBe('NNGTACNN');
  });

  it('writes N where no read reached, rather than repeating the reference', () => {
    const consensus = buildBayesianConsensus('ACGT', [read('AC--', 30)]);

    expect(consensus.sequence).toBe('ACNN');
    // No coverage is no confidence, whatever the prior would have said.
    expect(consensus.confidences[2]).toBe(0);
    expect(consensus.confidences[3]).toBe(0);
  });

  it('scores a gap by its weaker neighbour, so a doubtful edge cannot delete a base', () => {
    // The same deletion in the same two reads; only the quality of the base beside the gap changes.
    // Deleting a base the target has is the costlier mistake (the prior says indels are rare), so a
    // gap standing next to a Q3 base does not carry the column, while one between clean bases does.
    const solid = buildBayesianConsensus('ACGT', [
      { ...trimStretch(0, 'A-GT'), quality: [40, 40, 40] },
      { ...trimStretch(0, 'A-GT'), quality: [40, 40, 40] },
    ]);
    const shaky = buildBayesianConsensus('ACGT', [
      { ...trimStretch(0, 'A-GT'), quality: [40, 3, 40] },
      { ...trimStretch(0, 'A-GT'), quality: [40, 3, 40] },
    ]);

    expect(solid.sequence).toBe('A-GT');
    expect(shaky.sequence).toBe('ACGT');
  });

  it('needs evidence before it accepts an insertion the reference does not have', () => {
    // A column only some reads carry: the prior expects a gap there, so a single doubtful base does
    // not open an insertion, while two clean ones do.
    const doubtful = buildBayesianConsensus('AC-GT', [read('AC-GT', 30), read('ACAGT', 3)]);
    const clean = buildBayesianConsensus('AC-GT', [read('ACAGT', 40), read('ACAGT', 40)]);

    expect(doubtful.sequence).toBe('AC-GT');
    expect(clean.sequence).toBe('ACAGT');
  });

  it('takes an ambiguity code in a read as evidence for both of its bases', () => {
    // `R` is A-or-G: it must not be read as a literal base, and it must not be discarded either. Two
    // reads reading R settle the column no further than R itself.
    const consensus = buildBayesianConsensus('ACGT', [read('ARGT', 30), read('ARGT', 30)]);

    expect(consensus.sequence).toBe('ARGT');
  });

  it('reports a confidence that grows with agreement', () => {
    const one = buildBayesianConsensus('ACGT', [read('ACGT', 30)]);
    const three = buildBayesianConsensus('ACGT', [read('ACGT', 30), read('ACGT', 30), read('ACGT', 30)]);

    expect(three.confidences[0]).toBeGreaterThan(one.confidences[0]);
  });

  it('keeps a read’s overhang out of the consensus', () => {
    // A capillary read is routinely longer than the amplicon it was run on: the block grows either
    // side of the reference to hold those bases. They are real sequence, but they are not part of the
    // target, and a consensus that swallowed them would be longer than the thing it describes.
    const consensus = buildBayesianConsensus('--ACGT--', [read('GGACGTGG', 40)]);

    expect(consensus.sequence).toBe('--ACGT--');
  });

  it('honours a depth floor above one', () => {
    const shallow = buildBayesianConsensus('ACGT', [read('ACGT', 40)], { minDepth: 2 });
    const deep = buildBayesianConsensus('ACGT', [read('ACGT', 40), read('ACGT', 40)], { minDepth: 2 });

    expect(shallow.sequence).toBe('NNNN');
    expect(deep.sequence).toBe('ACGT');
  });

  it('scores each gap of a run by its own neighbours', () => {
    // A run of two deleted columns with deliberately lopsided neighbours: Q40 on the left, Q2 on the
    // right. Both gaps must take the weaker end (Q2), which is too weak to delete anything — an
    // indexing slip that grabbed the left neighbour instead would delete the pair confidently.
    const shaky = buildBayesianConsensus('ACGTA', [
      { ...trimStretch(0, 'A--TA'), quality: [40, 2, 2] },
      { ...trimStretch(0, 'A--TA'), quality: [40, 2, 2] },
    ]);
    const solid = buildBayesianConsensus('ACGTA', [
      { ...trimStretch(0, 'A--TA'), quality: [40, 40, 40] },
      { ...trimStretch(0, 'A--TA'), quality: [40, 40, 40] },
    ]);

    expect(shaky.sequence).toBe('ACGTA');
    expect(solid.sequence).toBe('A--TA');
  });

  it('answers an uncovered column even when the caller sets no depth floor', () => {
    // `minDepth: 0` asks for every covered column to be called; it does not ask for uncovered ones to
    // be answered from the prior, which would write the reference where nothing was read.
    const consensus = buildBayesianConsensus('ACGT', [read('AC--', 40)], { minDepth: 0 });

    expect(consensus.sequence).toBe('ACNN');
  });

  it('takes an N in a read as "a base, but which one is unknown"', () => {
    // Not as no observation: it argues against a deletion, and leaves the four bases as the prior had
    // them — so over a reference base the column resolves to that base rather than to N.
    expect(buildBayesianConsensus('ACGT', [read('ANGT', 30), read('ANGT', 30)]).sequence).toBe('ACGT');
    // With no prior to fall back on there is nothing to resolve it with, and the column stays N.
    expect(buildBayesianConsensus('ANGT', [read('ANGT', 30), read('ANGT', 30)]).sequence).toBe('ANGT');
  });

  it('reads an ambiguity code in the REFERENCE as no prior at all', () => {
    // The reference says "either", so it cannot favour a base; the reads decide alone, and a single
    // clean read is enough where an informative prior would have had to be overcome.
    const consensus = buildBayesianConsensus('ARGT', [read('AAGT', 30)]);

    expect(consensus.sequence).toBe('AAGT');
  });

  it('calls nothing at all when there are no reads', () => {
    const consensus = buildBayesianConsensus('ACGT', []);

    expect(consensus.sequence).toBe('NNNN');
    expect(consensus.confidences).toEqual([0, 0, 0, 0]);
  });

  it('returns nothing for nothing', () => {
    expect(buildBayesianConsensus('', [])).toEqual({ sequence: '', confidences: [] });
  });
});
