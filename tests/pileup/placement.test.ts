import { summarizePlacement } from '../../src/pileup/placement';
import { frameReference, trimStretch } from '../../src/pileup/stretch';
import { ReadPlacementStats } from '../../src/pileup/types';

/** The two rows as they are read by eye, one above the other. */
function summarize(gappedReference: string, gappedRead: string): ReadPlacementStats {
  return summarizePlacement(frameReference(gappedReference), trimStretch(0, gappedRead));
}

describe('summarizePlacement', () => {
  it('scopes everything to the read window, ignoring the reference it never reached', () => {
    const stats = summarize('ACGTACGT', '--GTACG-');
    expect(stats.start).toBe(2);
    expect(stats.end).toBe(7);
    expect(stats.overlapStart).toBe(2);
    expect(stats.overlapEnd).toBe(7);
    expect(stats.refStart).toBe(3);
    expect(stats.refEnd).toBe(7);
    expect(stats.matches).toBe(5);
    expect(stats.mismatches).toBe(0);
    expect(stats.insertions).toBe(0);
    expect(stats.deletions).toBe(0);
    expect(stats.identity).toBe(1);
    expect(stats.coverage).toBe(5 / 8);
  });

  it('counts a substitution against identity but not against coverage', () => {
    const stats = summarize('ACGTACGT', '--GTTCG-');
    expect(stats.matches).toBe(4);
    expect(stats.mismatches).toBe(1);
    expect(stats.identity).toBe(0.8);
    expect(stats.coverage).toBe(5 / 8);
  });

  it('counts an internal deletion as a covered reference base and against identity', () => {
    const stats = summarize('ACGTACGT', '--GT-CG-');
    expect(stats.matches).toBe(4);
    expect(stats.deletions).toBe(1);
    expect(stats.identity).toBe(0.8);
    expect(stats.coverage).toBe(5 / 8);
  });

  it('counts an internal insertion against identity but leaves coverage alone', () => {
    const stats = summarize('ACG-TACGT', '--GATACG-');
    expect(stats.refStart).toBe(3);
    expect(stats.refEnd).toBe(7);
    expect(stats.matches).toBe(5);
    expect(stats.insertions).toBe(1);
    expect(stats.identity).toBe(5 / 6);
    expect(stats.coverage).toBe(5 / 8);
  });

  it('does NOT count a read overhanging the reference as insertions', () => {
    // A read longer than the reference on both sides: the flanking bases had nothing to be compared
    // against. Counting them as insertions would sink a long Sanger read on a short amplicon.
    const stats = summarize('---ACGT---', 'TTTACGTTTT');
    expect(stats.start).toBe(0);
    expect(stats.end).toBe(10);
    expect(stats.overlapStart).toBe(3);
    expect(stats.overlapEnd).toBe(7);
    expect(stats.insertions).toBe(0);
    expect(stats.matches).toBe(4);
    expect(stats.identity).toBe(1);
    expect(stats.coverage).toBe(1);
    expect(stats.overhangStart).toBe(3);
    expect(stats.overhangEnd).toBe(3);
  });

  it('still catches disagreement inside the overlap of an overhanging read', () => {
    const stats = summarize('---ACGT---', 'TTTAGGTTTT');
    expect(stats.matches).toBe(3);
    expect(stats.mismatches).toBe(1);
    expect(stats.identity).toBe(0.75);
  });

  it('treats an ambiguity code as compatible, not as a mismatch', () => {
    const stats = summarize('ACGTACGT', '--RTACG-');
    expect(stats.matches).toBe(5);
    expect(stats.mismatches).toBe(0);
  });

  it('reports an all-gap read as an empty placement', () => {
    const stats = summarize('ACGT', '----');
    expect(stats.start).toBe(0);
    expect(stats.end).toBe(0);
    expect(stats.refStart).toBeNull();
    expect(stats.refEnd).toBeNull();
    expect(stats.identity).toBe(0);
    expect(stats.coverage).toBe(0);
  });

  it('reports a read that shares no column with the reference as covering nothing', () => {
    const stats = summarize('ACGT------', '----TTTTTT');
    expect(stats.overlapEnd).toBe(stats.overlapStart);
    expect(stats.coverage).toBe(0);
    expect(stats.identity).toBe(0);
    expect(stats.matches).toBe(0);
  });

  it('rejects a read that runs off the columns of the reference', () => {
    expect(() => summarize('ACGT', 'ACGTA')).toThrow();
  });
});
