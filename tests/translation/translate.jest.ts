import { getGeneticCode, STANDARD_GENETIC_CODE, translate } from '../../src/translation';

describe('translate', () => {
  it('translates a simple ORF including the stop codon', () => {
    // ATG AAA TAA -> M K *
    expect(translate('ATGAAATAA')).toBe('MK*');
  });

  it('reads lowercase and RNA (U) input', () => {
    expect(translate('augaaauaa')).toBe('MK*');
  });

  it('ignores a trailing partial codon', () => {
    expect(translate('ATGAA')).toBe('M');
  });

  it('stops at the first stop codon when toStop is set', () => {
    expect(translate('ATGTAAATG', { toStop: true })).toBe('M');
    expect(translate('ATGTAAATG')).toBe('M*M');
  });

  it('marks a codon that names no residue as X', () => {
    expect(translate('ATGNNNAAA')).toBe('MXK');
    expect(translate('ATGNNNAAA', { unknown: '-' })).toBe('M-K');
    expect(translate('A-G---AT?')).toBe('XXX');
    expect(translate('RTG')).toBe('X'); // M or V: no letter stands for that pair
    expect(translate('TAY')).toBe('Y');
    expect(translate('TAN')).toBe('X'); // Y or a stop
  });

  it('reads an ambiguous codon as the residue it names whichever base is meant', () => {
    expect(translate('GTKctnYTAathMGRguk')).toBe('VLLIRV');
    expect(translate('TARTRA')).toBe('**');
    expect(translate('ATGTARATG', { toStop: true })).toBe('M');
  });

  it('writes a pair of residues that has a letter of its own as that letter', () => {
    expect(translate('RAYSARMTT')).toBe('BZJ');
  });

  it('settles an ambiguous codon by the genetic code in use', () => {
    const vertebrateMitochondrial = getGeneticCode(2);
    expect(translate('ATRTGR')).toBe('XX');
    expect(translate('ATRTGR', { geneticCode: vertebrateMitochondrial })).toBe('MW');
  });

  it('covers every codon in the standard code', () => {
    const bases = ['T', 'C', 'A', 'G'];
    for (const a of bases) {
      for (const b of bases) {
        for (const c of bases) {
          const codon = a + b + c;
          expect(translate(codon)).toBe(STANDARD_GENETIC_CODE[codon]);
        }
      }
    }
  });
});
