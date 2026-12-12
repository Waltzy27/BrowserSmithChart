import { describe, it, expect } from 'vitest';
import ref from './fixtures/suite/filtref.json';
import { chebwin, hamming, hann, blackman } from '../src/suite/windows';
import { designAnalog, evalZPK, groupDelay, type FilterFamily, type BandType } from '../src/suite/filters';

const R = ref as unknown as Record<string, number[]> & { cases: Array<{ fam: string; band: string; N: number; w: number[]; re: number[]; im: number[] }> };
describe('windows vs scipy', () => {
  it('chebwin', () => { for (const M of [1, 2, 5, 8, 16, 17]) chebwin(M, 30).forEach((v, i) => expect(v).toBeCloseTo(R['cheb' + M][i], 10)); });
  it('cosine windows', () => {
    hamming(7).forEach((v, i) => expect(v).toBeCloseTo(R.ham7[i], 12));
    hann(7).forEach((v, i) => expect(v).toBeCloseTo(R.hann7[i], 12));
    blackman(7).forEach((v, i) => expect(v).toBeCloseTo(R.bl7[i], 12));
  });
});
describe('analog filters vs scipy freqs', () => {
  it('all families / bands / orders', () => {
    for (const cs of R.cases) {
      const wn = cs.band === 'lowpass' || cs.band === 'highpass' ? 2 * Math.PI * 1e9 : [2 * Math.PI * 1e9, 2 * Math.PI * 1.5e9] as [number, number];
      const f = designAnalog(cs.fam as FilterFamily, cs.band as BandType, cs.N, wn, 0.5, 40);
      cs.w.forEach((w, i) => {
        const hh = evalZPK(f, w), m = Math.hypot(cs.re[i], cs.im[i]);
        const err = Math.hypot(hh.re - cs.re[i], hh.im - cs.im[i]);
        expect(err, `${cs.fam} ${cs.band} N=${cs.N} w=${w}`).toBeLessThan(1e-7 * Math.max(m, 1e-3) + 1e-9);
      });
    }
  });
  it('group delay equals −dφ/dω', () => {
    const f = designAnalog('cheby1', 'bandpass', 5, [2 * Math.PI * 1e9, 2 * Math.PI * 1.5e9], 0.5);
    const w = 2 * Math.PI * 1.2e9, dw = 1e3;
    const ph = (x: number) => { const v = evalZPK(f, x); return Math.atan2(v.im, v.re); };
    let d = ph(w + dw) - ph(w - dw); if (d > Math.PI) d -= 2 * Math.PI; if (d < -Math.PI) d += 2 * Math.PI;
    expect(groupDelay(f, w)).toBeCloseTo(-d / (2 * dw), 13);
  });
});
