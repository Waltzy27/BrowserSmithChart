import { describe, it, expect } from 'vitest';
import ref from './fixtures/suite/numref.json';
import { erfc, fresnel, ellipk, ellipkm1, roots, fft, brentq, rng, mean, trapz, interp } from '../src/suite/num';
import { c } from '../src/math/complex';

const rel = (a: number, b: number) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);

describe('suite numerical library vs scipy', () => {
  it('erfc', () => { for (const [x, v] of ref.erfc) expect(rel(erfc(x), v)).toBeLessThan(1e-9); });
  it('fresnel', () => {
    for (const [x, S, C] of ref.fresnel) { const r = fresnel(x); expect(Math.abs(r.S - S)).toBeLessThan(1e-9); expect(Math.abs(r.C - C)).toBeLessThan(1e-9); }
  });
  it('ellipk / ellipkm1', () => {
    for (const [m, v] of ref.ellipk) expect(rel(ellipk(m), v)).toBeLessThan(1e-12);
    for (const [p, v] of ref.ellipkm1) expect(rel(ellipkm1(p), v)).toBeLessThan(1e-12);
  });
  it('polynomial roots', () => {
    const r = roots([1, -3, 5, -7, 2].map((v) => c(v, 0)));
    for (const [re, im] of ref.roots) expect(Math.min(...r.map((z) => Math.hypot(z.re - re, z.im - im)))).toBeLessThan(1e-9);
  });
  it('fft (radix-2 and direct)', () => {
    const x = Array.from({ length: 8 }, (_, i) => i ** 1.3);
    const F = fft(x, x.map(() => 0));
    ref.fft.forEach(([re, im], k) => { expect(F.re[k]).toBeCloseTo(re, 9); expect(F.im[k]).toBeCloseTo(im, 9); });
    const x6 = [0, 1, 2, 3, 4, 5], F6 = fft(x6, x6.map(() => 0));
    ref.fft6.forEach(([re, im], k) => { expect(F6.re[k]).toBeCloseTo(re, 9); expect(F6.im[k]).toBeCloseTo(im, 9); });
  });
  it('brentq, trapz, interp, rng', () => {
    expect(brentq((x) => x * x - 2, 0, 2)).toBeCloseTo(Math.SQRT2, 11);
    expect(trapz([0, 1, 4], [0, 1, 2])).toBeCloseTo(3, 12);
    expect(interp(1.5, [1, 2], [10, 20])).toBeCloseTo(15, 12);
    const g = rng(1); const s = Array.from({ length: 20000 }, () => g.normal());
    expect(Math.abs(mean(s))).toBeLessThan(0.03);
    expect(Math.abs(mean(s.map((v) => v * v)) - 1)).toBeLessThan(0.04);
  });
});
