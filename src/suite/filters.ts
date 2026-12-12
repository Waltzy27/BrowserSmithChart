/**
 * Analog filter design in zero–pole–gain form, following scipy.signal
 * (buttap, cheb1ap, cheb2ap, besselap norm='mag', lp2lp/hp/bp/bs_zpk).
 * Responses are evaluated directly from the zpk factors, which avoids the
 * ill-conditioned polynomial (b, a) form at high order.
 */
import { c, add, sub, mul, div, sqrt, scale, neg, abs, type Complex } from '../math/complex';
import { roots, brentq } from './num';

export interface ZPK { z: Complex[]; p: Complex[]; k: number }
export type FilterFamily = 'butter' | 'cheby1' | 'cheby2' | 'bessel';
export type BandType = 'lowpass' | 'highpass' | 'bandpass' | 'bandstop';

const prodNeg = (a: Complex[]): Complex => a.reduce((s, x) => mul(s, neg(x)), c(1, 0));
const range = (a: number, b: number, step: number): number[] => { const o: number[] = []; for (let v = a; step > 0 ? v < b : v > b; v += step) o.push(v); return o; };

export function buttap(N: number): ZPK {
  const p = range(-N + 1, N, 2).map((m) => { const t = (Math.PI * m) / (2 * N); return c(-Math.cos(t), -Math.sin(t)); });
  return { z: [], p, k: 1 };
}

export function cheb1ap(N: number, rp: number): ZPK {
  const eps = Math.sqrt(10 ** (0.1 * rp) - 1), mu = Math.asinh(1 / eps) / N;
  // p = −sinh(mu + jθ) = −(sinh mu cos θ + j cosh mu sin θ)
  const p = range(-N + 1, N, 2).map((m) => { const t = (Math.PI * m) / (2 * N); return c(-Math.sinh(mu) * Math.cos(t), -Math.cosh(mu) * Math.sin(t)); });
  let k = prodNeg(p).re;
  if (N % 2 === 0) k /= Math.sqrt(1 + eps * eps);
  return { z: [], p, k };
}

export function cheb2ap(N: number, rs: number): ZPK {
  const de = 1 / Math.sqrt(10 ** (0.1 * rs) - 1), mu = Math.asinh(1 / de) / N;
  const m = N % 2 ? [...range(-N + 1, 0, 2), ...range(2, N, 2)] : range(-N + 1, N, 2);
  // z = −conj(j / sin(mπ/2N)) = j / sin(mπ/2N)
  const z = m.map((mi) => c(0, 1 / Math.sin((mi * Math.PI) / (2 * N))));
  const p = range(-N + 1, N, 2).map((mi) => {
    const t = (Math.PI * mi) / (2 * N), q = c(-Math.cos(t) * Math.sinh(mu), -Math.sin(t) * Math.cosh(mu));
    return div(c(1, 0), q);
  });
  const k = div(prodNeg(p), prodNeg(z)).re;
  return { z, p, k };
}

/** Bessel–Thomson prototype normalised so |H(j1)| = 1/√2 (scipy norm='mag'). */
export function besselap(N: number): ZPK {
  if (N === 0) return { z: [], p: [], k: 1 };
  const fact = (n: number) => { let r = 1; for (let i = 2; i <= n; i++) r *= i; return r; };
  // reverse Bessel polynomial θ_N(s) = Σ a_k s^k, a_k = (2N−k)! / (2^{N−k} k! (N−k)!)
  const a = Array.from({ length: N + 1 }, (_, k) => fact(2 * N - k) / (2 ** (N - k) * fact(k) * fact(N - k)));
  const r = a[0] ** (1 / N); // balance coefficients (phase-normalised variable u = s / r)
  const coef = Array.from({ length: N + 1 }, (_, i) => { const k = N - i; return c(a[k] * r ** (k - N), 0); });
  let p = roots(coef).map((u) => scale(u, r));
  const k0 = prodNeg(p).re;
  const mag2 = (w: number) => { const hh = evalZPK({ z: [], p, k: k0 }, w); return hh.re * hh.re + hh.im * hh.im; };
  const wc = Math.exp(brentq((lw) => mag2(Math.exp(lw)) - 0.5, Math.log(1e-3), Math.log(1e3)));
  p = p.map((x) => scale(x, 1 / wc));
  return { z: [], p, k: prodNeg(p).re };
}

export function lp2lp(f: ZPK, wo: number): ZPK {
  const deg = f.p.length - f.z.length;
  return { z: f.z.map((x) => scale(x, wo)), p: f.p.map((x) => scale(x, wo)), k: f.k * wo ** deg };
}
export function lp2hp(f: ZPK, wo: number): ZPK {
  const deg = f.p.length - f.z.length;
  const z = [...f.z.map((x) => div(c(wo, 0), x)), ...Array.from({ length: deg }, () => c(0, 0))];
  return { z, p: f.p.map((x) => div(c(wo, 0), x)), k: f.k * div(prodNeg(f.z), prodNeg(f.p)).re };
}
const bpSplit = (x: Complex, wo: number): [Complex, Complex] => { const d = sqrt(sub(mul(x, x), c(wo * wo, 0))); return [add(x, d), sub(x, d)]; };
export function lp2bp(f: ZPK, wo: number, bw: number): ZPK {
  const deg = f.p.length - f.z.length;
  const zl = f.z.map((x) => scale(x, bw / 2)), pl = f.p.map((x) => scale(x, bw / 2));
  const z = [...zl.map((x) => bpSplit(x, wo)[0]), ...zl.map((x) => bpSplit(x, wo)[1]), ...Array.from({ length: deg }, () => c(0, 0))];
  const p = [...pl.map((x) => bpSplit(x, wo)[0]), ...pl.map((x) => bpSplit(x, wo)[1])];
  return { z, p, k: f.k * bw ** deg };
}
export function lp2bs(f: ZPK, wo: number, bw: number): ZPK {
  const deg = f.p.length - f.z.length;
  const zh = f.z.map((x) => div(c(bw / 2, 0), x)), ph = f.p.map((x) => div(c(bw / 2, 0), x));
  const z = [...zh.map((x) => bpSplit(x, wo)[0]), ...zh.map((x) => bpSplit(x, wo)[1]),
    ...Array.from({ length: deg }, () => c(0, wo)), ...Array.from({ length: deg }, () => c(0, -wo))];
  const p = [...ph.map((x) => bpSplit(x, wo)[0]), ...ph.map((x) => bpSplit(x, wo)[1])];
  return { z, p, k: f.k * div(prodNeg(f.z), prodNeg(f.p)).re };
}

/** Design an analog filter (angular edge frequencies in rad/s), like scipy's iirfilter(analog=True, output='zpk'). */
export function designAnalog(family: FilterFamily, band: BandType, N: number, wn: number | [number, number], rp = 1, rs = 40): ZPK {
  const proto = family === 'butter' ? buttap(N) : family === 'cheby1' ? cheb1ap(N, rp) : family === 'cheby2' ? cheb2ap(N, rs) : besselap(N);
  if (band === 'lowpass') return lp2lp(proto, wn as number);
  if (band === 'highpass') return lp2hp(proto, wn as number);
  const [w1, w2] = wn as [number, number];
  const wo = Math.sqrt(w1 * w2), bw = w2 - w1;
  return band === 'bandpass' ? lp2bp(proto, wo, bw) : lp2bs(proto, wo, bw);
}

/** H(jω) evaluated factor-by-factor in log form (no overflow at high order). */
export function evalZPK(f: ZPK, w: number): Complex {
  const s = c(0, w);
  let lm = Math.log(Math.abs(f.k)), ph = f.k < 0 ? Math.PI : 0;
  for (const z of f.z) { const d = sub(s, z), m = abs(d); if (m === 0) return c(0, 0); lm += Math.log(m); ph += Math.atan2(d.im, d.re); }
  for (const p of f.p) { const d = sub(s, p); lm -= Math.log(abs(d)); ph -= Math.atan2(d.im, d.re); }
  const m = Math.exp(lm);
  return c(m * Math.cos(ph), m * Math.sin(ph));
}

/** Analytic group delay τ(ω) = −dφ/dω = Σ_z Re z/|jω−z|² − Σ_p Re p/|jω−p|² (seconds). Transmission zeros on the jω axis contribute 0. */
export function groupDelay(f: ZPK, w: number): number {
  let t = 0;
  for (const z of f.z) { const d2 = z.re * z.re + (w - z.im) ** 2; if (d2 > 0) t += z.re / d2; }
  for (const p of f.p) { const d2 = p.re * p.re + (w - p.im) ** 2; t -= p.re / d2; }
  return t;
}
