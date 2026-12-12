/**
 * Numerical helpers for the RF suite tabs (no DOM). These replace the numpy /
 * scipy routines used by the original Python suite; each one is checked against
 * scipy in tests/suite-num.test.ts.
 */
import { type Complex, c, add, sub, mul, div, abs } from '../math/complex';
import { brent } from '../tl/synth';

export const C0 = 299_792_458;
export const KB = 1.380649e-23;
export const T0 = 290;
export const EPS0 = 8.8541878128e-12;
export const MU0 = 4e-7 * Math.PI;

export const linspace = (a: number, b: number, n: number): number[] =>
  n <= 1 ? [a] : Array.from({ length: n }, (_, i) => a + ((b - a) * i) / (n - 1));
export const geomspace = (a: number, b: number, n: number): number[] =>
  linspace(Math.log(a), Math.log(b), n).map(Math.exp);
export const logspace = (a: number, b: number, n: number): number[] => linspace(a, b, n).map((x) => 10 ** x);
export const clamp = (x: number, lo: number, hi: number): number => Math.min(hi, Math.max(lo, x));
export const db10 = (x: number, floor = 1e-30): number => 10 * Math.log10(Math.max(x, floor));
export const db20 = (x: number, floor = 1e-30): number => 20 * Math.log10(Math.max(x, floor));
export const dbmToW = (dbm: number): number => 10 ** ((dbm - 30) / 10);
export const wToDbm = (w: number): number => 10 * Math.log10(w) + 30;
export const deg = (r: number): number => (r * 180) / Math.PI;
export const rad = (d: number): number => (d * Math.PI) / 180;

/** Index of the sample nearest to x (numpy argmin(|a − x|): first on ties). */
export function nearestIndex(a: readonly number[], x: number): number {
  let best = 0;
  for (let i = 1; i < a.length; i++) if (Math.abs(a[i] - x) < Math.abs(a[best] - x)) best = i;
  return best;
}
export function argmax(a: readonly number[]): number {
  let b = 0;
  for (let i = 1; i < a.length; i++) if (a[i] > a[b]) b = i;
  return b;
}
export const minOf = (a: readonly number[]): number => a.reduce((m, v) => (v < m ? v : m), Infinity);
export const maxOf = (a: readonly number[]): number => a.reduce((m, v) => (v > m ? v : m), -Infinity);
export const sum = (a: readonly number[]): number => a.reduce((s, v) => s + v, 0);
export const mean = (a: readonly number[]): number => sum(a) / a.length;

/** Trapezoidal integral ∫y dx (numpy.trapezoid). */
export function trapz(y: readonly number[], x: readonly number[]): number {
  let s = 0;
  for (let i = 1; i < y.length; i++) s += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1]);
  return s;
}

/** numpy.interp for increasing xp (clamped at the ends). */
export function interp(x: number, xp: readonly number[], fp: readonly number[]): number {
  const n = xp.length;
  if (x <= xp[0]) return fp[0];
  if (x >= xp[n - 1]) return fp[n - 1];
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xp[m] <= x) lo = m; else hi = m; }
  const t = (x - xp[lo]) / (xp[hi] - xp[lo]);
  return fp[lo] + t * (fp[hi] - fp[lo]);
}

/** Least-squares straight line: returns [slope, intercept] (numpy.polyfit(x, y, 1)). */
export function polyfit1(x: readonly number[], y: readonly number[]): [number, number] {
  const n = x.length, mx = mean(x), my = mean(y);
  let sxy = 0, sxx = 0;
  for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; }
  const m = sxy / sxx;
  return [m, my - m * mx];
}

/** Root of f in [a, b] (scipy.optimize.brentq). Throws when the bracket has no sign change. */
export function brentq(f: (x: number) => number, a: number, b: number, xtol = 2e-12): number {
  const r = brent(f, a, b, xtol, 200);
  if (r === null) throw new Error('brentq: f(a) and f(b) must have different signs');
  return r;
}

/* ---------------- special functions ---------------- */

/** Complementary error function, |relative error| < 1e-14 (series below 2.5, Lentz continued fraction above). */
export function erfc(x: number): number {
  if (!Number.isFinite(x)) return x > 0 ? 0 : 2;
  if (x < 0) return 2 - erfc(-x);
  if (x < 2.5) {
    // erf(x) = 2/√π · e^{−x²} Σ (2x²)^n x / (1·3·…·(2n+1))
    let term = x, s = x;
    for (let n = 1; n < 200; n++) { term *= (2 * x * x) / (2 * n + 1); s += term; if (term < 1e-17 * s) break; }
    return 1 - (2 / Math.sqrt(Math.PI)) * Math.exp(-x * x) * s;
  }
  // erfc(x) = e^{−x²}/√π · 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + …)))) — modified Lentz
  const tiny = 1e-300;
  let f = x, C = x, D = 0;
  for (let n = 1; n < 500; n++) {
    const an = n / 2;
    D = x + an * D; D = D === 0 ? tiny : D; D = 1 / D;
    C = x + an / C; C = C === 0 ? tiny : C;
    const delta = C * D;
    f *= delta;
    if (Math.abs(delta - 1) < 1e-16) break;
  }
  return Math.exp(-x * x) / (Math.sqrt(Math.PI) * f);
}
export const erf = (x: number): number => 1 - erfc(x);
/** Gaussian tail Q(x) = ½ erfc(x/√2). */
export const qfunc = (x: number): number => 0.5 * erfc(x / Math.SQRT2);

/** Fresnel integrals S(x), C(x) with the π t²/2 kernel (scipy.special.fresnel); Numerical Recipes §6.9 method. */
export function fresnel(x: number): { S: number; C: number } {
  const ax = Math.abs(x);
  const EPS = 1e-16, FPMIN = 1e-300, XMIN = 1.5;
  let S: number, Cc: number;
  if (ax < Math.sqrt(FPMIN)) { S = 0; Cc = ax; }
  else if (ax <= XMIN) {
    let sum = 0, sums = 0, sumc = ax, sign = 1, fact = (Math.PI / 2) * ax * ax, odd = true, term = ax;
    for (let k = 1; k < 200; k++) {
      term *= fact / k;
      const t = term / (2 * k + 1);
      sum += sign * t;
      const test = Math.abs(sum) * EPS;
      if (odd) { sign = -sign; sums = sum; sum = sumc; } else { sumc = sum; sum = sums; }
      odd = !odd;
      if (t < test) break;
    }
    S = sums; Cc = sumc;
  } else {
    const pix2 = Math.PI * ax * ax;
    let b = c(1, -pix2), cc = c(1 / FPMIN, 0), d = div(c(1, 0), b), hh = d, n = -1;
    for (let k = 2; k < 400; k++) {
      n += 2;
      const a = -n * (n + 1);
      b = add(b, c(4, 0));
      d = div(c(1, 0), add(mul(c(a, 0), d), b));
      cc = add(b, div(c(a, 0), cc));
      const del = mul(cc, d);
      hh = mul(hh, del);
      if (Math.abs(del.re - 1) + Math.abs(del.im) < EPS) break;
    }
    hh = mul(c(ax, -ax), hh);
    const cs = mul(c(0.5, 0.5), sub(c(1, 0), mul(c(Math.cos(0.5 * pix2), Math.sin(0.5 * pix2)), hh)));
    Cc = cs.re; S = cs.im;
  }
  return x < 0 ? { S: -S, C: -Cc } : { S, C: Cc };
}

function agm(a: number, b: number): number {
  for (let i = 0; i < 60 && Math.abs(a - b) > 1e-16 * a; i++) { const an = 0.5 * (a + b); b = Math.sqrt(a * b); a = an; }
  return a;
}
/** Complete elliptic integral of the first kind K(m), parameter m = k² (scipy.special.ellipk). */
export const ellipk = (m: number): number => (m >= 1 ? Infinity : Math.PI / (2 * agm(1, Math.sqrt(1 - m))));
/** K(1 − p), accurate for small p (scipy.special.ellipkm1). */
export const ellipkm1 = (p: number): number => (p <= 0 ? Infinity : Math.PI / (2 * agm(1, Math.sqrt(p))));

/* ---------------- complex helpers ---------------- */

export const cpoly = (coef: readonly Complex[], z: Complex): Complex => {
  // coef[0] is the highest power (numpy convention)
  let r = c(0, 0);
  for (const a of coef) r = add(mul(r, z), a);
  return r;
};

/** All roots of a polynomial with complex coefficients, highest power first (numpy.roots), Aberth–Ehrlich iteration. */
export function roots(coefIn: readonly Complex[]): Complex[] {
  let coef = [...coefIn];
  while (coef.length && abs(coef[0]) === 0) coef = coef.slice(1);
  const out: Complex[] = [];
  while (coef.length > 1 && abs(coef[coef.length - 1]) === 0) { out.push(c(0, 0)); coef = coef.slice(0, -1); }
  const n = coef.length - 1;
  if (n < 1) return out;
  const lead = coef[0];
  const a = coef.map((x) => div(x, lead));
  const dcoef = a.slice(0, -1).map((x, i) => mul(x, c(n - i, 0)));
  // Initial guesses on a circle bounded by the Cauchy radius
  const R = 1 + Math.max(...a.slice(1).map(abs));
  let z = Array.from({ length: n }, (_, k) => c(R * 0.5 * Math.cos((2 * Math.PI * k) / n + 0.4), R * 0.5 * Math.sin((2 * Math.PI * k) / n + 0.4)));
  for (let it = 0; it < 500; it++) {
    let maxStep = 0;
    const nz = z.map((zi, i) => {
      const p = cpoly(a, zi), dp = cpoly(dcoef, zi);
      if (abs(p) === 0) return zi;
      const ratio = div(p, dp);
      let s = c(0, 0);
      for (let j = 0; j < n; j++) if (j !== i) s = add(s, div(c(1, 0), sub(zi, z[j])));
      const w = div(ratio, sub(c(1, 0), mul(ratio, s)));
      maxStep = Math.max(maxStep, abs(w) / Math.max(1, abs(zi)));
      return sub(zi, w);
    });
    z = nz;
    if (maxStep < 1e-15) break;
  }
  return [...out, ...z];
}

/** Solve A x = B for complex square A (n×n) and B (n×m) by Gaussian elimination with partial pivoting. */
export function csolve(A: Complex[][], B: Complex[][]): Complex[][] {
  const n = A.length, m = B[0].length;
  const M = A.map((row, i) => [...row, ...B[i]]);
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (abs(M[i][k]) > abs(M[p][k])) p = i;
    if (abs(M[p][k]) === 0) throw new Error('Singular matrix');
    [M[k], M[p]] = [M[p], M[k]];
    for (let i = k + 1; i < n; i++) {
      const f = div(M[i][k], M[k][k]);
      if (f.re === 0 && f.im === 0) continue;
      for (let j = k; j < n + m; j++) M[i][j] = sub(M[i][j], mul(f, M[k][j]));
    }
  }
  const X: Complex[][] = Array.from({ length: n }, () => Array<Complex>(m).fill(c(0, 0)));
  for (let j = 0; j < m; j++) {
    for (let i = n - 1; i >= 0; i--) {
      let s = M[i][n + j];
      for (let k = i + 1; k < n; k++) s = sub(s, mul(M[i][k], X[k][j]));
      X[i][j] = div(s, M[i][i]);
    }
  }
  return X;
}
export function cmatmul(A: Complex[][], B: Complex[][]): Complex[][] {
  return A.map((row) => B[0].map((_, j) => row.reduce((s, a, k) => add(s, mul(a, B[k][j])), c(0, 0))));
}
export const ceye = (n: number, k = 1): Complex[][] =>
  Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => c(i === j ? k : 0, 0)));

/* ---------------- FFT ---------------- */

/** Forward DFT (numpy.fft.fft convention, e^{−j2πkn/N}); radix-2 when N is a power of two, otherwise direct. */
export function fft(re: readonly number[], im: readonly number[]): { re: number[]; im: number[] } {
  const N = re.length;
  if ((N & (N - 1)) !== 0) {
    const R = new Array<number>(N).fill(0), I = new Array<number>(N).fill(0);
    for (let k = 0; k < N; k++) {
      let sr = 0, si = 0;
      for (let n = 0; n < N; n++) {
        const a = (-2 * Math.PI * ((k * n) % N)) / N, cs = Math.cos(a), sn = Math.sin(a);
        sr += re[n] * cs - im[n] * sn; si += re[n] * sn + im[n] * cs;
      }
      R[k] = sr; I[k] = si;
    }
    return { re: R, im: I };
  }
  const R = [...re], I = [...im];
  for (let i = 1, j = 0; i < N; i++) {
    let bit = N >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { [R[i], R[j]] = [R[j], R[i]]; [I[i], I[j]] = [I[j], I[i]]; }
  }
  for (let len = 2; len <= N; len <<= 1) {
    const ang = (-2 * Math.PI) / len, wr = Math.cos(ang), wi = Math.sin(ang);
    for (let i = 0; i < N; i += len) {
      let cr = 1, ci = 0;
      for (let k = 0; k < len / 2; k++) {
        const ar = R[i + k], ai = I[i + k];
        const br = R[i + k + len / 2] * cr - I[i + k + len / 2] * ci;
        const bi = R[i + k + len / 2] * ci + I[i + k + len / 2] * cr;
        R[i + k] = ar + br; I[i + k] = ai + bi;
        R[i + k + len / 2] = ar - br; I[i + k + len / 2] = ai - bi;
        const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
      }
    }
  }
  return { re: R, im: I };
}

/* ---------------- random numbers (seeded, reproducible) ---------------- */

/** Mulberry32 uniform generator in [0, 1). The Python suite used numpy's generator, so samples differ but statistics match. */
export function rng(seed: number): { uniform: () => number; normal: () => number } {
  let a = seed >>> 0;
  const uniform = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  let spare: number | null = null;
  const normal = () => {
    if (spare !== null) { const s = spare; spare = null; return s; }
    let u = 0;
    while (u <= 1e-300) u = uniform();
    const v = uniform(), r = Math.sqrt(-2 * Math.log(u));
    spare = r * Math.sin(2 * Math.PI * v);
    return r * Math.cos(2 * Math.PI * v);
  };
  return { uniform, normal };
}
