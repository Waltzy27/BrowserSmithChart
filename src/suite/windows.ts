/** Symmetric tapering windows (scipy.signal.windows conventions, sym=True). */
import { fft } from './num';

const cosWin = (M: number, a: readonly number[]): number[] => {
  if (M <= 1) return M === 1 ? [1] : [];
  return Array.from({ length: M }, (_, n) => {
    const x = (2 * Math.PI * n) / (M - 1);
    return a.reduce((s, ak, k) => s + (k % 2 ? -1 : 1) * ak * Math.cos(k * x), 0);
  });
};
export const hamming = (M: number): number[] => cosWin(M, [0.54, 0.46]);
export const hann = (M: number): number[] => cosWin(M, [0.5, 0.5]);
export const blackman = (M: number): number[] => cosWin(M, [0.42, 0.5, 0.08]);

/** Dolph–Chebyshev window with sidelobes `at` dB below the main lobe (port of scipy.signal.windows.chebwin). */
export function chebwin(M: number, at: number): number[] {
  if (M <= 1) return M === 1 ? [1] : [];
  const order = M - 1;
  const beta = Math.cosh(Math.acosh(10 ** (Math.abs(at) / 20)) / order);
  const p = Array.from({ length: M }, (_, k) => {
    const x = beta * Math.cos((Math.PI * k) / M);
    if (x > 1) return Math.cosh(order * Math.acosh(x));
    if (x < -1) return (2 * (M % 2) - 1) * Math.cosh(order * Math.acosh(-x));
    return Math.cos(order * Math.acos(x));
  });
  let w: number[];
  if (M % 2) {
    const F = fft(p, p.map(() => 0)).re;
    const n = (M + 1) / 2;
    const half = F.slice(0, n);
    w = [...half.slice(1).reverse(), ...half];
  } else {
    const re = p.map((v, k) => v * Math.cos((Math.PI / M) * k)), im = p.map((v, k) => v * Math.sin((Math.PI / M) * k));
    const F = fft(re, im).re;
    const n = M / 2 + 1;
    w = [...F.slice(1, n).reverse(), ...F.slice(1, n)];
  }
  const mx = Math.max(...w);
  return w.map((v) => v / mx);
}
