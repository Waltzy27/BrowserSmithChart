/** Helpers shared by the suite tab kernels. */
import { c, add, sub, mul, div, abs, arg, type Complex } from '../../math/complex';
import type { Params, Row, RowKind } from '../types';
import { fix } from '../../math/units';

export const num = (p: Params, k: string): number => Number(p[k]);
export const str = (p: Params, k: string): string => String(p[k]);
export const bool = (p: Params, k: string): boolean => p[k] === true;

export type ABCD = [Complex, Complex, Complex, Complex];
export const abcdMul = (x: ABCD, y: ABCD): ABCD => [
  add(mul(x[0], y[0]), mul(x[1], y[2])), add(mul(x[0], y[1]), mul(x[1], y[3])),
  add(mul(x[2], y[0]), mul(x[3], y[2])), add(mul(x[2], y[1]), mul(x[3], y[3])),
];
export const seriesZ = (z: Complex): ABCD => [c(1), z, c(0), c(1)];
export const shuntY = (y: Complex): ABCD => [c(1), c(0), y, c(1)];
/** Lossless line, electrical length θ (rad), characteristic impedance zc. */
export const tline = (zc: number, th: number): ABCD => [c(Math.cos(th)), c(0, zc * Math.sin(th)), c(0, Math.sin(th) / zc), c(Math.cos(th))];

/** ABCD → S (Pozar Table 4.2), equal real reference z0. Returns [S11, S12, S21, S22]. */
export function abcdToS([A, B, C, D]: ABCD, z0: number): [Complex, Complex, Complex, Complex] {
  const Bn = div(B, c(z0)), Cn = mul(C, c(z0));
  const den = add(add(A, Bn), add(Cn, D));
  return [
    div(sub(add(A, Bn), add(Cn, D)), den),
    div(mul(c(2), sub(mul(A, D), mul(B, C))), den),
    div(c(2), den),
    div(add(sub(Bn, A), sub(D, Cn)), den),
  ];
}
/** S → ABCD (Pozar Table 4.2). */
export function sToAbcd([s11, s12, s21, s22]: [Complex, Complex, Complex, Complex], z0: number): ABCD {
  const one = c(1), two21 = mul(c(2), s21), q = mul(s12, s21);
  return [
    div(add(mul(add(one, s11), sub(one, s22)), q), two21),
    mul(c(z0), div(sub(mul(add(one, s11), add(one, s22)), q), two21)),
    div(sub(mul(sub(one, s11), sub(one, s22)), q), mul(two21, c(z0))),
    div(add(mul(sub(one, s11), add(one, s22)), q), two21),
  ];
}

export const dbMag = (z: Complex): number => 20 * Math.log10(Math.max(abs(z), 1e-15));
export const degArg = (z: Complex): number => (arg(z) * 180) / Math.PI;
export const polarDb = (z: Complex, d = 2, ad = 1): string => `${fix(dbMag(z), d)} dB ∠ ${fix(degArg(z), ad)}°`;

export const row = (k: string, v: string, kind?: RowKind): Row => (kind ? [k, v, kind] : [k, v]);
export const MHz = (f: number, d = 2): string => `${fix(f / 1e6, d)} MHz`;

export type M2 = [Complex, Complex, Complex, Complex]; // [a11, a12, a21, a22]
export const m2inv = ([a, b, cc, d]: M2): M2 => { const det = sub(mul(a, d), mul(b, cc)); return [div(d, det), div(mul(c(-1), b), det), div(mul(c(-1), cc), det), div(a, det)]; };
export const m2mul = ([a, b, cc, d]: M2, [e, f, g, h]: M2): M2 => [add(mul(a, e), mul(b, g)), add(mul(a, f), mul(b, h)), add(mul(cc, e), mul(d, g)), add(mul(cc, f), mul(d, h))];
/** Z (2×2) → S, equal real reference z0: S = (Z − z0 I)(Z + z0 I)⁻¹. Returned as [S11, S12, S21, S22]. */
export const zToS2 = (Z: M2, z0: number): M2 => m2mul([sub(Z[0], c(z0)), Z[1], Z[2], sub(Z[3], c(z0))], m2inv([add(Z[0], c(z0)), Z[1], Z[2], add(Z[3], c(z0))]));
export const gammaToZ = (g: Complex, z0: number): Complex | null => { const d = sub(c(1), g); return abs(d) < 1e-12 ? null : mul(c(z0), div(add(c(1), g), d)); };
export const zToGamma = (z: Complex, z0: number): Complex => div(sub(z, c(z0)), add(z, c(z0)));

/** Points of a circle (centre, radius) clipped to |Γ| ≤ 1.02, with NaN breaks outside. */
export function circlePts(cx: number, cy: number, r: number, clip = true, n = 361): { x: number[]; y: number[] } {
  const x: number[] = [], y: number[] = [];
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i) / (n - 1), px = cx + r * Math.cos(a), py = cy + r * Math.sin(a);
    const ok = !clip || px * px + py * py <= 1.04;
    x.push(ok ? px : NaN); y.push(ok ? py : NaN);
  }
  return { x, y };
}
