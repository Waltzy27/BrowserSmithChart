/** Tab: analog filter synthesis (Butterworth / Chebyshev I, II / Bessel) and complex-load L-match (port of Python Tab 6). */
import { c, add, div, sub, abs, inv, type Complex } from '../../math/complex';
import { fix } from '../../math/units';
import { linspace } from '../num';
import { designAnalog, evalZPK, groupDelay, type BandType, type FilterFamily } from '../filters';
import type { TabDef, Row } from '../types';
import { num, str, row } from './common';

/** L-match solutions for source Rs and load RL + jXL: [Xseries, Bshunt, shuntAtLoad]. Pozar §5.1. */
export function lMatchSolutions(rs: number, rl: number, xl: number): Array<[number, number, boolean]> {
  if (!(rs > 0 && rl > 0)) throw new Error('L-match requires positive resistances.');
  if (Math.abs(rs - rl) <= 1e-12 * Math.abs(rl)) return [[-xl, 0, true]];
  const out: Array<[number, number, boolean]> = [];
  if (rl > rs) {
    const root = Math.sqrt((rl / rs) * (rl * rl + xl * xl - rs * rl));
    for (const sg of [1, -1]) {
      const b = (xl + sg * root) / (rl * rl + xl * xl);
      const yp = add(inv(c(rl, xl)), c(0, b));
      out.push([-inv(yp).im, b, true]);
    }
  } else {
    const root = Math.sqrt(rl * (rs - rl));
    for (const sg of [1, -1]) out.push([sg * root - xl, (sg * Math.sqrt((rs - rl) / rl)) / rs, false]);
  }
  return out;
}

export function lMatchZin(x: number, b: number, shuntLoad: boolean, rl: number, xl: number): Complex {
  return shuntLoad ? add(c(0, x), inv(add(inv(c(rl, xl)), c(0, b)))) : inv(add(inv(c(rl, xl + x)), c(0, b)));
}

const FAM: Array<[FilterFamily, string]> = [['butter', 'Butterworth'], ['cheby1', 'Chebyshev type I'], ['cheby2', 'Chebyshev type II'], ['bessel', 'Bessel']];

export const filtersTab: TabDef = {
  id: 'filters', label: 'Filters', title: 'Filter synthesis & L-network matching',
  intro: 'Analog prototype responses designed in pole–zero form (the same algorithms as scipy.signal) with analytic group delay, plus a two-solution L-match to a complex load at the app-wide f0.',
  groups: [
    { title: 'Filter', fields: [
      { kind: 'select', key: 'fam', label: 'Response', def: 'butter', options: FAM },
      { kind: 'select', key: 'band', label: 'Band type', def: 'lowpass', options: [['lowpass', 'Low-pass'], ['highpass', 'High-pass'], ['bandpass', 'Band-pass'], ['bandstop', 'Band-stop']] },
      { kind: 'num', key: 'N', label: 'Order N', def: 5, int: true, min: 1, max: 15 },
      { kind: 'num', key: 'fc1', label: 'Edge frequency 1', unit: 'Hz', def: 1e9, eng: true, min: 1 },
      { kind: 'num', key: 'fc2', label: 'Edge frequency 2 (BP/BS)', unit: 'Hz', def: 1.5e9, eng: true, min: 1, showIf: (p) => p.band === 'bandpass' || p.band === 'bandstop' },
      { kind: 'num', key: 'rip', label: 'Passband ripple', unit: 'dB', def: 0.5, min: 0.001, showIf: (p) => p.fam === 'cheby1' },
      { kind: 'num', key: 'att', label: 'Stopband attenuation', unit: 'dB', def: 40, min: 1, showIf: (p) => p.fam === 'cheby2' },
    ], note: 'Edges: Butterworth and Bessel −3 dB; Chebyshev I ripple edge; Chebyshev II stopband edge.' },
    { title: 'L-network match', fields: [
      { kind: 'num', key: 'rs', label: 'Source Rs', unit: 'Ω', def: 50, min: 1e-3 },
      { kind: 'num', key: 'rl', label: 'Load RL', unit: 'Ω', def: 200, min: 1e-3 },
      { kind: 'num', key: 'xl', label: 'Load XL', unit: 'Ω', def: -35 },
      { kind: 'num', key: 'f0', label: 'Match frequency f0', unit: 'Hz', def: 1e9, eng: true, shared: 'f0', min: 1 },
    ] },
  ],
  compute(p, ctx) {
    const fam = str(p, 'fam') as FilterFamily, band = str(p, 'band') as BandType, N = Math.round(num(p, 'N'));
    const fc1 = num(p, 'fc1'), two = band === 'bandpass' || band === 'bandstop';
    const warnings: string[] = [];
    let fc2 = num(p, 'fc2');
    if (two && fc2 < fc1 + 10e6) { fc2 = fc1 + 10e6; warnings.push(`Edge 2 must exceed edge 1 by at least 10 MHz; using ${fix(fc2 / 1e6, 1)} MHz.`); }
    const wn: number | [number, number] = two ? [2 * Math.PI * fc1, 2 * Math.PI * fc2] : 2 * Math.PI * fc1;
    const z = designAnalog(fam, band, N, wn, num(p, 'rip'), num(p, 'att'));
    const fmax = (two ? fc2 : fc1) * 2.5;
    const fs = linspace(Math.max(1e6, fmax * 0.01), fmax, 600);
    const s21: number[] = [], s11: number[] = [], gd: number[] = [];
    for (const f of fs) {
      const hh = evalZPK(z, 2 * Math.PI * f), m2 = Math.min(hh.re * hh.re + hh.im * hh.im, 1);
      s21.push(10 * Math.log10(Math.max(m2, 1e-12))); s11.push(10 * Math.log10(Math.max(1 - m2, 1e-12)));
      gd.push(groupDelay(z, 2 * Math.PI * f) * 1e9);
    }
    const at = (f: number) => 20 * Math.log10(Math.max(abs(evalZPK(z, 2 * Math.PI * f)), 1e-15));
    const frows: Row[] = [
      row('Poles / zeros', `${z.p.length} / ${z.z.length}`),
      row(`|S21| at edge 1 (${fix(fc1 / 1e6, 1)} MHz)`, `${fix(at(fc1), 3)} dB`),
      ...(two ? [row(`|S21| at edge 2 (${fix(fc2 / 1e6, 1)} MHz)`, `${fix(at(fc2), 3)} dB`)] : []),
      row(two ? '|S21| at √(f1·f2)' : band === 'lowpass' ? '|S21| at 2·fc' : '|S21| at fc/2', `${fix(at(two ? Math.sqrt(fc1 * fc2) : band === 'lowpass' ? 2 * fc1 : fc1 / 2), 2)} dB`),
      row('Peak group delay in plot', `${fix(Math.max(...gd), 3)} ns`),
    ];
    const rs = num(p, 'rs'), rl = num(p, 'rl'), xl = num(p, 'xl'), w = 2 * Math.PI * ctx.f0;
    const mrows: Row[] = [];
    lMatchSolutions(rs, rl, xl).forEach(([x, b, sl], i) => {
      const zin = lMatchZin(x, b, sl, rl, xl), gm = abs(div(sub(zin, c(rs)), add(zin, c(rs))));
      const se = Math.abs(x) < 1e-10 ? 'none' : x > 0 ? `L = ${fix((x / w) * 1e9, 4)} nH` : `C = ${fix((-1 / (w * x)) * 1e12, 4)} pF`;
      const sh = Math.abs(b) < 1e-14 ? 'none' : b > 0 ? `C = ${fix((b / w) * 1e12, 4)} pF` : `L = ${fix((-1 / (w * b)) * 1e9, 4)} nH`;
      mrows.push(row(`Solution ${i + 1} (shunt at ${sl ? 'load' : 'source'})`, `series ${se}; shunt ${sh}`, 'strong'));
      mrows.push(row(`  X, B, |Γ| check`, `${fix(x, 4)} Ω, ${fix(b * 1000, 4)} mS, ${gm.toExponential(1)}`));
    });
    const fM = fs.map((f) => f / 1e6);
    return {
      sections: [{ title: `${FAM.find((f) => f[0] === fam)![1]} ${band}, N = ${N}`, rows: frows }, { title: `L-match ${fix(rs, 2)} Ω → ${fix(rl, 2)} ${xl < 0 ? '−' : '+'} j${fix(Math.abs(xl), 2)} Ω @ ${fix(ctx.f0 / 1e6, 3)} MHz`, rows: mrows }],
      notes: ['|S11| is inferred from |S21| for an ideal lossless realisation (|S11|² = 1 − |S21|²). Group delay is evaluated analytically from the poles and zeros.'],
      warnings,
      plots: [
        { id: 'flt-mag', title: 'Transmission |S21| and reflection |S11|', xLabel: 'Frequency (MHz)', yLabel: 'dB', series: [
          { name: '|S21|', x: fM, y: s21, color: 'green' }, { name: '|S11|', x: fM, y: s11, color: 'danger' }],
          vlines: (two ? [fc1, fc2] : [fc1]).map((v) => ({ v: v / 1e6, color: 'text-muted' })) },
        { id: 'flt-gd', title: 'Group delay', xLabel: 'Frequency (MHz)', yLabel: 'ns', series: [{ name: 'Group delay', x: fM, y: gd, color: 'warn' }] },
      ],
    };
  },
};
