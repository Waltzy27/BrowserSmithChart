/**
 * Tab: distributed matching and couplers (port of Python Tab 16). Pozar §5.2 single-stub (5.9)–(5.12),
 * §5.5–5.7 multisection transformers (exact Chebyshev from src/rf/multisection), §7.3 Wilkinson (7.37)–(7.39),
 * §7.5 branch-line and §7.8 rat-race hybrids, all analysed exactly by nodal admittance of ideal lines.
 */
import { c, add, sub, mul, div, conj, abs, type Complex } from '../../math/complex';
import { fix, formatRect } from '../../math/units';
import { C0, linspace, csolve, nearestIndex } from '../num';
import { analyzeMicrostrip } from '../../tl/microstrip';
import { synthesizeWidth } from '../../tl/synth';
import { designMultisection, steppedGamma } from '../../rf/multisection';
import type { TabDef, Ctx, Params, Series, PlotSpec, TabResult } from '../types';
import { num, str, row, MHz, circlePts } from './common';

type CM = Complex[][];
const zeros = (n: number): CM => Array.from({ length: n }, () => Array.from({ length: n }, () => c(0)));
const eye = (n: number): CM => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => c(i === j ? 1 : 0)));

/** Stamp an ideal line (Zc, electrical length θ) between nodes i and j. */
export function stampLine(Y: CM, i: number, j: number, zc: number, th: number): void {
  let s = Math.sin(th); const co = Math.cos(th);
  if (Math.abs(s) < 1e-9) s = s >= 0 ? 1e-9 : -1e-9;
  const y11 = c(0, -(co / s) / zc), y12 = c(0, 1 / (zc * s));
  Y[i][i] = add(Y[i][i], y11); Y[j][j] = add(Y[j][j], y11); Y[i][j] = add(Y[i][j], y12); Y[j][i] = add(Y[j][i], y12);
}
export function stampG(Y: CM, i: number, j: number, g: number): void {
  Y[i][i] = add(Y[i][i], c(g)); Y[j][j] = add(Y[j][j], c(g)); Y[i][j] = sub(Y[i][j], c(g)); Y[j][i] = sub(Y[j][i], c(g));
}
/** S of an n-node network whose first `np` nodes are ports with real reference z0 (matched loads on all ports). */
export function nodalS(Y: CM, z0: number, np = Y.length): CM {
  const n = Y.length, M = Y.map((r, i) => r.map((v, j) => (i === j && i < np ? add(v, c(1 / z0)) : v)));
  const rhs = Array.from({ length: n }, (_, i) => Array.from({ length: np }, (_, j) => c(i === j && i < np ? 2 / Math.sqrt(z0) : 0)));
  const v = csolve(M, rhs);
  return v.slice(0, np).map((r, i) => r.map((x, j) => sub(c(x.re / Math.sqrt(z0), x.im / Math.sqrt(z0)), c(i === j ? 1 : 0))));
}
void eye; void zeros;

const db20 = (z: Complex) => 20 * Math.log10(Math.max(abs(z), 1e-12));
const dbTxt = (z: Complex, d: number) => { const v = db20(z); return v < -100 ? '< −100 dB' : `${fix(v, d)} dB`; };
const angDeg = (z: Complex) => (Math.atan2(z.im, z.re) * 180) / Math.PI;
const gIn = (z: Complex, z0: number) => div(sub(z, c(z0)), add(z, c(z0)));
const lineZ = (zl: Complex, z0: number, bl: number) => { const t = Math.tan(bl); return mul(c(z0), div(add(zl, c(0, z0 * t)), add(c(z0), mul(c(0, t), zl)))); };

/** Contiguous fractional bandwidth (%) around f0 where mask holds. */
function contiguousBw(f: number[], ok: boolean[], f0: number): number {
  const i0 = nearestIndex(f, f0);
  if (!ok[i0]) return 0;
  let lo = i0, hi = i0;
  while (lo > 0 && ok[lo - 1]) lo--;
  while (hi < f.length - 1 && ok[hi + 1]) hi++;
  return (100 * (f[hi] - f[lo])) / f0;
}
const sweep = (f0: number, a: number, b: number, n: number) => [...new Set([...linspace(f0 * a, f0 * b, n), f0])].sort((x, y) => x - y);

export interface StubSol { d: number; l: number; B: number }
/** Pozar (5.9)–(5.12): shunt-stub solutions, sorted by d (in wavelengths). */
export function singleStub(rl: number, xl: number, z0: number, open: boolean): StubSol[] {
  const ts = Math.abs(rl - z0) < 1e-9 ? (Math.abs(xl) > 1e-12 ? [-xl / (2 * z0), Infinity] : [0]) : (() => {
    const rad = Math.sqrt(Math.max((rl * ((z0 - rl) ** 2 + xl * xl)) / z0, 0));
    return [(xl + rad) / (rl - z0), (xl - rad) / (rl - z0)];
  })();
  return ts.map((t) => {
    let d = Math.atan(t) / (2 * Math.PI); if (d < 0) d += 0.5;
    const B = !Number.isFinite(t) ? xl / (z0 * z0) : (rl * rl * t - (z0 - xl * t) * (xl + z0 * t)) / (z0 * (rl * rl + (xl + z0 * t) ** 2));
    let l = open ? Math.atan(-B * z0) / (2 * Math.PI) : Math.abs(B * z0) > 1e-14 ? Math.atan(1 / (B * z0)) / (2 * Math.PI) : 0.25;
    if (l < 0) l += 0.5;
    return { d, l, B };
  }).sort((a, b) => a.d - b.d);
}

/** Effective permittivity for guide-wavelength scaling: shared stackup microstrip at Z0, or manual. */
export function distEeff(p: Params, ctx: Ctx): { eeff: number; note: string } | string {
  if (str(p, 'eesrc') === 'manual') return { eeff: num(p, 'eeff'), note: 'manual ε_eff' };
  const w = synthesizeWidth(ctx.Z0, ctx.stackup, ctx.f0);
  if (!w.ok) return `Cannot synthesize a ${fix(ctx.Z0, 1)} Ω microstrip on the stackup: ${w.error}`;
  const m = analyzeMicrostrip(w.W, ctx.stackup, ctx.f0);
  if (!m.ok) return m.error;
  return { eeff: m.eeff, note: `stackup microstrip W = ${fix(w.W * 1e3, 3)} mm at Z0` };
}

const MODES: Array<[string, string]> = [['stub', 'Single-stub shunt match'], ['xfmr', 'Multisection λ/4 transformer'], ['wilk', 'Wilkinson divider'], ['bl', '90° branch-line hybrid'], ['rr', '180° rat-race hybrid']];

export const distTab: TabDef = {
  id: 'dist', label: 'Dist. & Couplers', title: 'Distributed matching & couplers',
  intro: 'Single-stub and multisection quarter-wave matching, Wilkinson dividers and branch-line / rat-race hybrids at the app-wide f0 and Z0, analysed exactly with ideal non-dispersive lines. Physical lengths use ε_eff from the shared stackup (microstrip at Z0) unless overridden.',
  usesStackup: true,
  groups: [
    { title: 'Structure', fields: [
      { kind: 'select', key: 'mode', label: 'Structure', def: 'stub', options: MODES },
      { kind: 'num', key: 'f0', label: 'Design frequency f0', unit: 'Hz', def: 2.45e9, eng: true, shared: 'f0', min: 1 },
      { kind: 'num', key: 'z0', label: 'System Z0', unit: 'Ω', def: 50, shared: 'Z0', min: 0.1 },
      { kind: 'select', key: 'eesrc', label: 'ε_eff source', def: 'stackup', options: [['stackup', 'Shared stackup (microstrip at Z0)'], ['manual', 'Manual']] },
      { kind: 'num', key: 'eeff', label: 'ε_eff', def: 2.75, min: 1, max: 100, digits: 4, showIf: (p) => p.eesrc === 'manual' },
    ] },
    { title: 'Matching', showIf: (p) => p.mode === 'stub' || p.mode === 'xfmr', fields: [
      { kind: 'num', key: 'rl', label: 'Load resistance RL', unit: 'Ω', def: 150, min: 0.01 },
      { kind: 'num', key: 'xl', label: 'Load reactance XL', unit: 'Ω', def: -60, showIf: (p) => p.mode === 'stub' },
      { kind: 'select', key: 'stub', label: 'Stub termination', def: 'open', options: [['open', 'Open circuit'], ['short', 'Short circuit']], showIf: (p) => p.mode === 'stub' },
      { kind: 'select', key: 'sol', label: 'Solution', def: '1', options: [['1', 'Solution 1 (shorter d)'], ['2', 'Solution 2']], showIf: (p) => p.mode === 'stub' },
      { kind: 'select', key: 'xk', label: 'Transformer type', def: 'binomial', options: [['binomial', 'Binomial (maximally flat)'], ['chebyshev', 'Chebyshev (equal ripple)']], showIf: (p) => p.mode === 'xfmr' },
      { kind: 'num', key: 'nsec', label: 'Sections N', def: 3, int: true, min: 1, max: 7, showIf: (p) => p.mode === 'xfmr' },
      { kind: 'num', key: 'gm', label: 'Chebyshev ripple |Γm|', def: 0.05, min: 0.001, max: 0.5, digits: 4, showIf: (p) => p.mode === 'xfmr' && p.xk === 'chebyshev' },
    ] },
    { title: 'Coupler / divider', showIf: (p) => p.mode === 'wilk' || p.mode === 'bl', fields: [
      { kind: 'num', key: 'split', label: 'Wilkinson split P3/P2', unit: 'dB', def: 0, min: -20, max: 20, showIf: (p) => p.mode === 'wilk' },
      { kind: 'num', key: 'cdb', label: 'Branch-line coupling C', unit: 'dB', def: 3.01, min: 0.3, max: 13, showIf: (p) => p.mode === 'bl' },
    ] },
  ],
  compute(p, ctx) {
    const ee = distEeff(p, ctx);
    if (typeof ee === 'string') return { sections: [], plots: [], error: ee };
    const f0 = ctx.f0, z0 = ctx.Z0, lgmm = (C0 / (f0 * Math.sqrt(ee.eeff))) * 1e3, q = lgmm / 4;
    const eeRow = row('Guide wavelength λg', `${fix(lgmm, 2)} mm (ε_eff ${fix(ee.eeff, 3)}, ${ee.note})`);
    const vf = [{ v: f0 / 1e6, color: 'text-muted' }];
    const mode = str(p, 'mode');
    const magPlot = (title: string, _f: number[], s: Series[], extra: Partial<PlotSpec> = {}): PlotSpec => ({ id: 'dc-mag', title, xLabel: 'Frequency (MHz)', yLabel: 'dB', yRange: [-50, 2], series: s, vlines: vf, ...extra });
    const bars = (title: string, labels: string[], vals: number[]): PlotSpec => ({ id: 'dc-geom', title, xLabel: '', yLabel: 'Ω', xTicks: labels.map((l, i) => [i, l] as [number, string]),
      series: [{ name: 'Impedance', x: vals.map((_, i) => i), y: vals, type: 'bar', barWidth: 0.55, color: 'accent' }] });

    if (mode === 'stub') {
      const rl = num(p, 'rl'), xl = num(p, 'xl'), open = str(p, 'stub') === 'open', sols = singleStub(rl, xl, z0, open);
      const si = Math.min(Number(str(p, 'sol')) - 1, sols.length - 1), s = sols[si], zl = c(rl, xl);
      const f = sweep(f0, 0.2, 2, 400), fM = f.map((x) => x / 1e6);
      const g = f.map((fi) => {
        const r = fi / f0, yd = div(c(1), lineZ(zl, z0, 2 * Math.PI * s.d * r)), t = Math.tan(2 * Math.PI * s.l * r);
        const ys = open ? c(0, t / z0) : c(0, -1 / (z0 * (Math.abs(t) < 1e-9 ? 1e-9 : t)));
        return gIn(div(c(1), add(yd, ys)), z0);
      });
      const s11 = g.map(db20), dl = g.map((x) => 10 * Math.log10(Math.max(1 - abs(x) ** 2, 1e-12)));
      const vs = g.map((x) => { const m = Math.min(abs(x), 0.995); return Math.min(15, (1 + m) / (1 - m)); });
      const bw = contiguousBw(f, s11.map((v) => v <= -10), f0);
      const arc = linspace(0, 2 * Math.PI * s.d, 80).map((b) => gIn(lineZ(zl, z0, b), z0));
      const yEnd = div(c(1), lineZ(zl, z0, 2 * Math.PI * s.d));
      const arc2 = linspace(0, -s.B, 60).map((b) => gIn(div(c(1), add(yEnd, c(0, b))), z0));
      return {
        sections: [{ title: `Single-stub shunt match @ ${MHz(f0, 1)}`, rows: [
          row('Load ZL', formatRect(zl, 2, 'Ω')), eeRow,
          row('Stub', `${open ? 'Open' : 'Short'} circuit (solution ${si + 1} of ${sols.length})`),
          row('Distance d from load', `${fix(s.d, 4)} λ (${fix(s.d * 360, 1)}°) = ${fix(s.d * lgmm, 2)} mm`, 'strong'),
          row('Stub length l', `${fix(s.l, 4)} λ (${fix(s.l * 360, 1)}°) = ${fix(s.l * lgmm, 2)} mm`, 'strong'),
          row('Stub susceptance', `${-s.B * 1e3 >= 0 ? '+' : ''}${fix(-s.B * 1e3, 3)} mS`),
          row('10 dB return-loss bandwidth', `${fix(bw, 1)} %`),
        ] }],
        notes: ['Ideal non-dispersive lines and a frequency-independent load; no junction or loss model.'],
        plots: [
          magPlot('S11 and power delivered to the load', fM, [{ name: '|S11|', x: fM, y: s11, color: 'danger', width: 2.5 }, { name: 'Delivered power', x: fM, y: dl, color: 'green' }], { hlines: [{ v: -10, color: 'warn' }] }),
          { id: 'dc-aux', title: 'Input VSWR', xLabel: 'Frequency (MHz)', yLabel: 'VSWR', series: [{ name: 'VSWR', x: fM, y: vs, color: 'accent', width: 2.5 }], hlines: [{ v: 2, color: 'warn' }], vlines: vf },
          { id: 'dc-geom', title: 'Smith chart: load → line d → stub', kind: 'smith', series: [
            { name: 'Line d', x: arc.map((z) => z.re), y: arc.map((z) => z.im), color: 'accent', width: 2.5 },
            { name: 'Stub', x: arc2.map((z) => z.re), y: arc2.map((z) => z.im), color: 'green', width: 2.5 },
            { name: 'Load', x: [arc[0].re], y: [arc[0].im], type: 'scatter', size: 5, color: 'danger' },
            { name: 'Match', x: [0], y: [0], type: 'scatter', size: 5, color: 'green' }] },
        ],
      };
    }
    if (mode === 'xfmr') {
      const rl = num(p, 'rl'), N = Math.round(num(p, 'nsec')), cheb = str(p, 'xk') === 'chebyshev', gm = num(p, 'gm');
      let Z: number[], label: string, note = '';
      if (N === 1) { Z = [Math.sqrt(z0 * rl)]; label = 'single-section'; }
      else {
        const d = designMultisection(cheb ? 'chebyshev' : 'binomial', N, z0, rl, cheb ? gm : 0.05);
        if (!d) return { sections: [], plots: [], error: cheb ? 'The ripple |Γm| is at least the total step reflection, so no Chebyshev design exists; reduce |Γm| or use one section.' : 'Invalid transformer inputs.' };
        Z = cheb ? d.exact : d.approx;
        label = cheb ? 'Chebyshev (exact equal-ripple synthesis)' : 'binomial (small-reflection synthesis)';
        if (cheb) {
          const tm = d.thetaMExact, th = linspace(tm, Math.PI - tm, 1001), pk = Math.max(...th.map((t) => steppedGamma(Z, z0, rl, t)));
          note = `Verified max |Γ| over the equal-ripple band = ${fix(pk, 6)} (target ${fix(gm, 6)}); band ${fix(d.bwExact * 100, 1)} %.`;
        }
      }
      const f = sweep(f0, 0.1, 2, 500), fM = f.map((x) => x / 1e6), g = f.map((fi) => steppedGamma(Z, z0, rl, (Math.PI / 2) * (fi / f0)));
      const s11 = g.map((x) => 20 * Math.log10(Math.max(x, 1e-12))), dl = g.map((x) => 10 * Math.log10(Math.max(1 - x * x, 1e-12)));
      const vs = g.map((x) => { const m = Math.min(x, 0.995); return Math.min(8, (1 + m) / (1 - m)); });
      const bw = contiguousBw(f, s11.map((v) => v <= -15), f0);
      return {
        sections: [{ title: `${N}-section ${label} λ/4 transformer`, rows: [
          row('Match', `${fix(z0, 1)} Ω → ${fix(rl, 1)} Ω @ ${MHz(f0, 1)}`), eeRow,
          row('Total length', `${fix(N * q, 2)} mm (${N} × λg/4)`),
          row('15 dB return-loss bandwidth', `${fix(bw, 1)} % (exact ideal-line analysis)`),
          ...Z.map((z, k) => row(`Section ${k + 1} (λg/4 = ${fix(q, 2)} mm)`, `Z${k + 1} = ${fix(z, 2)} Ω`, 'strong')),
        ] }],
        notes: [...(note ? [note] : []), 'All sections assume a common ε_eff; widths, dispersion and step junctions need EM validation.'],
        plots: [
          magPlot('S11 and power delivered to the load', fM, [{ name: '|S11|', x: fM, y: s11, color: 'danger', width: 2.5 }, { name: 'Delivered power', x: fM, y: dl, color: 'green' }], { hlines: [{ v: -15, color: 'warn' }] }),
          { id: 'dc-aux', title: 'Input VSWR', xLabel: 'Frequency (MHz)', yLabel: 'VSWR', series: [{ name: 'VSWR', x: fM, y: vs, color: 'accent', width: 2.5 }], vlines: vf },
          bars('Stepped impedance profile', ['Z0', ...Z.map((_, k) => `Z${k + 1}`), 'RL'], [z0, ...Z, rl]),
        ],
      };
    }
    const nport = (mk: (th: number) => { Y: CM; np: number }, a: number, b: number, n: number) => {
      const f = sweep(f0, a, b, n);
      return { f, S: f.map((fi) => { const { Y, np } = mk((Math.PI / 2) * (fi / f0)); return nodalS(Y, z0, np); }) };
    };
    if (mode === 'wilk') {
      const sp = num(p, 'split'), K2 = 10 ** (sp / 10), K = Math.sqrt(K2);
      const z03 = z0 * Math.sqrt((1 + K2) / K ** 3), z02 = K2 * z03, riso = z0 * (K + 1 / K), zm2 = z0 * Math.sqrt(K), zm3 = z0 / Math.sqrt(K);
      const eq = Math.abs(sp) < 1e-4;
      const { f, S } = nport((th) => {
        if (eq) { const Y = zeros(3); stampLine(Y, 0, 1, z02, th); stampLine(Y, 0, 2, z03, th); stampG(Y, 1, 2, 1 / riso); return { Y, np: 3 }; }
        const Y = zeros(5); stampLine(Y, 0, 3, z02, th); stampLine(Y, 0, 4, z03, th); stampG(Y, 3, 4, 1 / riso); stampLine(Y, 3, 1, zm2, th); stampLine(Y, 4, 2, zm3, th); return { Y, np: 3 };
      }, 0.2, 2, 350);
      const fM = f.map((x) => x / 1e6), i0 = f.indexOf(f0), at = (i: number, j: number) => S.map((s) => db20(s[i][j]));
      const s0 = S[i0];
      return {
        sections: [{ title: `Wilkinson divider @ ${MHz(f0, 1)}`, rows: [
          row('Power split P3/P2', `${sp >= 0 ? '+' : ''}${fix(sp, 2)} dB (K = ${fix(K, 3)})`), eeRow,
          row('Quarter-wave length', `λg/4 = ${fix(q, 2)} mm`),
          row('Arm impedances Z02 / Z03', `${fix(z02, 2)} Ω / ${fix(z03, 2)} Ω`, 'strong'),
          row('Isolation resistor R', `${fix(riso, 2)} Ω`, 'strong'),
          ...(!eq ? [row('Output λ/4 matching Zm2 / Zm3', `${fix(zm2, 2)} Ω / ${fix(zm3, 2)} Ω`)] : []),
          row('|S21| / |S31| @ f0', `${dbTxt(s0[1][0], 2)} / ${dbTxt(s0[2][0], 2)}`),
          row('|S11| / |S32| @ f0', `${dbTxt(s0[0][0], 1)} / ${dbTxt(s0[2][1], 1)}`),
        ] }],
        plots: [
          magPlot('Through, return loss and isolation', fM, [{ name: '|S21|', x: fM, y: at(1, 0), color: 'green', width: 2.5 }, { name: '|S31|', x: fM, y: at(2, 0), color: 'accent', dash: true },
            { name: '|S11|', x: fM, y: at(0, 0), color: 'danger' }, { name: '|S32|', x: fM, y: at(2, 1), color: 'warn' }]),
          { id: 'dc-aux', title: 'Output phase difference ∠S21 − ∠S31', xLabel: 'Frequency (MHz)', yLabel: 'deg', series: [{ name: '∠S21 − ∠S31', x: fM, y: S.map((s) => angDeg(mul(s[1][0], conj(s[2][0])))), color: 'violet', width: 2.5 }], hlines: [{ v: 0, color: 'green' }], vlines: vf },
          bars('Branch impedances and isolation resistor', ['Z0', 'Z02', 'Z03', 'R'], [z0, z02, z03, riso]),
        ],
      };
    }
    if (mode === 'bl') {
      const cdb = num(p, 'cdb'), cl = Math.min(0.95, 10 ** (-cdb / 10)), tl = Math.max(0.05, 1 - cl);
      const zs = z0 * Math.sqrt(tl), zsh = z0 * Math.sqrt(tl / cl);
      const { f, S } = nport((th) => { const Y = zeros(4); stampLine(Y, 0, 1, zs, th); stampLine(Y, 3, 2, zs, th); stampLine(Y, 0, 3, zsh, th); stampLine(Y, 1, 2, zsh, th); return { Y, np: 4 }; }, 0.4, 1.6, 350);
      const fM = f.map((x) => x / 1e6), i0 = f.indexOf(f0), at = (i: number) => S.map((s) => db20(s[i][0])), s0 = S[i0];
      const ph = S.map((s) => angDeg(mul(s[1][0], conj(s[2][0]))));
      return {
        sections: [{ title: `90° branch-line hybrid @ ${MHz(f0, 1)}`, rows: [
          row('Target coupling', `${fix(cdb, 2)} dB`), eeRow, row('All arm lengths', `λg/4 = ${fix(q, 2)} mm`),
          row('Series arms (through)', `${fix(zs, 2)} Ω`, 'strong'), row('Shunt arms', `${fix(zsh, 2)} Ω`, 'strong'),
          row('|S21| / |S31| @ f0', `${dbTxt(s0[1][0], 2)} / ${dbTxt(s0[2][0], 2)}`),
          row('Phase difference @ f0', `${fix(ph[i0], 2)}° (ideal 90°)`),
          row('|S11| / |S41| @ f0', `${dbTxt(s0[0][0], 1)} / ${dbTxt(s0[3][0], 1)}`),
        ] }],
        plots: [
          magPlot('Through, coupled, return loss and isolation', fM, [{ name: '|S21| through', x: fM, y: at(1), color: 'green', width: 2.5 }, { name: '|S31| coupled', x: fM, y: at(2), color: 'accent', width: 2.5 },
            { name: '|S11|', x: fM, y: at(0), color: 'danger' }, { name: '|S41| isolated', x: fM, y: at(3), color: 'warn', dash: true }]),
          { id: 'dc-aux', title: 'Quadrature phase ∠S21 − ∠S31', xLabel: 'Frequency (MHz)', yLabel: 'deg', series: [{ name: '∠S21 − ∠S31', x: fM, y: ph, color: 'violet', width: 2.5 }], hlines: [{ v: 90, color: 'green' }], vlines: vf },
          bars('Arm impedances', ['Z0', 'Series', 'Shunt'], [z0, zs, zsh]),
        ],
      };
    }
    // rat-race
    const zr = z0 * Math.SQRT2;
    const { f, S } = nport((th) => { const Y = zeros(4); stampLine(Y, 0, 1, zr, th); stampLine(Y, 1, 3, zr, th); stampLine(Y, 3, 2, zr, 3 * th); stampLine(Y, 2, 0, zr, th); return { Y, np: 4 }; }, 0.4, 1.6, 350);
    const fM = f.map((x) => x / 1e6), i0 = f.indexOf(f0), at = (i: number) => S.map((s) => db20(s[i][0])), s0 = S[i0];
    const phS = S.map((s) => angDeg(mul(s[1][0], conj(s[2][0])))), phD = S.map((s) => Math.abs(angDeg(mul(s[1][3], conj(s[2][3])))));
    const ring = circlePts(0, 0, 1, false, 200), pa = [90, 30, 150, -30].map((a) => (a * Math.PI) / 180);
    const circ = 1.5 * lgmm;
    const res: TabResult = {
      sections: [{ title: `180° rat-race hybrid @ ${MHz(f0, 1)}`, rows: [
        row('Ring impedance √2·Z0', `${fix(zr, 2)} Ω`, 'strong'), eeRow,
        row('3 × λg/4 arms', `${fix(q, 2)} mm each`), row('1 × 3λg/4 arm', `${fix(3 * q, 2)} mm`),
        row('Ring circumference / radius', `${fix(circ, 2)} mm / ${fix(circ / (2 * Math.PI), 2)} mm`),
        row('|S21| / |S31| @ f0 (Σ input)', `${dbTxt(s0[1][0], 2)} / ${dbTxt(s0[2][0], 2)}`),
        row('Phase Σ / Δ', `${fix(phS[i0], 2)}° / ${fix(phD[i0], 2)}°`),
        row('|S11| / |S41| @ f0', `${dbTxt(s0[0][0], 1)} / ${dbTxt(s0[3][0], 1)}`),
      ] }],
      notes: ['Port 1 = Σ, ports 2 and 3 = outputs, port 4 = Δ.'],
      plots: [
        magPlot('Sum split, return loss and Σ–Δ isolation', fM, [{ name: '|S21|', x: fM, y: at(1), color: 'green', width: 2.5 }, { name: '|S31|', x: fM, y: at(2), color: 'accent', dash: true },
          { name: '|S11|', x: fM, y: at(0), color: 'danger' }, { name: '|S41| Σ–Δ', x: fM, y: at(3), color: 'warn' }]),
        { id: 'dc-aux', title: 'Σ (0°) and Δ (180°) phase balance', xLabel: 'Frequency (MHz)', yLabel: 'deg', series: [
          { name: 'Σ: ∠S21 − ∠S31', x: fM, y: phS, color: 'green' }, { name: 'Δ: |∠S24 − ∠S34|', x: fM, y: phD, color: 'violet' }], hlines: [{ v: 0, color: 'green' }, { v: 180, color: 'warn' }], vlines: vf },
        { id: 'dc-geom', title: `Ring geometry (circumference 1.5 λg = ${fix(circ, 1)} mm)`, equal: true, xRange: [-1.5, 1.5], yRange: [-1.5, 1.5], series: [
          { name: 'Ring', ...ring, color: 'accent', width: 3 },
          ...pa.map((a, k) => ({ name: k === 0 ? 'Port feeds' : '', x: [Math.cos(a), 1.3 * Math.cos(a)], y: [Math.sin(a), 1.3 * Math.sin(a)], color: 'green', width: 2.5 })),
          { name: 'Ports', x: pa.map(Math.cos), y: pa.map(Math.sin), type: 'scatter', size: 5, color: 'danger' }],
          texts: pa.map((a, k) => ({ x: 1.42 * Math.cos(a), y: 1.42 * Math.sin(a), text: ['1 Σ', '2', '3', '4 Δ'][k] })) },
      ],
    };
    return res;
  },
};
