/**
 * Tab: LC oscillators, negative-resistance start-up screen and Leeson phase noise (port of Python Tab 12).
 * Series loop model: active-cell input Za = Rpar + Z1 + Z2 + gm·Z1·Z2 (Pozar §13.1, eq. 13.6 family with the
 * feedback elements Z1, Z2), resonator branch Zr; oscillation candidate where Im(Za + Zr) = 0.
 */
import { c, add, mul, div, scale, abs, type Complex } from '../../math/complex';
import { fix } from '../../math/units';
import { KB, geomspace, linspace, logspace, brentq, nearestIndex } from '../num';
import type { TabDef, Params } from '../types';
import { num, str, row } from './common';

type Topo = 'colpitts' | 'clapp' | 'hartley';
const par = (a: Complex, b: Complex) => div(mul(a, b), add(a, b));
const jw = (w: number, x: number) => c(0, w * x);

export function oscTank(p: Params) {
  const topo = str(p, 'topo') as Topo, l1 = num(p, 'l1'), l2 = num(p, 'l2'), c1 = num(p, 'c1'), c2 = num(p, 'c2'), c3 = num(p, 'c3');
  const lEff = topo === 'hartley' ? l1 + l2 : l1;
  const cEff = topo === 'colpitts' ? (c1 * c2) / (c1 + c2) : topo === 'clapp' ? 1 / (1 / c1 + 1 / c2 + 1 / c3) : c1;
  const tap = topo === 'hartley' ? l1 / Math.max(l2, 1e-18) : c2 / Math.max(c1, 1e-18);
  return { topo, l1, l2, c1, c2, c3, lEff, cEff, tap, fLC: 1 / (2 * Math.PI * Math.sqrt(Math.max(lEff * cEff, 1e-30))) };
}

export function oscImpedances(p: Params) {
  const t = oscTank(p), gm = num(p, 'gm'), rpar = num(p, 'rpar'), rl = num(p, 'rl'), qu = num(p, 'qu');
  const rsu = (2 * Math.PI * t.fLC * t.lEff) / qu;
  return (f: number): { za: Complex; zr: Complex } => {
    const w = 2 * Math.PI * f;
    let z1: Complex, z2: Complex, zr: Complex;
    if (t.topo === 'hartley') {
      z1 = jw(w, t.l1); z2 = jw(w, t.l2);
      zr = add(c(rsu), par(div(c(1), jw(w, t.c1)), c(rl)));
    } else {
      z1 = div(c(1), jw(w, t.c1)); z2 = div(c(1), jw(w, t.c2));
      let br = add(c(rsu), jw(w, t.l1));
      if (t.topo === 'clapp') br = add(br, div(c(1), jw(w, t.c3)));
      zr = par(br, c(rl));
    }
    return { za: add(add(add(c(rpar), z1), z2), scale(mul(z1, z2), gm)), zr };
  };
}

export function oscillator(p: Params) {
  const t = oscTank(p), imp = oscImpedances(p);
  const ztot = (f: number) => { const { za, zr } = imp(f); return add(za, zr); };
  const grid = geomspace(t.fLC * 0.1, t.fLC * 10, 1600), xx = grid.map((f) => ztot(f).im);
  const roots: number[] = [];
  for (let i = 0; i < grid.length - 1; i++) {
    if (xx[i] * xx[i + 1] < 0) {
      const fr = brentq((f) => ztot(f).im, grid[i], grid[i + 1], grid[i] * 1e-14);
      if (Math.abs(ztot(fr).im) < 1e-5) roots.push(fr);
    }
  }
  if (!roots.length) return null;
  const key = (f: number) => [ztot(f).re >= 0 ? 1 : 0, Math.abs(Math.log(f / t.fLC))];
  roots.sort((a, b) => { const ka = key(a), kb = key(b); return ka[0] - kb[0] || ka[1] - kb[1]; });
  const f0 = roots[0], { za, zr } = imp(f0);
  const rin = za.re, rres = zr.re, rnet = rin + rres, df = f0 * 1e-5;
  const dxdf = ((ztot(f0 + df).im - ztot(f0 - df).im) / (2 * df)) * 1e6; // Ω/MHz
  const ql = Math.abs((f0 * dxdf) / 1e6 / (2 * Math.max(rres, 1e-12)));
  return { t, imp, f0, za, rin, rres, rnet, dxdf, ql, startup: rin < 0 && rres > 0 ? -rin / rres : 0, ok: rnet < 0 && dxdf > 0, gin: div(add(za, c(-50)), add(za, c(50))) };
}

/** Leeson SSB phase noise L(fm) = F·kT/(2P)·(1 + (f0/(2QL fm))²)·(1 + fc/fm). */
export const leeson = (fm: number, nfDb: number, psigDbm: number, fHalf: number, fc: number): number =>
  10 * Math.log10(Math.max(((10 ** (nfDb / 10) * KB * 290) / (2 * Math.max(10 ** ((psigDbm - 30) / 10), 1e-15))) * (1 + (fHalf / fm) ** 2) * (1 + fc / fm), 1e-25));

const TOPOS: Array<[string, string]> = [['colpitts', 'Colpitts (capacitive tap C1–C2)'], ['clapp', 'Clapp (series C3)'], ['hartley', 'Hartley (inductive tap L1–L2)']];

export const oscTab: TabDef = {
  id: 'osc', label: 'Oscillator', title: 'RF oscillators & Leeson phase noise',
  intro: 'Small-signal negative-resistance start-up screen for Colpitts, Clapp and Hartley oscillators, the loop-reactance zero, a slope-equivalent loaded Q and Leeson single-sideband phase noise. The target frequency is used only by the tank auto-size action.',
  groups: [
    { title: 'Topology & tank', fields: [
      { kind: 'select', key: 'topo', label: 'Topology', def: 'colpitts', options: TOPOS },
      { kind: 'num', key: 'ftgt', label: 'Target frequency', unit: 'Hz', def: 1e9, eng: true, min: 1e3 },
      { kind: 'num', key: 'l1', label: 'L / L1', unit: 'H', def: 10e-9, eng: true, min: 1e-12 },
      { kind: 'num', key: 'l2', label: 'L2 (Hartley)', unit: 'H', def: 10e-9, eng: true, min: 1e-12, showIf: (p) => p.topo === 'hartley' },
      { kind: 'num', key: 'c1', label: 'C1', unit: 'F', def: 5.066e-12, eng: true, digits: 4, min: 1e-16 },
      { kind: 'num', key: 'c2', label: 'C2', unit: 'F', def: 5.066e-12, eng: true, digits: 4, min: 1e-16, showIf: (p) => p.topo !== 'hartley' },
      { kind: 'num', key: 'c3', label: 'C3 (Clapp)', unit: 'F', def: 3.5e-12, eng: true, digits: 4, min: 1e-16, showIf: (p) => p.topo === 'clapp' },
      { kind: 'num', key: 'qu', label: 'Unloaded Qu', def: 80, min: 1 },
    ] },
    { title: 'Active cell', fields: [
      { kind: 'num', key: 'gm', label: 'Transconductance gm', unit: 'S', def: 45e-3, eng: true, min: 1e-6 },
      { kind: 'num', key: 'rpar', label: 'Device series Rpar', unit: 'Ω', def: 2.5, min: 0 },
      { kind: 'num', key: 'rl', label: 'Tank load resistance', unit: 'Ω', def: 200, min: 0.1 },
    ] },
    { title: 'Leeson phase noise', fields: [
      { kind: 'num', key: 'nf', label: 'Device noise figure F', unit: 'dB', def: 4, min: 0 },
      { kind: 'num', key: 'psig', label: 'Carrier power at active input', unit: 'dBm', def: 10 },
      { kind: 'num', key: 'fc', label: '1/f corner fc', unit: 'Hz', def: 25e3, eng: true, min: 1e-3 },
    ] },
  ],
  actions: [{ label: 'Auto-size tank for target', title: 'Colpitts: C1 = C2 = 2·Ceq; Clapp: C1 = C2 = 6·Ceq with C3 completing Ceq; Hartley: C1 = 1/(ω²(L1 + L2)).', run(p) {
    const w0 = 2 * Math.PI * num(p, 'ftgt'), l1 = num(p, 'l1'), topo = str(p, 'topo');
    const ceq = 1 / (w0 * w0 * l1);
    if (topo === 'colpitts') return { params: { c1: 2 * ceq, c2: 2 * ceq }, message: 'C1 = C2 = 2·Ceq.' };
    if (topo === 'clapp') return { params: { c1: 6 * ceq, c2: 6 * ceq, c3: 1 / Math.max(1 / ceq - 2 / (6 * ceq), 1e-18) }, message: 'C1 = C2 = 6·Ceq, C3 sets the series total.' };
    return { params: { c1: 1 / (w0 * w0 * (l1 + num(p, 'l2'))) }, message: 'C1 resonates L1 + L2 (M = 0).' };
  } }],
  compute(p) {
    const o = oscillator(p);
    if (!o) return { sections: [], plots: [], error: 'No loop-reactance zero between 0.1× and 10× the LC frequency, so no start-up or phase-noise prediction is reported.' };
    const fHalf = o.f0 / Math.max(2 * o.ql, 1e-6), nf = num(p, 'nf'), ps = num(p, 'psig'), fc = num(p, 'fc');
    const fs = linspace(o.f0 * 0.4, o.f0 * 1.8, 600), zs = fs.map(o.imp), fM = fs.map((f) => f / 1e6);
    const xt = zs.map(({ za, zr }) => za.im + zr.im), i0 = nearestIndex(fs, o.f0);
    const fm = logspace(2, 7, 300);
    const name = TOPOS.find((x) => x[0] === o.t.topo)![1].split(' (')[0];
    const vl = [{ v: o.f0 / 1e6, color: 'text-muted' }];
    const pnV = [...(fc >= 100 && fc <= 1e7 ? [{ v: fc, color: 'warn' }] : []), ...(fHalf >= 100 && fHalf <= 1e7 ? [{ v: fHalf, color: 'green' }] : [])];
    return {
      sections: [{ title: `${name} oscillator`, rows: [
        row('Loaded candidate f', `${fix(o.f0 / 1e6, 3)} MHz (ideal LC ${fix(o.t.fLC / 1e6, 3)} MHz; tap ${fix(o.t.tap, 2)})`, 'strong'),
        row('Effective L / C', `${fix(o.t.lEff * 1e9, 2)} nH / ${fix(o.t.cEff * 1e12, 3)} pF`),
        row('Slope-equivalent QL', `${fix(o.ql, 2)} (f0/2QL = ${fix(fHalf / 1e6, 3)} MHz)`),
        row('Active Rin @ f', `${fix(o.rin, 2)} Ω (|Γin| = ${fix(abs(o.gin), 2)} re 50 Ω)`),
        row('Tank loss Rres', `${fix(o.rres, 2)} Ω (net loop R ${fix(o.rnet, 2)} Ω)`),
        row('Start-up margin |Rin|/Rres', `${fix(o.startup, 2)}× (dX/df ${o.dxdf >= 0 ? '+' : ''}${fix(o.dxdf, 2)} Ω/MHz)`, o.startup >= 3 ? 'ok' : o.startup > 1 ? 'warn' : 'bad'),
        row('Start-up screen', o.ok ? 'Start-up candidate (small-signal only)' : 'No valid start-up under this series negative-resistance screen', o.ok ? 'ok' : 'bad'),
        row('Leeson L @ 10 kHz', `${fix(leeson(1e4, nf, ps, fHalf, fc), 2)} dBc/Hz`),
        row('Leeson L @ 100 kHz', `${fix(leeson(1e5, nf, ps, fHalf, fc), 2)} dBc/Hz`),
        row('Leeson L @ 1 MHz', `${fix(leeson(1e6, nf, ps, fHalf, fc), 2)} dBc/Hz`),
      ] }],
      notes: ['Leeson convention F·kT/(2P) with P at the active input and T = 290 K; Q is the passive slope equivalent. Hartley assumes zero mutual inductance. The 3× resistance margin is a heuristic, not a full Kurokawa amplitude-stability test.'],
      plots: [
        { id: 'osc-rin', title: 'Negative-resistance start-up check', xLabel: 'Frequency (MHz)', yLabel: 'Ω', series: [
          { name: 'Active Rin', x: fM, y: zs.map((z) => z.za.re), color: 'danger' },
          { name: '−Rres', x: fM, y: zs.map((z) => -z.zr.re), color: 'green', dash: true },
          { name: '−3·Rres margin', x: fM, y: zs.map((z) => -3 * z.zr.re), color: 'warn', dot: true },
          { name: '', x: [o.f0 / 1e6], y: [o.rin], type: 'scatter', size: 5, color: 'danger' }], hlines: [{ v: 0, color: 'text-faint' }], vlines: vl },
        { id: 'osc-x', title: 'Total loop reactance', xLabel: 'Frequency (MHz)', yLabel: 'Xtot (Ω)', series: [
          { name: 'Xtot', x: fM, y: xt, color: 'accent' }, { name: '', x: [o.f0 / 1e6], y: [xt[i0]], type: 'scatter', size: 5, color: 'green' }],
          hlines: [{ v: 0, color: 'green' }], vlines: vl },
        { id: 'osc-pn', title: 'Leeson SSB phase noise', xLabel: 'Offset frequency (Hz)', yLabel: 'L(fm) (dBc/Hz)', xLog: true, series: [
          { name: 'L(fm)', x: fm, y: fm.map((f) => leeson(f, nf, ps, fHalf, fc)), color: 'violet', width: 2.5 }], vlines: pnV, wide: true },
      ],
    };
  },
};
