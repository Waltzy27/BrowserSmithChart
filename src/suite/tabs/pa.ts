/**
 * Tab: power amplifier conduction-angle analysis and Cripps load line (port of Python Tab 11).
 * Reduced-conduction-angle model: id(θ) = max(0, Iq + k·Ipk·cos θ), Fourier coefficients by trapezoid
 * on 1025 samples, Ropt = (VDD − Vknee)/I1 at full drive, voltage-limited drive by root finding.
 */
import { c, div, type Complex } from '../../math/complex';
import { fix, formatRect } from '../../math/units';
import { linspace, trapz, brentq } from '../num';
import type { TabDef } from '../types';
import { num, row } from './common';

export interface PaOp { theta: number[]; id: number[]; vds: number[]; iq: number; h: number[]; v1: number; clipped: boolean; pout: number; pdc: number; pin: number; pdiss: number; eta: number; pae: number }

const THETA = linspace(-Math.PI, Math.PI, 1025);

export function paOperatingPoint(alphaDeg: number, vdd: number, vknee: number, imax: number, boDb: number, gainDb: number, rl: number, limit = true): PaOp {
  if (rl <= 0 || vdd <= vknee) throw new Error('Require RL > 0 and VDD > Vknee');
  const half = (alphaDeg * Math.PI) / 360;
  const ipk = imax / Math.max(1 - Math.cos(half), 1e-9), iq = -ipk * Math.cos(half);
  const wave = (k: number) => THETA.map((t) => Math.max(0, iq + k * ipk * Math.cos(t)));
  const harm = (w: number[]) => [trapz(w, THETA) / (2 * Math.PI), ...[1, 2, 3, 4].map((n) => trapz(w.map((v, i) => v * Math.cos(n * THETA[i])), THETA) / Math.PI)];
  let k = 10 ** (-boDb / 20), id = wave(k), h = harm(id), i1 = Math.max(h[1], 0);
  const vmax = vdd - vknee, clipped = limit && i1 * rl > vmax;
  if (clipped) {
    k = brentq((kk) => (trapz(wave(kk).map((v, i) => v * Math.cos(THETA[i])), THETA) / Math.PI) * rl - vmax, 0, k);
    id = wave(k); h = harm(id); i1 = Math.max(h[1], 0);
  }
  const v1 = i1 * rl, pout = 0.5 * v1 * i1, pdc = vdd * Math.max(h[0], 1e-12), pin = pout / Math.max(10 ** (gainDb / 10), 1e-9);
  const on = h[0] > 1e-9;
  return { theta: THETA, id, vds: THETA.map((t) => vdd - v1 * Math.cos(t)), iq, h, v1, clipped, pout, pdc, pin, pdiss: Math.max(0, pdc + pin - pout),
    eta: on ? (100 * pout) / pdc : 0, pae: on ? (100 * (pout - pin)) / pdc : 0 };
}

export const paClass = (a: number): string => (a >= 359 ? 'Class A' : a > 181 ? 'Class AB' : a >= 179 ? 'Class B' : 'Class C');

const PRESETS: Array<[string, string, number]> = [['ab', 'Class AB (α = 240°)', 240], ['a', 'Class A (α = 360°)', 360], ['b', 'Class B (α = 180°)', 180], ['c', 'Class C (α = 120°)', 120], ['custom', 'Custom conduction angle', NaN]];

export const paTab: TabDef = {
  id: 'pa', label: 'Power Amp', title: 'Power amplifier & Cripps load line',
  intro: 'Reduced-conduction-angle PA model (Cripps): drain current harmonics, optimum load Ropt, efficiency and PAE versus drive backoff, and the load including output capacitance at the app-wide f0. PAE assumes a constant stage gain.',
  groups: [
    { title: 'Bias & device', fields: [
      { kind: 'select', key: 'cls', label: 'Class preset', def: 'ab', options: PRESETS.map(([k, l]) => [k, l] as [string, string]),
        onPick: (v) => { const r = PRESETS.find((x) => x[0] === v); return r && Number.isFinite(r[2]) ? { alpha: r[2] } : {}; } },
      { kind: 'num', key: 'alpha', label: 'Conduction angle α', unit: '°', def: 240, min: 60, max: 360 },
      { kind: 'num', key: 'vdd', label: 'Drain supply VDD', unit: 'V', def: 28, min: 0.5 },
      { kind: 'num', key: 'vknee', label: 'Knee voltage', unit: 'V', def: 3, min: 0 },
      { kind: 'num', key: 'imax', label: 'Peak current Imax', unit: 'A', def: 4, min: 1e-3 },
      { kind: 'num', key: 'cds', label: 'Output capacitance Cds', unit: 'F', def: 2.5e-12, eng: true, min: 0 },
    ] },
    { title: 'Drive & load', fields: [
      { kind: 'num', key: 'bo', label: 'Drive backoff', unit: 'dB', def: 0, min: 0, max: 40 },
      { kind: 'num', key: 'gain', label: 'Stage power gain', unit: 'dB', def: 14 },
      { kind: 'num', key: 'rscale', label: 'Load scale RL/Ropt', def: 1, min: 0.05, max: 10 },
      { kind: 'num', key: 'f0', label: 'Operating frequency f0', unit: 'Hz', def: 2.45e9, eng: true, shared: 'f0', min: 1 },
    ] },
  ],
  compute(p, ctx) {
    const alpha = num(p, 'alpha'), vdd = num(p, 'vdd'), imax = num(p, 'imax'), bo = num(p, 'bo'), gain = num(p, 'gain'), cds = num(p, 'cds');
    const warnings: string[] = [];
    let vknee = num(p, 'vknee');
    if (vknee > vdd - 0.5) { vknee = Math.max(0, vdd - 0.5); warnings.push(`Vknee limited to VDD − 0.5 V = ${fix(vknee, 2)} V.`); }
    if (vdd <= vknee) return { sections: [], plots: [], error: 'VDD must exceed the knee voltage.' };
    const full = paOperatingPoint(alpha, vdd, vknee, imax, 0, gain, 1, false);
    const ropt = (vdd - vknee) / Math.max(full.h[1], 1e-6), rl = ropt * num(p, 'rscale');
    const op = paOperatingPoint(alpha, vdd, vknee, imax, bo, gain, rl);
    const dBm = (w: number) => 10 * Math.log10(Math.max(w * 1000, 1e-12));
    const w0 = 2 * Math.PI * ctx.f0;
    const zopt: Complex = div(c(1), c(1 / Math.max(rl, 1e-9), -w0 * cds));
    const ltune = cds > 1e-18 ? 1 / (w0 * w0 * cds) : 0;
    const h = op.h, cls = paClass(alpha);
    const bos = linspace(0, 15, 61), sweep = bos.map((b) => paOperatingPoint(alpha, vdd, vknee, imax, b, gain, rl));
    const thd = op.theta.map((t) => (t * 180) / Math.PI);
    const viv = linspace(0, 2 * vdd, 200), vs = Math.max(vknee * 0.45, 0.25);
    return {
      sections: [{ title: `${cls} PA (α = ${fix(alpha, 1)}°)`, rows: [
        row('Cripps Ropt / RL', `${fix(ropt, 2)} Ω / ${fix(rl, 2)} Ω`, 'strong'),
        row('RF output power', `${fix(op.pout, 2)} W (${fix(dBm(op.pout), 2)} dBm)`, 'strong'),
        row('DC input power', `${fix(op.pdc, 2)} W (IDC = ${fix(h[0], 3)} A)`),
        row('Dissipation', `${fix(op.pdiss, 2)} W`),
        row('Drain efficiency η', `${fix(op.eta, 2)} %`),
        row(`PAE (G = ${fix(gain, 1)} dB)`, `${fix(op.pae, 2)} %`),
        row('Harmonics I1 / I2 / I3', `${fix(h[1], 3)} / ${fix(h[2], 3)} / ${fix(h[3], 3)} A`),
        row('Device-plane load at f0', `${formatRect(zopt, 2, 'Ω')} (tuning L = ${ltune ? fix(ltune * 1e9, 2) + ' nH' : 'n/a'})`),
        row('Status', op.clipped ? 'Drive reduced to meet the voltage-swing limit' : 'Linear voltage swing OK', op.clipped ? 'warn' : 'ok'),
      ] }],
      notes: ['The device-plane load is RL in parallel with −Cds (the load the package must present so that the intrinsic drain sees RL). L_tune resonates Cds at f0.'],
      warnings,
      plots: [
        { id: 'pa-ll', title: 'Dynamic load line on the I–V plane', xLabel: 'Vds (V)', yLabel: 'Id (A)', series: [
          ...[0.2, 0.4, 0.6, 0.8, 1].map((fr, j) => ({ name: j === 4 ? 'I–V curves' : '', x: viv, y: viv.map((v) => fr * imax * Math.tanh(v / vs)), color: 'text-faint', width: 1 })),
          { name: 'Cripps Ropt line', x: [vknee, 2 * vdd - vknee], y: [imax, 0], color: 'accent', dash: true },
          { name: 'Dynamic load line', x: op.vds, y: op.id, color: 'green', width: 2.5 },
          { name: 'Quiescent Q', x: [vdd], y: [Math.max(op.iq, 0)], type: 'scatter', size: 5, color: 'danger' }],
          vlines: [{ v: vknee, color: 'warn' }, { v: 2 * vdd - vknee, color: 'danger' }] },
        { id: 'pa-wave', title: 'Drain current and scaled voltage over one cycle', xLabel: 'θ (°)', yLabel: 'A', series: [
          { name: 'Id (A)', x: thd, y: op.id, color: 'green' },
          { name: 'Vds/VDD × Imax', x: thd, y: op.vds.map((v) => (v / vdd) * imax), color: 'accent', dash: true }] },
        { id: 'pa-harm', title: 'Drain current harmonics', xLabel: 'Harmonic order', yLabel: '|In| (A)', xTicks: [[0, 'DC'], [1, '1'], [2, '2'], [3, '3'], [4, '4']],
          series: [{ name: '|In|', x: [0, 1, 2, 3, 4], y: h.map(Math.abs), type: 'bar', barWidth: 0.55, color: 'warn' }] },
        { id: 'pa-eff', title: 'Efficiency, PAE and Pout versus backoff', xLabel: 'Drive backoff (dB)', yLabel: '% / dBm', series: [
          { name: 'η (%)', x: bos, y: sweep.map((s) => s.eta), color: 'green' }, { name: 'PAE (%)', x: bos, y: sweep.map((s) => s.pae), color: 'accent' },
          { name: 'Pout (dBm)', x: bos, y: sweep.map((s) => dBm(s.pout)), color: 'warn', dash: true }], vlines: [{ v: bo, color: 'danger' }] },
      ],
    };
  },
};
