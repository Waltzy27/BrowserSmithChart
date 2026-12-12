/**
 * Tab: memoryless behavioural nonlinearity, two-tone IMD and AM-PM (port of Python Tab 15).
 * Complex-baseband cubic (calibrated so IM3 and fundamental meet at the target OIP3), Rapp SSPA and
 * Saleh TWTA models; two-tone products measured by a coherent 2048-point FFT, IP3 extracted from
 * validated 1:1 and 3:1 small-signal slopes.
 */
import { fix } from '../../math/units';
import { linspace, fft, polyfit1, brentq, mean } from '../num';
import type { TabDef } from '../types';
import { num, str, row } from './common';

export type NlModel = 'cubic' | 'rapp' | 'saleh';
export interface NlPar { model: NlModel; gv: number; vsat: number; voip3: number; p: number; ampm: number }

/** Envelope AM-AM/AM-PM: returns output [re, im] for a complex input sample. */
export function nlApply(re: number, im: number, q: NlPar): [number, number] {
  const r = Math.hypot(re, im), ang = Math.atan2(im, re), am = (q.ampm * Math.PI) / 180;
  let g: number, phi: number;
  if (q.model === 'cubic') {
    const c3 = q.gv ** 3 / Math.max(q.voip3 ** 2, 1e-12), rt = Math.sqrt(q.gv / Math.max(3 * c3, 1e-18)), re2 = Math.min(r, rt);
    g = q.gv * re2 - c3 * re2 ** 3; phi = am * (re2 / Math.max(rt, 1e-12)) ** 2;
  } else if (q.model === 'rapp') {
    const vl = q.gv * r, vs = Math.max(q.vsat, 1e-12);
    g = vl / (1 + (vl / vs) ** (2 * q.p)) ** (1 / (2 * q.p)); const u = (vl / vs) ** 2; phi = am * (u / (1 + u));
  } else {
    const b = (q.gv / Math.max(2 * q.vsat, 1e-12)) ** 2;
    g = (q.gv * r) / (1 + b * r * r); phi = (2 * am * b * r * r) / (1 + b * r * r);
  }
  return [g * Math.cos(ang + phi), g * Math.sin(ang + phi)];
}

const Z0 = 50, N = 2048, K0 = 16;
const vpk = (dbm: number) => Math.sqrt(2 * Z0 * 10 ** ((dbm - 30) / 10));
const dbmOf = (v: number) => 10 * Math.log10(Math.max(((v * v) / (2 * Z0)) * 1000, 1e-22));

/** Two tones at ±K0 bins; returns per-tone fundamental, IM3, IM5 (dBm) and the full bin spectrum. */
export function twoTone(pinDbm: number, q: NlPar) {
  const a = vpk(pinDbm), re: number[] = [], im: number[] = [];
  for (let n = 0; n < N; n++) { const [y0, y1] = nlApply(2 * a * Math.cos((2 * Math.PI * K0 * n) / N), 0, q); re.push(y0); im.push(y1); }
  const Y = fft(re, im);
  const P = Y.re.map((x, i) => 10 * Math.log10(Math.max((((x / N) ** 2 + (Y.im[i] / N) ** 2) / (2 * Z0)) * 1000, 1e-22)));
  const pair = (k: number) => 0.5 * (P[k] + P[N - k]);
  return { fund: pair(K0), im3: pair(3 * K0), im5: pair(5 * K0), P };
}

export function nonlinear(pr: Record<string, number | string | boolean>) {
  const g0 = num(pr, 'g0');
  const q: NlPar = { model: str(pr, 'model') as NlModel, gv: 10 ** (g0 / 20), vsat: vpk(num(pr, 'psat')), voip3: vpk(num(pr, 'oip3')), p: num(pr, 'rp'), ampm: num(pr, 'ampm') };
  const pin = num(pr, 'pin'), flr = num(pr, 'floor');
  const pin1 = linspace(-40, 35, 301);
  const y1 = pin1.map((p) => nlApply(vpk(p), 0, q));
  const pout1 = y1.map(([a, b]) => dbmOf(Math.hypot(a, b))), gain1 = pout1.map((v, i) => v - pin1[i]), ph1 = y1.map(([a, b]) => (Math.atan2(b, a) * 180) / Math.PI);
  let ip1 = NaN, op1 = NaN;
  const j = gain1.findIndex((g) => g <= g0 - 1);
  if (j > 0) {
    ip1 = brentq((p) => { const [a, b] = nlApply(vpk(p), 0, q); return dbmOf(Math.hypot(a, b)) - p - g0 + 1; }, pin1[j - 1], pin1[j]);
    op1 = ip1 + g0 - 1;
  }
  const op = twoTone(pin, q);
  const centre = Number.isFinite(ip1) ? ip1 : pin;
  const probes = linspace(centre - 35, centre - 25, 7), ms = probes.map((p) => twoTone(p, q));
  const [mf] = polyfit1(probes, ms.map((m) => m.fund)), [mi] = polyfit1(probes, ms.map((m) => m.im3));
  const ints = ms.map((m) => m.fund + 0.5 * (m.fund - m.im3));
  const valid = Math.abs(mf - 1) < 0.05 && Math.abs(mi - 3) < 0.15 && Math.max(...ints) - Math.min(...ints) < 0.75 && Math.min(...ms.map((m) => m.im3)) > -195;
  const oip3 = valid ? mean(ints) : NaN, iip3 = oip3 - g0;
  const sfdr = valid ? (2 / 3) * (oip3 - flr) : NaN;
  const dIip3 = valid ? iip3 : centre + 15;
  const swMin = Math.min(pin - 20, dIip3 - 40), swMax = Math.max(pin + 12, Number.isFinite(ip1) ? ip1 + 10 : pin + 15);
  const sw = linspace(swMin, swMax, 55), sm = sw.map((p) => twoTone(p, q));
  const asym = linspace(swMin, Math.max(swMax, dIip3 + 5), 80);
  return { q, g0, pin, flr, pin1, pout1, gain1, ph1, ip1, op1, op, mf, mi, valid, oip3, iip3, sfdr, sw, sm, asym };
}

const MODELS: Array<[string, string]> = [['cubic', 'Cubic polynomial (OIP3 calibrated, optional AM-PM)'], ['rapp', 'Rapp SSPA'], ['saleh', 'Saleh (TWTA / GaN)']];

export const nonlinearTab: TabDef = {
  id: 'nonlinear', label: 'Nonlinear', title: 'Nonlinear IM3, compression & AM-PM',
  intro: 'Memoryless complex-baseband amplifier models driven by a coherent two-tone FFT. IP3 is extracted only when the measured small-signal slopes are 1:1 and 3:1; otherwise it is reported as unavailable rather than forced.',
  groups: [
    { title: 'Behavioural model', fields: [
      { kind: 'select', key: 'model', label: 'Model', def: 'cubic', options: MODELS },
      { kind: 'num', key: 'g0', label: 'Small-signal gain G0', unit: 'dB', def: 18 },
      { kind: 'num', key: 'oip3', label: 'Target OIP3 (cubic)', unit: 'dBm', def: 35, showIf: (p) => p.model === 'cubic' },
      { kind: 'num', key: 'psat', label: 'Saturated output Psat', unit: 'dBm', def: 28, showIf: (p) => p.model !== 'cubic' },
      { kind: 'num', key: 'rp', label: 'Rapp smoothness p', def: 2, min: 0.1, max: 50, showIf: (p) => p.model === 'rapp' },
      { kind: 'num', key: 'ampm', label: 'Max AM-PM Φmax', unit: '°', def: 12, min: -180, max: 180 },
    ] },
    { title: 'Two-tone test', fields: [
      { kind: 'num', key: 'pin', label: 'Input power per tone', unit: 'dBm', def: -5 },
      { kind: 'num', key: 'df', label: 'Tone spacing Δf', unit: 'Hz', def: 1e6, eng: true, min: 1 },
      { kind: 'num', key: 'floor', label: 'Receiver noise floor', unit: 'dBm', def: -110 },
    ] },
  ],
  compute(p) {
    const r = nonlinear(p), df = num(p, 'df') / 1e6, P = r.op.P;
    const half = 6 * K0, rel = linspace(-half, half, 2 * half + 1).map(Math.round);
    const spec = rel.map((b) => Math.max(P[((b % N) + N) % N], r.flr)), fo = rel.map((b) => b * (df / (2 * K0)));
    const stems = (k: number, name: string, color: string) => ({ name, x: [-(k / 2) * df, (k / 2) * df], y: [Math.max(P[N - k * K0], r.flr), Math.max(P[k * K0], r.flr)], type: 'stem' as const, base: r.flr, color });
    const name = MODELS.find((m) => m[0] === r.q.model)![1].split(' (')[0];
    const p1 = Number.isFinite(r.ip1) ? `${fix(r.ip1, 2)} dBm / ${fix(r.op1, 2)} dBm` : 'not reached in the −40…35 dBm sweep';
    return {
      sections: [{ title: `Two-tone summary (${name})`, rows: [
        row('Operating Pin', `${fix(r.pin, 2)} dBm per tone (total ${fix(r.pin + 3.01, 2)} dBm)`),
        row('Fundamental Pout per tone', `${fix(r.op.fund, 2)} dBm (gain ${fix(r.op.fund - r.pin, 2)} dB)`, 'strong'),
        row('IM3 / IM5 level', `${fix(r.op.im3, 2)} dBm / ${fix(r.op.im5, 2)} dBm`),
        row('C/I3 / C/I5', `${fix(r.op.fund - r.op.im3, 2)} dBc / ${fix(r.op.fund - r.op.im5, 2)} dBc`),
        row('IIP3 / OIP3', r.valid ? `${fix(r.iip3, 2)} dBm / ${fix(r.oip3, 2)} dBm` : 'N/A for the measured slopes', r.valid ? 'strong' : 'warn'),
        row('IP1dB / OP1dB', p1),
        row('IIP3 − IP1dB', r.valid && Number.isFinite(r.ip1) ? `${fix(r.iip3 - r.ip1, 2)} dB (ideal cubic 9.64 dB)` : 'N/A'),
        row('SFDR (2/3 rule)', r.valid ? `${fix(r.sfdr, 2)} dB re ${fix(r.flr, 0)} dBm floor` : 'N/A'),
        row('Measured slopes fund / IM3', `${fix(r.mf, 3)} / ${fix(r.mi, 3)}`),
      ] }],
      notes: [r.valid ? 'Cubic slopes validated; AM-PM contributes to the measured intercept.' : 'OIP3 and SFDR are unavailable: the measured small-signal slopes are not 1 and 3 (or the FFT did not resolve IM3).',
        'Memoryless model: tone spacing only scales the spectrum axis and does not change distortion. The cubic model includes an overdrive limiter at its turnover point; the target OIP3 is the AM-AM value before AM-PM.'],
      plots: [
        { id: 'nl-spec', title: 'Two-tone output spectrum', xLabel: 'Offset from centre (MHz)', yLabel: 'dBm', series: [
          { name: 'Spectrum', x: fo, y: spec, color: 'text-faint', width: 1.2 },
          stems(1, 'Fundamentals', 'green'), stems(3, 'IM3', 'danger'), stems(5, 'IM5', 'warn')] },
        { id: 'nl-ip3', title: 'Intercept curves', xLabel: 'Input power per tone (dBm)', yLabel: 'Output per tone (dBm)', series: [
          { name: 'Fundamental', x: r.sw, y: r.sm.map((m) => m.fund), color: 'green', width: 2.5 },
          { name: 'IM3', x: r.sw, y: r.sm.map((m) => m.im3), color: 'danger', width: 2.5 },
          { name: 'IM5', x: r.sw, y: r.sm.map((m) => m.im5), color: 'warn' },
          { name: '', x: r.asym, y: r.asym.map((x) => x + r.g0), color: 'green', dash: true, width: 1 },
          ...(r.valid ? [{ name: '', x: r.asym, y: r.asym.map((x) => 3 * (x - r.iip3) + r.oip3), color: 'danger', dash: true, width: 1 },
            { name: `IP3 (${fix(r.oip3, 1)} dBm)`, x: [r.iip3], y: [r.oip3], type: 'scatter' as const, size: 6, color: 'text' }] : [])],
          vlines: [{ v: r.pin, color: 'accent' }], yRange: [Math.max(-200, Math.min(...r.sm.map((m) => m.im3))), Math.max(...r.sm.map((m) => m.fund), r.valid ? r.oip3 : -Infinity) + 10] },
        { id: 'nl-amam', title: 'Single-tone AM-AM and gain compression', xLabel: 'Pin (dBm)', yLabel: 'dBm / dB', series: [
          { name: 'Pout (dBm)', x: r.pin1, y: r.pout1, color: 'green', width: 2.5 }, { name: 'Gain (dB)', x: r.pin1, y: r.gain1, color: 'accent' },
          ...(Number.isFinite(r.ip1) ? [{ name: `OP1dB (${fix(r.op1, 1)} dBm)`, x: [r.ip1], y: [r.op1], type: 'scatter' as const, size: 5, color: 'danger' }] : [])],
          vlines: Number.isFinite(r.ip1) ? [{ v: r.ip1, color: 'danger' }] : [] },
        { id: 'nl-ampm', title: 'AM-PM and two-tone C/I3', xLabel: 'Pin (dBm)', yLabel: '° / dBc', series: [
          { name: 'AM-PM (°)', x: r.pin1, y: r.ph1, color: 'violet', width: 2.5 },
          { name: 'C/I3 (dBc)', x: r.sw, y: r.sm.map((m) => Math.max(0, Math.min(120, m.fund - m.im3))), color: 'warn', dash: true }], vlines: [{ v: r.pin, color: 'accent' }] },
      ],
    };
  },
};
