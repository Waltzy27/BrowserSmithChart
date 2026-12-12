/**
 * Tab: substrates & transmission lines (port of Python Tab 3).
 * Microstrip uses the LineCalc engine (Hammerstad–Jensen + Kirschning–Jansen dispersion).
 * Stripline: Pozar (3.179)/(3.180) with ground spacing b = 2h + t (strip centred, h of
 * dielectric each side); conductor loss Pozar (3.181). CPW (no backing, finite substrate h):
 * conformal mapping, Simons "Coplanar Waveguide Circuits" eqs. 2.29–2.31.
 */
import { fix, formatEngineering } from '../../math/units';
import { C0, MU0, ellipk, ellipkm1, linspace } from '../num';
import { analyzeMicrostrip, NP_TO_DB, surfaceResistance, substrateError, type Substrate } from '../../tl/microstrip';
import { synthesizeWidth, brent } from '../../tl/synth';
import type { TabDef, Params, Row } from '../types';
import { num, str, row } from './common';

export type LineKind = 'microstrip' | 'stripline' | 'cpw';
export interface LineMetrics { z0: number; eeff: number; vp: number; lambdaG: number; alphaC: number; alphaD: number; notes: string[] }

/** Dielectric attenuation (Np/m) with filling factor, Pozar (3.30)/(3.198). */
const alphaDiel = (f: number, er: number, eeff: number, tanD: number): number =>
  er > 1 ? ((2 * Math.PI * f) / C0) * er * (eeff - 1) * tanD / (2 * Math.sqrt(eeff) * (er - 1)) : 0;

export function stripline(W: number, s: Substrate, f: number): LineMetrics | string {
  const b = 2 * s.h + s.t, t = s.t, er = s.er;
  const wb = W / b;
  const we = wb >= 0.35 ? wb : wb - (0.35 - wb) ** 2;
  const z0 = (30 * Math.PI / Math.sqrt(er)) / (we + 0.441);
  const eeff = er, vp = C0 / Math.sqrt(er), lambdaG = vp / f;
  const Rs = surfaceResistance(f, s.sigma);
  const notes: string[] = [];
  let alphaC: number;
  if (t <= 0) { alphaC = NaN; notes.push('Stripline conductor loss (Pozar 3.181) needs t > 0.'); }
  else if (Math.sqrt(er) * z0 < 120) {
    const A = 1 + (2 * W) / (b - t) + (1 / Math.PI) * ((b + t) / (b - t)) * Math.log((2 * b - t) / t);
    alphaC = (2.7e-3 * Rs * er * z0) / (30 * Math.PI * (b - t)) * A;
  } else {
    const B = 1 + (b / (0.5 * W + 0.7 * t)) * (0.5 + (0.414 * t) / W + (1 / (2 * Math.PI)) * Math.log((4 * Math.PI * W) / t));
    alphaC = ((0.16 * Rs) / (z0 * b)) * B;
  }
  notes.push('Z0 from Pozar (3.179) assumes a zero-thickness strip; b = 2h + t is the ground-plane spacing.');
  return { z0, eeff, vp, lambdaG, alphaC, alphaD: ((2 * Math.PI * f) / C0) * Math.sqrt(er) * s.tanD / 2, notes };
}

export function cpw(W: number, S: number, s: Substrate, f: number): LineMetrics | string {
  if (!(S > 0)) return 'CPW gap S must be greater than zero.';
  const k0 = W / (W + 2 * S), m0 = k0 * k0;
  const a = (Math.PI * W) / (4 * s.h), bb = (Math.PI * (W + 2 * S)) / (4 * s.h);
  // k1 = sinh(a)/sinh(b), written with expm1 so it stays accurate for thick substrates
  const k1 = Math.exp(a - bb) * (-Math.expm1(-2 * a)) / (-Math.expm1(-2 * bb));
  const m1 = Math.min(Math.max(k1 * k1, 1e-300), 1 - 1e-14);
  const r0 = ellipk(m0) / ellipkm1(m0); // K(k0)/K(k0')
  const r1 = ellipk(m1) / ellipkm1(m1);
  const eeff = 1 + 0.5 * (s.er - 1) * r1 / r0;
  const z0 = (30 * Math.PI / Math.sqrt(eeff)) / r0;
  const vp = C0 / Math.sqrt(eeff), lambdaG = vp / f;
  const Rs = surfaceResistance(f, s.sigma);
  return { z0, eeff, vp, lambdaG, alphaC: Rs / (z0 * W), alphaD: alphaDiel(f, s.er, eeff, s.tanD),
    notes: ['CPW conductor loss uses the simple Rs/(Z0·W) estimate (current-crowding at the slot edges is not modelled): treat it as approximate.'] };
}

export function lineMetrics(kind: LineKind, W: number, S: number, s: Substrate, f: number): LineMetrics | string {
  const se = substrateError(s);
  if (se) return se;
  if (!(W > 0)) return 'Trace width W must be greater than zero.';
  if (!(f > 0)) return 'Frequency must be greater than zero.';
  if (kind === 'microstrip') {
    const a = analyzeMicrostrip(W, s, f);
    if (!a.ok) return a.error;
    return { z0: a.z0, eeff: a.eeff, vp: C0 / Math.sqrt(a.eeff), lambdaG: a.lambdaG, alphaC: a.alphaC, alphaD: a.alphaD, notes: a.warnings.map((w) => w.message) };
  }
  return kind === 'stripline' ? stripline(W, s, f) : cpw(W, S, s, f);
}

/** Width giving Z0 = target for any line kind (searches ln W over 1e-3·h … 100·h). */
export function synthWidth(kind: LineKind, z0t: number, S: number, s: Substrate, f: number): number | string {
  if (kind === 'microstrip') { const r = synthesizeWidth(z0t, s, f); return r.ok ? r.W : r.error; }
  const z = (lw: number) => { const m = lineMetrics(kind, Math.exp(lw), S, s, f); return typeof m === 'string' ? NaN : m.z0 - z0t; };
  const lo = Math.log(1e-3 * s.h), hi = Math.log(100 * s.h);
  const za = z(lo), zb = z(hi);
  if (!(za * zb < 0)) return `No width between ${formatEngineering(Math.exp(lo), 'm', 3)} and ${formatEngineering(Math.exp(hi), 'm', 3)} gives ${z0t} Ω (range ${fix(zb + z0t, 1)}–${fix(za + z0t, 1)} Ω).`;
  const r = brent(z, lo, hi, 1e-13);
  return r === null ? 'Width search did not converge.' : Math.exp(r);
}

const KIND_LABEL: Record<LineKind, string> = { microstrip: 'Microstrip', stripline: 'Symmetric stripline', cpw: 'Coplanar waveguide (CPW)' };

export const tlinesTab: TabDef = {
  id: 'tlines', label: 'T-Lines', title: 'Substrates & transmission lines',
  intro: 'Microstrip, symmetric stripline and coplanar waveguide on the shared LineCalc stackup. Frequency is the app-wide f0; the synthesis target is the app-wide Z0.',
  usesStackup: true,
  groups: [
    { title: 'Line', fields: [
      { kind: 'select', key: 'kind', label: 'Topology', def: 'microstrip', options: [['microstrip', 'Microstrip'], ['stripline', 'Symmetric stripline'], ['cpw', 'Coplanar waveguide (CPW)']] },
      { kind: 'num', key: 'W', label: 'Trace width W', unit: 'm', def: 1.1e-3, eng: true, min: 1e-7 },
      { kind: 'num', key: 'S', label: 'CPW gap S', unit: 'm', def: 0.25e-3, eng: true, min: 1e-7, showIf: (p) => p.kind === 'cpw' },
      { kind: 'num', key: 'L', label: 'Physical length L', unit: 'm', def: 25e-3, eng: true, min: 0 },
      { kind: 'num', key: 'f0', label: 'Frequency f0', unit: 'Hz', def: 2.45e9, eng: true, shared: 'f0', min: 1 },
    ] },
    { title: 'Synthesis', fields: [
      { kind: 'num', key: 'Z0', label: 'Target Z0', unit: 'Ω', def: 50, shared: 'Z0', min: 0.1 },
      { kind: 'num', key: 'deg', label: 'Target electrical length', unit: '°', def: 90, min: 0 },
    ], note: 'Synthesize solves W for the target Z0 exactly (root-finding), then L for the target angle.' },
  ],
  actions: [
    { label: 'Synthesize W & L', run: (p, ctx) => {
      const kind = str(p, 'kind') as LineKind, S = num(p, 'S');
      const W = synthWidth(kind, ctx.Z0, S, ctx.stackup, ctx.f0);
      if (typeof W === 'string') return { error: W };
      const m = lineMetrics(kind, W, S, ctx.stackup, ctx.f0);
      if (typeof m === 'string') return { error: m };
      return { params: { W, L: m.lambdaG * num(p, 'deg') / 360 }, message: `W = ${formatEngineering(W, 'm', 5)}` };
    } },
  ],
  compute(p: Params, ctx) {
    const kind = str(p, 'kind') as LineKind, W = num(p, 'W'), S = num(p, 'S'), L = num(p, 'L'), f = ctx.f0, s = ctx.stackup;
    const m = lineMetrics(kind, W, S, s, f);
    if (typeof m === 'string') return { sections: [], plots: [], error: m };
    const lossC = m.alphaC * L * NP_TO_DB, lossD = m.alphaD * L * NP_TO_DB;
    const rows: Row[] = [
      row('Characteristic Z0', `${fix(m.z0, 2)} Ω`, 'strong'),
      row('Effective ε_eff', fix(m.eeff, 4)),
      row('Phase velocity', `${fix(m.vp / C0, 4)} c`),
      row('Guide wavelength λg', formatEngineering(m.lambdaG, 'm', 5)),
      row('Electrical length', `${fix((360 * L) / m.lambdaG, 2)}°`),
      row('Propagation delay', formatEngineering(L / m.vp, 's', 5)),
      row('Conductor loss αc', Number.isFinite(m.alphaC) ? `${fix(m.alphaC * NP_TO_DB, 3)} dB/m` : '—'),
      row('Dielectric loss αd', `${fix(m.alphaD * NP_TO_DB, 3)} dB/m`),
      row('Line insertion loss', Number.isFinite(lossC) ? `${fix(lossC + lossD, 4)} dB` : `${fix(lossD, 4)} dB (dielectric only)`),
      row("Inductance L'", formatEngineering(m.z0 / m.vp, 'H/m', 5)),
      row("Capacitance C'", formatEngineering(1 / (m.z0 * m.vp), 'F/m', 5)),
    ];
    const ws = linspace(Math.min(0.05 * s.h, W / 2), Math.max(10 * s.h, 2.5 * W), 160);
    const zs = ws.map((w) => { const r = lineMetrics(kind, w, S, s, f); return typeof r === 'string' ? NaN : r.z0; });
    const fs = linspace(Math.max(f / 100, 10e6), Math.max(6e9, 2 * f), 160);
    const ls = fs.map((fi) => { const r = lineMetrics(kind, W, S, s, fi); return typeof r === 'string' ? NaN : ((Number.isFinite(r.alphaC) ? r.alphaC : 0) + r.alphaD) * L * NP_TO_DB; });
    void MU0;
    return {
      sections: [{ title: `${KIND_LABEL[kind]} @ ${formatEngineering(f, 'Hz', 5)}`, rows }],
      notes: [...m.notes],
      plots: [
        { id: 'tl-z0', title: 'Z0 vs trace width', xLabel: 'W (mm)', yLabel: 'Z0 (Ω)', series: [
          { name: 'Z0', x: ws.map((v) => v * 1e3), y: zs, color: 'accent' },
          { name: 'Design point', x: [W * 1e3], y: [m.z0], type: 'scatter', size: 5, color: 'danger' }],
          hlines: [{ v: ctx.Z0, color: 'text-muted', label: `target ${ctx.Z0} Ω` }] },
        { id: 'tl-loss', title: 'Line insertion loss vs frequency', xLabel: 'Frequency (MHz)', yLabel: 'dB', series: [
          { name: 'Total loss', x: fs.map((v) => v / 1e6), y: ls, color: 'warn' }], vlines: [{ v: f / 1e6, color: 'text-muted' }] },
      ],
    };
  },
};
