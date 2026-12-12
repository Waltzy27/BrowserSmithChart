/**
 * Tab: amplifier stability, gain and noise circles (port of Python Tab 10).
 * Pozar §12.1–12.3: Rollett K with |Δ|, Edwards–Sinsky μ, MAG/MSG, stability circles (12.13),
 * operating/available gain circles, noise circles (12.30)–(12.32), simultaneous conjugate match (12.38).
 */
import { c, add, sub, mul, div, abs, abs2, conj, scale, sqrt, exp, fromPolar, type Complex } from '../../math/complex';
import { fix, formatRect } from '../../math/units';
import { linspace, nearestIndex } from '../num';
import type { TabDef, Series, Params, Ctx } from '../types';
import { num, str, row, MHz, zToS2, gammaToZ, circlePts, type M2 } from './common';
import { currentNetwork } from './network';

export interface TwoPort { f: number[]; s: M2[]; z0: number; label: string }

/** Small-signal common-source FET with transit-time lag and source inductance. */
export function fetSParams(p: Params, f: number[], z0: number): M2[] {
  const gm = num(p, 'gm'), cgs = num(p, 'cgs'), cgd = num(p, 'cgd'), cds = num(p, 'cds'), rds = num(p, 'rds'), ri = num(p, 'ri'), ls = num(p, 'ls');
  const tau = 2.5e-12;
  return f.map((fi) => {
    const w = 2 * Math.PI * fi;
    const ygs = div(c(1), add(c(ri), div(c(1), c(0, w * cgs))));
    const ygd = c(0, w * cgd), yds = c(1 / rds, w * cds);
    const gme = div(scale(exp(c(0, -w * tau)), gm), c(1, w * cgs * ri));
    const Y: M2 = [add(ygs, ygd), scale(ygd, -1), sub(gme, ygd), add(yds, ygd)];
    const det = sub(mul(Y[0], Y[3]), mul(Y[1], Y[2]));
    let Z: M2 = [div(Y[3], det), div(scale(Y[1], -1), det), div(scale(Y[2], -1), det), div(Y[0], det)];
    if (ls > 0) { const zs = c(0, w * ls); Z = [add(Z[0], zs), add(Z[1], zs), add(Z[2], zs), add(Z[3], zs)]; }
    return zToS2(Z, z0);
  });
}

export interface StabMetrics { K: number; delta: Complex; mu: number; muP: number; magDb: number; msgDb: number; s21Db: number; uncond: boolean }
export function stabMetrics([s11, s12, s21, s22]: M2): StabMetrics {
  const delta = sub(mul(s11, s22), mul(s12, s21)), ad = abs(delta), p = abs(mul(s12, s21));
  const K = (1 - abs2(s11) - abs2(s22) + ad * ad) / Math.max(2 * p, 1e-12);
  const mu = (1 - abs2(s11)) / Math.max(abs(sub(s22, mul(delta, conj(s11)))) + p, 1e-12);
  const muP = (1 - abs2(s22)) / Math.max(abs(sub(s11, mul(delta, conj(s22)))) + p, 1e-12);
  const r = abs(s21) / Math.max(abs(s12), 1e-12);
  const uncond = K > 1 && ad < 1;
  const mag = uncond ? r * (K - Math.sqrt(Math.max(K * K - 1, 0))) : r;
  return { K, delta, mu, muP, magDb: 10 * Math.log10(Math.max(mag, 1e-12)), msgDb: 10 * Math.log10(Math.max(r, 1e-12)), s21Db: 20 * Math.log10(Math.max(abs(s21), 1e-12)), uncond };
}

export interface Circles { cs: Complex; rs: number; cl: Complex; rl: number; gms: Complex | null; gml: Complex | null; C1: Complex; C2: Complex }
export function circles(s: M2): Circles {
  const [s11, s12, s21, s22] = s, m = stabMetrics(s), ad = abs(m.delta);
  const C1 = sub(s11, mul(m.delta, conj(s22))), C2 = sub(s22, mul(m.delta, conj(s11)));
  const B1 = 1 + abs2(s11) - abs2(s22) - ad * ad, B2 = 1 + abs2(s22) - abs2(s11) - ad * ad;
  const ds = abs2(s11) - ad * ad, dl = abs2(s22) - ad * ad, p = abs(mul(s12, s21));
  const sd = (v: number) => (Math.abs(v) > 1e-12 ? v : 1e-12);
  let gms: Complex | null = null, gml: Complex | null = null;
  if (m.uncond && abs(C1) > 1e-12 && abs(C2) > 1e-12) {
    const d1 = Math.sqrt(Math.max(B1 * B1 - 4 * abs2(C1), 0)), d2 = Math.sqrt(Math.max(B2 * B2 - 4 * abs2(C2), 0));
    gms = div(c(B1 > 0 ? B1 - d1 : B1 + d1), scale(C1, 2));
    gml = div(c(B2 > 0 ? B2 - d2 : B2 + d2), scale(C2, 2));
  }
  return { cs: scale(conj(C1), 1 / sd(ds)), rs: p / Math.max(Math.abs(ds), 1e-12), cl: scale(conj(C2), 1 / sd(dl)), rl: p / Math.max(Math.abs(dl), 1e-12), gms, gml, C1, C2 };
}

/** Constant gain circle: available (source plane, uses S11/C1) or operating (load plane, S22/C2). */
export function gainCircle(s: M2, gDb: number, plane: 'source' | 'load'): { c: Complex; r: number } | null {
  const [s11, s12, s21, s22] = s, m = stabMetrics(s), ad = abs(m.delta), p = abs(mul(s12, s21));
  const g = 10 ** (gDb / 10) / Math.max(abs2(s21), 1e-12);
  const ra = 1 - 2 * m.K * p * g + p * p * g * g;
  if (ra < 0) return null;
  const cc = circles(s);
  const den = 1 + g * ((plane === 'source' ? abs2(s11) : abs2(s22)) - ad * ad);
  if (Math.abs(den) < 1e-12) return null;
  return { c: scale(conj(plane === 'source' ? cc.C1 : cc.C2), g / den), r: Math.sqrt(ra) / Math.abs(den) };
}

/** Noise-figure circle, Pozar (12.30)–(12.32). Returns null if F < Fmin. */
export function noiseCircle(fminDb: number, fDb: number, rn: number, gopt: Complex, z0: number): { c: Complex; r: number; N: number } | null {
  const fm = 10 ** (fminDb / 10), ft = 10 ** (fDb / 10);
  if (ft < fm) return null;
  const N = ((ft - fm) / ((4 * rn) / z0)) * abs2(add(c(1), gopt));
  return { c: scale(gopt, 1 / (1 + N)), r: Math.sqrt(Math.max(N * (N + 1 - abs2(gopt)), 0)) / (1 + N), N };
}

export const circleSeries = (name: string, cen: Complex, r: number, color: string, dash = false): Series => ({ name, ...circlePts(cen.re, cen.im, r), color, dash });

export function ampDevice(p: Params, ctx: Ctx): TwoPort | string {
  if (str(p, 'src') === 'network') {
    const n = currentNetwork(ctx.paramsOf('network'), ctx);
    if (n.ports !== 2) return 'The Network tab holds a one-port (.s1p); a two-port is needed for stability analysis.';
    return { f: n.f, s: n.s, z0: n.z0, label: `Network tab: ${n.name}` };
  }
  const f = linspace(100e6, 12e9, 300);
  return { f, s: fetSParams(p, f, 50), z0: 50, label: 'Built-in FET model' };
}

export const FET_FIELDS = [
  { kind: 'num', key: 'gm', label: 'Transconductance gm', unit: 'S', def: 85e-3, eng: true, min: 1e-6 },
  { kind: 'num', key: 'cgs', label: 'Cgs', unit: 'F', def: 0.45e-12, eng: true, min: 1e-16 },
  { kind: 'num', key: 'cgd', label: 'Cgd', unit: 'F', def: 0.06e-12, eng: true, min: 1e-17 },
  { kind: 'num', key: 'cds', label: 'Cds', unit: 'F', def: 0.14e-12, eng: true, min: 1e-17 },
  { kind: 'num', key: 'rds', label: 'Rds', unit: 'Ω', def: 220, min: 0.1 },
  { kind: 'num', key: 'ri', label: 'Ri', unit: 'Ω', def: 3.5, min: 0.01 },
  { kind: 'num', key: 'ls', label: 'Source Ls', unit: 'H', def: 0.15e-9, eng: true, min: 0 },
] as const;

export const ampTab: TabDef = {
  id: 'amp', label: 'Amp Stability', title: 'Amplifier stability, gain & noise circles',
  intro: 'Rollett K, |Δ|, μ, MAG/MSG versus frequency and Smith-chart stability, gain and noise circles at the app-wide design frequency f0. The device is the built-in FET model or the Network tab two-port.',
  groups: [
    { title: 'Device', fields: [
      { kind: 'select', key: 'src', label: 'S-parameter source', def: 'fet', options: [['fet', 'Built-in FET model'], ['network', 'Network tab two-port']] },
      ...FET_FIELDS.map((f) => ({ ...f, showIf: (p: Params) => p.src !== 'network' })),
    ] },
    { title: 'Design', fields: [
      { kind: 'num', key: 'f0', label: 'Design frequency f0', unit: 'Hz', def: 2.4e9, eng: true, shared: 'f0', min: 1 },
      { kind: 'select', key: 'plane', label: 'Smith chart plane', def: 'source', options: [['source', 'Source Γs: stability, Ga, noise'], ['load', 'Load ΓL: stability, Gp']] },
      { kind: 'num', key: 'gt', label: 'Gain circle', unit: 'dB', def: 14 },
      { kind: 'num', key: 'fmin', label: 'Device Fmin', unit: 'dB', def: 0.8, min: 0 },
      { kind: 'num', key: 'rn', label: 'Noise resistance Rn', unit: 'Ω', def: 12, min: 1e-3 },
      { kind: 'num', key: 'gom', label: '|Γopt|', def: 0.55, min: 0, max: 0.999 },
      { kind: 'num', key: 'goa', label: '∠Γopt', unit: '°', def: 45 },
      { kind: 'num', key: 'nft', label: 'Noise circle F', unit: 'dB', def: 1.4, min: 0 },
    ] },
  ],
  compute(p, ctx) {
    const d = ampDevice(p, ctx);
    if (typeof d === 'string') return { sections: [], plots: [], error: d };
    if (Math.max(...d.s.map((s) => abs(s[2]))) < 1e-12) return { sections: [], plots: [], error: 'No transmission (S21 = 0): select a valid two-port.' };
    if (d.s.some((s) => abs(mul(s[1], s[2])) < 1e-12)) return { sections: [], plots: [], error: 'Unilateral or degenerate S12·S21: finite K/MAG circle analysis does not apply. Use unilateral gain design.' };
    const ms = d.s.map(stabMetrics), fM = d.f.map((f) => f / 1e6);
    const i = nearestIndex(d.f, ctx.f0), s = d.s[i], m = ms[i], cc = circles(s), ad = abs(m.delta);
    const warnings: string[] = [];
    if (ctx.f0 < d.f[0] || ctx.f0 > d.f[d.f.length - 1]) warnings.push(`f0 is outside the device data; using the nearest point ${MHz(d.f[i], 1)}.`);
    const sm: Series[] = [];
    let note = '';
    const plane = str(p, 'plane') as 'source' | 'load';
    if (plane === 'source') sm.push(circleSeries('Source stability circle', cc.cs, cc.rs, 'danger', true));
    else sm.push(circleSeries('Load stability circle', cc.cl, cc.rl, 'danger', true));
    const gc = gainCircle(s, num(p, 'gt'), plane);
    if (gc) sm.push(circleSeries(`${plane === 'source' ? 'Ga' : 'Gp'} = ${fix(num(p, 'gt'), 1)} dB`, gc.c, gc.r, 'green'));
    else note = 'No real gain circle exists for this target gain.';
    if (plane === 'source') {
      const gopt = fromPolar(num(p, 'gom'), (num(p, 'goa') * Math.PI) / 180);
      const nc = noiseCircle(num(p, 'fmin'), num(p, 'nft'), num(p, 'rn'), gopt, d.z0);
      if (!nc) return { sections: [], plots: [], error: 'The noise-circle target is below Fmin, which is impossible for these noise parameters.' };
      sm.push(circleSeries(`F = ${fix(num(p, 'nft'), 2)} dB`, nc.c, nc.r, 'accent'));
      sm.push({ name: 'Γopt', x: [gopt.re], y: [gopt.im], type: 'scatter', size: 5, color: 'accent' });
      if (cc.gms) sm.push({ name: 'Γms', x: [cc.gms.re], y: [cc.gms.im], type: 'scatter', size: 5, color: 'green' });
    } else if (cc.gml) sm.push({ name: 'ΓmL', x: [cc.gml.re], y: [cc.gml.im], type: 'scatter', size: 5, color: 'green' });
    const zr = (g: Complex | null) => { const z = g && gammaToZ(g, d.z0); return z ? formatRect(z, 1, 'Ω') : '∞'; };
    const rows = [
      row('Stability', m.uncond ? 'Unconditionally stable' : 'Potentially unstable: check circles', m.uncond ? 'ok' : 'bad'),
      row('K / |Δ| / μ', `${fix(m.K, 3)} / ${fix(ad, 3)} / ${fix(m.mu, 3)}`, 'strong'),
      row(`${m.uncond ? 'MAG' : 'MSG'} / |S21|²`, `${fix(m.magDb, 2)} dB / ${fix(m.s21Db, 2)} dB`),
      row('Smith origin', `Γs = 0 ${abs(s[3]) < 1 ? 'stable' : 'unstable'}, ΓL = 0 ${abs(s[0]) < 1 ? 'stable' : 'unstable'}`),
      ...(cc.gms && cc.gml ? [
        row('Γms (conjugate match)', `${fix(abs(cc.gms), 3)} ∠ ${fix((Math.atan2(cc.gms.im, cc.gms.re) * 180) / Math.PI, 1)}° (Zms ${zr(cc.gms)})`),
        row('ΓmL (conjugate match)', `${fix(abs(cc.gml), 3)} ∠ ${fix((Math.atan2(cc.gml.im, cc.gml.re) * 180) / Math.PI, 1)}° (ZmL ${zr(cc.gml)})`)]
        : [row('Simultaneous conjugate match', 'N/A: not unconditionally stable; use gain and stability circles')]),
    ];
    void sqrt;
    return {
      sections: [{ title: `Amplifier @ ${MHz(d.f[i], 1)} (${d.label})`, rows }],
      notes: note ? [note] : [], warnings,
      plots: [
        { id: 'amp-smith', title: `Smith chart (${plane} plane)`, kind: 'smith', series: sm },
        { id: 'amp-stab', title: 'Stability factors K, μ and |Δ|', xLabel: 'Frequency (MHz)', yLabel: 'factor', yRange: [-0.2, 3], series: [
          { name: 'Rollett K', x: fM, y: ms.map((v) => Math.max(-2, Math.min(6, v.K))), color: 'green' },
          { name: 'μ', x: fM, y: ms.map((v) => Math.max(-1, Math.min(6, v.mu))), color: 'accent' },
          { name: '|Δ|', x: fM, y: ms.map((v) => abs(v.delta)), color: 'warn', dash: true }],
          hlines: [{ v: 1, color: 'danger' }], vlines: [{ v: d.f[i] / 1e6, color: 'text-muted' }] },
        { id: 'amp-gain', title: 'MAG/MSG and |S21|²', xLabel: 'Frequency (MHz)', yLabel: 'dB', series: [
          { name: 'MAG / MSG', x: fM, y: ms.map((v) => v.magDb), color: 'green' }, { name: '|S21|²', x: fM, y: ms.map((v) => v.s21Db), color: 'accent' }],
          vlines: [{ v: d.f[i] / 1e6, color: 'text-muted' }] },
      ],
    };
  },
};
