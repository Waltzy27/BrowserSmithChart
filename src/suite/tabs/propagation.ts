/** Tab: link budget, two-ray ground reflection and knife-edge diffraction (port of Python Tab 4). */
import { c, add, sub, mul, div, sqrt, abs, exp, type Complex } from '../../math/complex';
import { fix } from '../../math/units';
import { C0, EPS0, linspace, fresnel } from '../num';
import type { TabDef } from '../types';
import { num, str, row } from './common';

const RE = 6371000;

/** Fresnel–Kirchhoff knife-edge loss (dB, ≥ 0) for diffraction parameter v (ITU-R P.526 J(v) exact form). */
export function knifeEdgeLoss(v: number): number {
  const { S, C } = fresnel(v);
  const F = Math.SQRT1_2 * Math.hypot(0.5 - C, 0.5 - S); // |E/E0|
  return Math.max(0, -20 * Math.log10(Math.max(F, 1e-12)));
}

/** Plane-wave ground reflection coefficient at grazing angle ψ (complex εr = εr − jσ/ωε0). */
export function groundGamma(er: number, sigma: number, f: number, sinPsi: number, cosPsi: number, vertical: boolean): Complex {
  const ec = c(er, -sigma / (2 * Math.PI * f * EPS0));
  const root = sqrt(sub(ec, c(cosPsi * cosPsi)));
  return vertical
    ? div(sub(mul(ec, c(sinPsi)), root), add(mul(ec, c(sinPsi)), root))
    : div(sub(c(sinPsi), root), add(c(sinPsi), root));
}

export const propagationTab: TabDef = {
  id: 'propagation', label: 'Propagation', title: 'Propagation, two-ray & knife-edge',
  intro: 'Free-space and flat-earth two-ray path loss with a complex-permittivity ground, radio horizon, first Fresnel zone and single knife-edge diffraction. This system tab keeps its own link frequency.',
  groups: [
    { title: 'Link', fields: [
      { kind: 'num', key: 'f', label: 'Frequency', unit: 'Hz', def: 915e6, eng: true, min: 1e3 },
      { kind: 'num', key: 'd', label: 'Total distance', unit: 'km', def: 10, min: 0.05 },
      { kind: 'num', key: 'ptx', label: 'Tx power', unit: 'dBm', def: 30 },
      { kind: 'num', key: 'gtx', label: 'Tx antenna gain', unit: 'dBi', def: 12 },
      { kind: 'num', key: 'grx', label: 'Rx antenna gain', unit: 'dBi', def: 6 },
      { kind: 'num', key: 'dish', label: 'Reference dish diameter', unit: 'm', def: 1.2, min: 0.001 },
    ] },
    { title: 'Ground reflection', fields: [
      { kind: 'num', key: 'ht', label: 'Tx height', unit: 'm', def: 35, min: 0.01 },
      { kind: 'num', key: 'hr', label: 'Rx height', unit: 'm', def: 10, min: 0.01 },
      { kind: 'num', key: 'ger', label: 'Ground εr', def: 15, min: 1 },
      { kind: 'num', key: 'gsig', label: 'Ground σ', unit: 'S/m', def: 0.005, min: 0 },
      { kind: 'select', key: 'pol', label: 'Polarization', def: 'V', options: [['V', 'Vertical'], ['H', 'Horizontal']] },
    ] },
    { title: 'Knife-edge obstacle', fields: [
      { kind: 'num', key: 'd1', label: 'Obstacle distance d1', unit: 'km', def: 4, min: 0.001 },
      { kind: 'num', key: 'hobs', label: 'Obstacle height', unit: 'm', def: 32 },
      { kind: 'num', key: 'k', label: 'Earth k-factor', def: 1.333, min: 0.1 },
    ] },
  ],
  compute(p) {
    const f = num(p, 'f'), lam = C0 / f, dKm = num(p, 'd'), D = dKm * 1000;
    const ptx = num(p, 'ptx'), gtx = num(p, 'gtx'), grx = num(p, 'grx'), dish = num(p, 'dish');
    const ht = num(p, 'ht'), hr = num(p, 'hr'), vert = str(p, 'pol') === 'V', k = num(p, 'k');
    const warnings: string[] = [];
    let d1Km = num(p, 'd1');
    if (d1Km >= dKm - 0.01) { d1Km = dKm - 0.01; warnings.push(`Obstacle distance clamped to ${fix(d1Km, 2)} km (must lie inside the link).`); }
    const d2Km = Math.max(0.01, dKm - d1Km);
    const dishG = 10 * Math.log10(Math.max(0.6 * (Math.PI * dish / lam) ** 2, 1e-6));
    const hpbw = 70 * lam / dish;
    const dm = linspace(Math.min(20, D), D, 600);
    const horizon = Math.sqrt(2 * RE * k * ht) + Math.sqrt(2 * RE * k * hr);
    const fspl: number[] = [], tr: number[] = [];
    for (const d of dm) {
      const rd = Math.hypot(d, ht - hr), rr = Math.hypot(d, ht + hr);
      const g = groundGamma(num(p, 'ger'), num(p, 'gsig'), f, (ht + hr) / rr, d / rr, vert);
      const dphi = (2 * Math.PI / lam) * (rr - rd);
      const e = abs(add(c(1 / rd), mul(g, scaleC(exp(c(0, -dphi)), 1 / rr))));
      tr.push(-20 * Math.log10(Math.max((lam / (4 * Math.PI)) * e, 1e-18)));
      fspl.push(20 * Math.log10(4 * Math.PI * rd / lam));
    }
    const prxF = fspl.map((v) => ptx + gtx + grx - v);
    const prxT = tr.map((v, i) => (dm[i] <= horizon ? ptx + gtx + grx - v : NaN));
    const d1 = d1Km * 1000, d2 = d2Km * 1000, Rk = RE * k;
    const bulge = (d1 * d2) / (2 * Rk);
    const los = ht + (hr - ht) * (d1 / D);
    const hdiff = num(p, 'hobs') + bulge - los;
    const f1 = Math.sqrt(lam * d1 * d2 / (d1 + d2));
    const v = hdiff * Math.sqrt((2 / lam) * ((d1 + d2) / (d1 * d2)));
    const ke = knifeEdgeLoss(v);
    const n = fspl.length - 1;
    const xk = linspace(0.01, dKm - 0.01, 300), xm = xk.map((x) => x * 1000);
    const bc = xm.map((x) => (x * (D - x)) / (2 * Rk));
    const lc = xm.map((x) => ht + (hr - ht) * (x / D));
    const fe = xm.map((x) => Math.sqrt(lam * x * (D - x) / D));
    const bAt = (d1 * (D - d1)) / (2 * Rk);
    return {
      sections: [{ title: 'Link summary', rows: [
        row('Wavelength λ', `${fix(lam * 100, 2)} cm`),
        row('Reference dish gain (η = 60 %)', `${fix(dishG, 2)} dBi (HPBW ≈ ${fix(hpbw, 2)}°)`),
        row(`FSPL @ ${fix(dKm, 2)} km`, `${fix(fspl[n], 2)} dB`, 'strong'),
        row(`Two-ray PL @ ${fix(dKm, 2)} km`, D <= horizon ? `${fix(tr[n], 2)} dB` : 'N/A (beyond radio horizon)'),
        row('Radio horizon (k-factor earth)', `${fix(horizon / 1000, 2)} km`),
        row('1st Fresnel radius at d1', `${fix(f1, 2)} m`),
        row('Earth bulge at d1', `${fix(bulge, 2)} m`),
        row('Fresnel–Kirchhoff v', fix(v, 3)),
        row('Knife-edge loss', `${fix(ke, 2)} dB`),
        row('Net Rx power (FSPL + knife-edge)', `${fix(prxF[n] - ke, 2)} dBm`, 'strong'),
      ] }],
      notes: ['Two-ray model: flat terrain, specular reflection; shown only inside the radio horizon. Knife-edge loss is clamped at 0 dB (the small gain ripple for v < −0.7 is ignored).'],
      warnings,
      plots: [
        { id: 'prop-prx', title: 'Received power vs distance', xLabel: 'Distance (km)', yLabel: 'dBm', series: [
          { name: 'Free space', x: dm.map((d) => d / 1000), y: prxF, color: 'green' },
          { name: 'Two-ray ground reflection', x: dm.map((d) => d / 1000), y: prxT, color: 'accent' }] },
        { id: 'prop-profile', title: 'Path profile, earth bulge and first Fresnel zone', xLabel: 'Distance (km)', yLabel: 'Height (m)', series: [
          { name: 'Earth bulge', x: xk, y: bc, color: 'text-muted' },
          { name: 'Direct LOS ray', x: xk, y: lc, color: 'green' },
          { name: '1st Fresnel lower bound', x: xk, y: lc.map((l, i) => l - fe[i]), color: 'warn', dash: true },
          { name: '60 % Fresnel clearance', x: xk, y: lc.map((l, i) => l - 0.6 * fe[i]), color: 'violet', dot: true },
          { name: 'Knife-edge obstacle', x: [d1Km, d1Km], y: [bAt, num(p, 'hobs') + bAt], color: 'danger', width: 4 }] },
      ],
    };
  },
};
const scaleC = (z: Complex, k: number): Complex => c(z.re * k, z.im * k);
