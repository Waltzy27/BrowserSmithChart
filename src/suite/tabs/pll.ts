/**
 * Tab: type-II charge-pump PLL loop filter and closed-loop phase noise (port of Python Tab 13).
 * Open loop G(s) = Kφ·Kv·Z(s)/(N·s), Kφ = Icp/2π, Kv = 2π·Kvco. The passive filter (R1–C1 ∥ C2, optional
 * R3–C3 pole) is fitted to |G(jωc)| = 1 and ∠G(jωc) = −180° + PM on the actual loaded response.
 */
import { c, add, mul, div, abs, scale, unwrapPhase, type Complex } from '../../math/complex';
import { fix } from '../../math/units';
import { KB, geomspace, trapz, roots, csolve, brentq } from '../num';
import type { TabDef } from '../types';
import { num, str, row } from './common';

/** Filter transimpedance Z(s) and the R1 / R3 voltage-noise transfers to the VCO tuning node. */
export function pllFilterResponse(s: Complex, r1: number, c1: number, c2: number, r3 = 0, c3 = 0): [Complex, Complex, Complex] {
  const za = add(c(r1), div(c(1), scale(s, c1)));
  if (c3 <= 0) { const z = div(c(1), add(div(c(1), za), scale(s, c2))); return [z, div(z, za), c(0)]; }
  const g3 = c(1 / r3);
  const Y = [[add(add(div(c(1), za), scale(s, c2)), g3), scale(g3, -1)], [scale(g3, -1), add(scale(s, c3), g3)]];
  const B = [[c(1), div(c(1), za), scale(g3, -1)], [c(0), c(0), g3]];
  const v = csolve(Y, B);
  return [v[1][0], v[1][1], v[1][2]];
}

const atanDeg = (x: number) => (Math.atan(x) * 180) / Math.PI;

/**
 * Loop-filter synthesis. Classic closed-form start (Banerjee), then a minimum-norm Levenberg–Marquardt
 * refinement in log space (2 targets, 3 unknowns) so the loaded 3rd-order filter meets both targets exactly.
 * C3 = 0.2·C2 and R3 = 1/(ratio·ωc·C3) are fixed allocations, so the solution is not a unique optimum.
 */
export function pllFilterValues(fc: number, pm: number, kp: number, kv: number, n: number, third = false, ratio = 5) {
  const wc = 2 * Math.PI * fc;
  const pmd = Math.min(82, pm + (third ? atanDeg(1 / ratio) : 0));
  const gamma = Math.tan(Math.PI / 4 + (pmd * Math.PI) / 360);
  const ct = ((kp * kv) / (n * wc * wc)) * gamma / (third ? Math.sqrt(1 + 1 / ratio ** 2) : 1);
  const c2 = ct / gamma ** 2, c1 = ct - c2, r1 = gamma / (wc * c1);
  const vals = (v: number[]) => { const [r, cc, cc2] = v.map(Math.exp); const c3 = third ? 0.2 * cc2 : 0; return { r1: r, c1: cc, c2: cc2, c3, r3: third ? 1 / (ratio * wc * c3) : 0 }; };
  const resid = (v: number[]) => {
    const q = vals(v), s = c(0, wc);
    const g = div(scale(pllFilterResponse(s, q.r1, q.c1, q.c2, q.r3, q.c3)[0], (kp * kv) / n), s);
    let ph = (Math.atan2(g.im, g.re) * 180) / Math.PI; if (ph > 0) ph -= 360;
    return [Math.log(abs(g)), ((ph + 180 - pm) * Math.PI) / 180];
  };
  let v = [Math.log(r1), Math.log(c1), Math.log(c2)], r = resid(v), lam = 1e-3;
  const nrm = (x: number[]) => Math.hypot(...x);
  for (let it = 0; it < 400 && nrm(r) > 1e-13; it++) {
    const h = 1e-7, J = [0, 1, 2].map((k) => { const w = [...v]; w[k] += h; const rk = resid(w); return [(rk[0] - r[0]) / h, (rk[1] - r[1]) / h]; }); // J[k][i] = ∂r_i/∂v_k
    const A = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) A[i][j] = J.reduce((s, col) => s + col[i] * col[j], 0) + (i === j ? lam : 0);
    const det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    const y = [(A[1][1] * r[0] - A[0][1] * r[1]) / det, (-A[1][0] * r[0] + A[0][0] * r[1]) / det];
    const vn = v.map((x, k) => x - (J[k][0] * y[0] + J[k][1] * y[1])), rn = resid(vn);
    if (rn.every(Number.isFinite) && nrm(rn) < nrm(r)) { v = vn; r = rn; lam = Math.max(lam / 3, 1e-12); } else lam *= 4;
    if (lam > 1e8) break;
  }
  if (!(nrm(r) <= 1e-6)) throw new Error('the requested loaded loop-filter targets are infeasible');
  return vals(v);
}

export const pllTab: TabDef = {
  id: 'pll', label: 'PLL', title: 'PLL loop filter & phase noise',
  intro: 'Type-II charge-pump PLL with a passive 2nd- or 3rd-order loop filter fitted to the loop bandwidth and phase margin, open-loop Bode plots, closed-loop phase-noise contributions (PFD/reference, VCO, filter resistors) and integrated RMS jitter. Continuous-time approximation.',
  groups: [
    { title: 'Loop', fields: [
      { kind: 'select', key: 'ord', label: 'Loop filter', def: '2', options: [['2', '2nd order (R1, C1, C2)'], ['3', '3rd order (R1, C1, C2, R3, C3)']] },
      { kind: 'num', key: 'fpfd', label: 'PFD frequency', unit: 'Hz', def: 50e6, eng: true, min: 1 },
      { kind: 'num', key: 'fvco', label: 'VCO frequency', unit: 'Hz', def: 2.4e9, eng: true, min: 1 },
      { kind: 'num', key: 'icp', label: 'Charge pump Icp', unit: 'A', def: 2.5e-3, eng: true, min: 1e-9 },
      { kind: 'num', key: 'kvco', label: 'VCO gain Kvco', unit: 'Hz/V', def: 40e6, eng: true, min: 1 },
      { kind: 'num', key: 'bw', label: 'Loop bandwidth fc', unit: 'Hz', def: 100e3, eng: true, min: 1 },
      { kind: 'num', key: 'pm', label: 'Phase margin', unit: '°', def: 55, min: 5, max: 85 },
      { kind: 'num', key: 'p3', label: '3rd pole ratio (× fc)', def: 5, min: 1.5, max: 100, showIf: (p) => p.ord === '3' },
    ] },
    { title: 'Noise sources & jitter band', fields: [
      { kind: 'num', key: 'fom', label: 'PFD normalized floor FoM', unit: 'dBc/Hz', def: -225 },
      { kind: 'num', key: 'pfd1f', label: 'PFD 1/f normalized @ 10 kHz', unit: 'dBc/Hz', def: -118 },
      { kind: 'num', key: 'vco1m', label: 'VCO phase noise @ 1 MHz', unit: 'dBc/Hz', def: -125 },
      { kind: 'num', key: 'vcofc', label: 'VCO 1/f corner', unit: 'Hz', def: 50e3, eng: true, min: 0 },
      { kind: 'num', key: 'vcoflr', label: 'VCO floor', unit: 'dBc/Hz', def: -160 },
      { kind: 'num', key: 'fi1', label: 'Jitter band start', unit: 'Hz', def: 1e3, eng: true, min: 1e-3 },
      { kind: 'num', key: 'fi2', label: 'Jitter band stop', unit: 'Hz', def: 10e6, eng: true, min: 1e-3 },
    ] },
  ],
  compute(p) {
    const third = str(p, 'ord') === '3', fpfd = num(p, 'fpfd'), fvco = num(p, 'fvco'), N = Math.max(1, fvco / Math.max(fpfd, 1));
    const kp = num(p, 'icp') / (2 * Math.PI), kv = 2 * Math.PI * num(p, 'kvco'), fc = num(p, 'bw'), pm = num(p, 'pm'), ratio = num(p, 'p3');
    const fail = (e: string) => ({ sections: [], plots: [], error: e });
    if (!(fpfd > 0 && fpfd <= fvco) || fc >= fpfd / 2) return fail('Require fVCO ≥ fPFD > 0 and a loop bandwidth below fPFD/2 (prefer fc ≪ fPFD for the continuous-time model).');
    const f1 = num(p, 'fi1'), f2 = num(p, 'fi2');
    if (f2 <= f1) return fail('The jitter band stop must exceed the start frequency.');
    let q: ReturnType<typeof pllFilterValues>;
    try { q = pllFilterValues(fc, pm, kp, kv, N, third, ratio); } catch (e) { return fail(`Filter synthesis failed: ${(e as Error).message}. Reduce the phase margin or increase the pole ratio.`); }
    const vco1 = 10 ** (num(p, 'vco1m') / 10), vflr = 10 ** (num(p, 'vcoflr') / 10), vfc = num(p, 'vcofc');
    if (vco1 <= vflr) return fail('VCO noise at 1 MHz must exceed the specified floor.');
    const fo = [...new Set([...geomspace(Math.min(100, f1, fc / 100), Math.max(5e7, f2, fc * 100), 2200), f1, f2, fc])].sort((a, b) => a - b);
    const G = (f: number) => { const s = c(0, 2 * Math.PI * f); return div(scale(pllFilterResponse(s, q.r1, q.c1, q.c2, q.r3, q.c3)[0], (kp * kv) / N), s); };
    const kT = KB * 290, lpfdFlat = num(p, 'fom') + 10 * Math.log10(fpfd) + 20 * Math.log10(N);
    const rows = fo.map((f) => {
      const s = c(0, 2 * Math.PI * f), [z, h1, h3] = pllFilterResponse(s, q.r1, q.c1, q.c2, q.r3, q.c3);
      const g = div(scale(z, (kp * kv) / N), s), den = add(c(1), g), hlp = div(g, den), hhp = div(c(1), den);
      const lpfd = (10 ** (lpfdFlat / 10) + 10 ** ((num(p, 'pfd1f') + 20 * Math.log10(fvco / 1e9) - 10 * Math.log10(f / 1e4)) / 10)) * abs(hlp) ** 2;
      const lvco = (((vco1 - vflr) / (1 + vfc / 1e6)) * (1e6 / f) ** 2 * (1 + vfc / f) + vflr) * abs(hhp) ** 2;
      const lr = 0.5 * (4 * kT * q.r1 * abs(h1) ** 2 + 4 * kT * q.r3 * abs(h3) ** 2) * abs(mul(div(c(kv), s), hhp)) ** 2;
      return { g, lpfd, lvco, lr, tot: lpfd + lvco + lr };
    });
    const mag = rows.map((r) => 20 * Math.log10(Math.max(abs(r.g), 1e-15)));
    let ph = unwrapPhase(rows.map((r) => Math.atan2(r.g.im, r.g.re))).map((x) => (x * 180) / Math.PI - 360);
    while (Math.max(...ph) > 0) ph = ph.map((x) => x - 360);
    while (Math.max(...ph) < -360) ph = ph.map((x) => x + 360);
    // Independent check: locate the actual 0 dB crossover and read the phase there.
    const fx = brentq((f) => Math.log(abs(G(f))), fc / 3, fc * 3, fc * 1e-12);
    const gx = G(fx);
    let phx = (Math.atan2(gx.im, gx.re) * 180) / Math.PI; if (phx > 0) phx -= 360;
    const k = (kp * kv) / N;
    const den = third ? [q.r1 * q.r3 * q.c1 * q.c2 * q.c3, q.r1 * q.c1 * (q.c2 + q.c3) + q.r3 * q.c3 * (q.c1 + q.c2), q.c1 + q.c2 + q.c3, k * q.r1 * q.c1, k]
      : [q.r1 * q.c1 * q.c2, q.c1 + q.c2, k * q.r1 * q.c1, k];
    const poles = roots(den.map((x) => c(x))), maxRe = Math.max(...poles.map((z) => z.re)), stable = maxRe < 0;
    const mi = fo.map((f, i) => [f, i] as const).filter(([f]) => f >= f1 && f <= f2);
    const varr = mi.length >= 2 ? 2 * trapz(mi.map(([, i]) => rows[i].tot), mi.map(([f]) => f)) : 0;
    const jr = Math.sqrt(Math.max(varr, 0)), jfs = (jr / (2 * Math.PI * fvco)) * 1e15;
    const cap = (x: number) => (x >= 1e-9 ? `${fix(x * 1e9, 3)} nF` : `${fix(x * 1e12, 2)} pF`);
    const res = (x: number) => (x >= 1e3 ? `${fix(x / 1e3, 3)} kΩ` : `${fix(x, 1)} Ω`);
    const dbs = (k2: 'lpfd' | 'lvco' | 'lr' | 'tot') => rows.map((r) => 10 * Math.log10(Math.max(r[k2], 1e-25)));
    const warnings = fc > fpfd / 10 ? ['fc > fPFD/10: sampling and charge-pump effects need separate validation.'] : [];
    const vl = [{ v: fx, color: 'text-muted' }];
    return {
      sections: [{ title: 'Loop filter & jitter', rows: [
        row('Divider ratio N', `${fix(N, 2)} (fVCO ${fix(fvco / 1e6, 1)} MHz)`),
        row('R1', res(q.r1), 'strong'), row('C1', cap(q.c1), 'strong'), row('C2', cap(q.c2), 'strong'),
        ...(third ? [row('R3 / C3', `${res(q.r3)} / ${cap(q.c3)}`, 'strong')] : []),
        row('Achieved 0 dB crossover', `${fix(fx / 1e3, 2)} kHz`),
        row('Achieved phase margin', `${fix(180 + phx, 2)}° (${stable ? 'stable poles' : 'unstable poles'})`, stable ? 'ok' : 'bad'),
        row('Integrated RMS phase jitter', `${fix((jr * 180) / Math.PI, 3)}° (${fix(jr * 1e3, 3)} mrad)`),
        row('RMS time jitter', `${fix(jfs, 1)} fs (${fix(jfs / 1000, 3)} ps)`, 'strong'),
        row('Integration band', `${fix(f1, 1)} Hz … ${fix(f2, 1)} Hz (SSB, ×2)`),
        row('Max closed-loop pole real part', `${maxRe.toExponential(3)} /s`),
      ] }],
      notes: ['Continuous-time PLL approximation; the filter is fitted to the actual loaded response. The 3rd-order C3 = 0.2·C2 allocation is fixed, so values are one valid solution rather than a unique optimum. Use only the RMS jitter (not the spectral shape) in the Modulation tab.'],
      warnings,
      plots: [
        { id: 'pll-mag', title: 'Open-loop magnitude |G(jω)|', xLabel: 'Offset frequency (Hz)', yLabel: 'dB', xLog: true, series: [{ name: '|G|', x: fo, y: mag, color: 'green' }], hlines: [{ v: 0, color: 'danger' }], vlines: vl },
        { id: 'pll-ph', title: 'Open-loop phase ∠G(jω)', xLabel: 'Offset frequency (Hz)', yLabel: 'deg', xLog: true, series: [{ name: '∠G', x: fo, y: ph, color: 'accent' }], hlines: [{ v: -180, color: 'danger' }], vlines: vl },
        { id: 'pll-pn', title: 'Closed-loop SSB phase noise', xLabel: 'Offset frequency (Hz)', yLabel: 'dBc/Hz', xLog: true, wide: true, series: [
          { name: 'Total', x: fo, y: dbs('tot'), color: 'text', width: 2.5 },
          { name: 'PFD / reference', x: fo, y: dbs('lpfd'), color: 'green', dash: true },
          { name: 'VCO', x: fo, y: dbs('lvco'), color: 'accent', dash: true },
          { name: 'Filter R1 + R3 thermal', x: fo, y: dbs('lr'), color: 'warn', dot: true }],
          vlines: [{ v: fx, color: 'danger' }], xBands: [{ a: f1, b: f2, color: 'accent' }] },
      ],
    };
  },
};
