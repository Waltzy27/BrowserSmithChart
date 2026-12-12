/** Tab: Touchstone network viewer and synthetic R–L–C–line 2-port (port of Python Tab 1). */
import { c, add, sub, div, mul, abs, type Complex } from '../../math/complex';
import { fix, formatRect } from '../../math/units';
import { linspace, nearestIndex, C0 } from '../num';
import type { TabDef, NetData, Params, PlotSpec, Series } from '../types';
import { num, bool, abcdMul, seriesZ, shuntY, tline, abcdToS, dbMag, degArg, polarDb, row, MHz } from './common';

export interface NetSweep { f: number[]; s: Array<[Complex, Complex, Complex, Complex]>; z0: number; name: string; ports: 1 | 2 }

/** Synthetic network: series (R + jωL) → shunt jωC → line (Zc, len, ε_eff). S = [S11, S12, S21, S22]. */
export function syntheticNetwork(p: Params, z0: number): NetSweep {
  const fa = num(p, 'fStart'), fb = Math.max(fa + 1e6, num(p, 'fStop'));
  const f = linspace(fa, fb, Math.round(num(p, 'pts')));
  const R = num(p, 'R'), L = num(p, 'L'), C = num(p, 'C'), zc = num(p, 'zc'), len = num(p, 'len'), ee = num(p, 'eeff');
  const s = f.map((fi) => {
    const w = 2 * Math.PI * fi;
    const m = abcdMul(abcdMul(seriesZ(c(R, w * L)), shuntY(c(0, w * C))), tline(zc, (w * len * Math.sqrt(ee)) / C0));
    return abcdToS(m, z0);
  });
  return { f, s, z0, name: 'Synthetic R–L–C–line', ports: 2 };
}

export function netFromData(d: NetData): NetSweep {
  return { f: d.f, z0: d.z0, name: d.name, ports: d.ports, s: d.s.map((v) => [c(v[0], v[1]), c(v[2], v[3]), c(v[4], v[5]), c(v[6], v[7])]) };
}

export function sweepToTouchstone(n: NetSweep): string {
  const L = ['! Exported by Browser Smith Chart RF suite', `# MHZ S MA R ${n.z0.toFixed(2)}`];
  const ma = (z: Complex) => `${abs(z).toFixed(6)} ${degArg(z).toFixed(4)}`;
  n.f.forEach((fi, i) => { const [s11, s12, s21, s22] = n.s[i]; L.push(`${(fi / 1e6).toFixed(6)} ${ma(s11)} ${ma(s21)} ${ma(s12)} ${ma(s22)}`); });
  return L.join('\n') + '\n';
}

export const currentNetwork = (p: Params, ctx: { Z0: number; suite: { network: NetData | null } }): NetSweep =>
  p.source === 'file' && ctx.suite.network ? netFromData(ctx.suite.network) : syntheticNetwork(p, ctx.Z0);

const isSynth = (p: Params) => p.source !== 'file';

export const networkTab: TabDef = {
  id: 'network', label: 'Network', title: 'Touchstone network & S-parameters',
  intro: 'View an imported .s1p/.s2p file or a synthetic series R–L, shunt C and transmission-line two-port. The reference Z0 and marker frequency are the app-wide Z0 and f0.',
  custom: 'network',
  groups: [
    { title: 'Source', fields: [
      { kind: 'select', key: 'source', label: 'Network', def: 'synthetic', options: [['synthetic', 'Synthetic R–L–C–line'], ['file', 'Imported Touchstone file']] },
    ] },
    { title: 'Synthetic two-port', showIf: isSynth, fields: [
      { kind: 'num', key: 'fStart', label: 'Start frequency', unit: 'Hz', def: 10e6, eng: true, min: 1e3 },
      { kind: 'num', key: 'fStop', label: 'Stop frequency', unit: 'Hz', def: 6e9, eng: true, min: 1e3 },
      { kind: 'num', key: 'pts', label: 'Points', def: 401, int: true, min: 21, max: 5001 },
      { kind: 'num', key: 'R', label: 'Series R', unit: 'Ω', def: 2.5, min: 0 },
      { kind: 'num', key: 'L', label: 'Series L', unit: 'H', def: 4.2e-9, eng: true, min: 0 },
      { kind: 'num', key: 'C', label: 'Shunt C', unit: 'F', def: 1.8e-12, eng: true, min: 0 },
      { kind: 'num', key: 'zc', label: 'Line Zc', unit: 'Ω', def: 65, min: 1 },
      { kind: 'num', key: 'len', label: 'Line length', unit: 'm', def: 12e-3, eng: true, min: 0 },
      { kind: 'num', key: 'eeff', label: 'Line ε_eff', def: 2.25, min: 1 },
    ] },
    { title: 'Traces & marker', fields: [
      { kind: 'toggle', key: 's11', label: 'S11', def: true },
      { kind: 'toggle', key: 's21', label: 'S21', def: true },
      { kind: 'toggle', key: 's12', label: 'S12', def: true },
      { kind: 'toggle', key: 's22', label: 'S22', def: true },
      { kind: 'num', key: 'f0', label: 'Marker frequency f0', unit: 'Hz', def: 2.4e9, eng: true, shared: 'f0', min: 1 },
      { kind: 'num', key: 'Z0', label: 'Reference Z0 (synthetic)', unit: 'Ω', def: 50, shared: 'Z0', min: 0.001 },
    ] },
  ],
  actions: [
    { label: 'Export .s2p', title: 'Download the current network as a Touchstone 1.1 file (MHz, MA)', run: (p, ctx) => ({ download: { name: 'network_export.s2p', data: sweepToTouchstone(currentNetwork(p, ctx)) } }) },
  ],
  compute(p, ctx) {
    const warnings: string[] = [];
    if (p.source === 'file' && !ctx.suite.network) warnings.push('No Touchstone file is loaded; showing the synthetic network. Use Import Touchstone to load one.');
    const n = currentNetwork(p, ctx);
    if (isSynth(p) && num(p, 'fStop') <= num(p, 'fStart')) warnings.push('Stop frequency must exceed start; using start + 1 MHz.');
    const fM = n.f.map((v) => v / 1e6);
    const names = ['S11', 'S12', 'S21', 'S22'] as const;
    const colors = { S11: 'danger', S21: 'green', S12: 'warn', S22: 'accent' } as const;
    const show = (k: (typeof names)[number]) => bool(p, k.toLowerCase()) && (n.ports === 2 || k === 'S11');
    const order: Array<[(typeof names)[number], number]> = [['S11', 0], ['S21', 2], ['S12', 1], ['S22', 3]];
    const mag: Series[] = [], ph: Series[] = [], sm: Series[] = [], vs: Series[] = [];
    for (const [k, i] of order) {
      if (!show(k)) continue;
      const d = n.s.map((v) => v[i]);
      mag.push({ name: k, x: fM, y: d.map(dbMag), color: colors[k] });
      ph.push({ name: k, x: fM, y: d.map(degArg), color: colors[k] });
      if (k === 'S11' || k === 'S22') {
        sm.push({ name: k, x: d.map((z) => z.re), y: d.map((z) => z.im), color: colors[k] });
        vs.push({ name: `VSWR ${k}`, x: fM, y: d.map((z) => { const g = Math.min(abs(z), 0.995); return (1 + g) / (1 - g); }), color: colors[k] });
      }
    }
    const idx = nearestIndex(n.f, ctx.f0), fA = n.f[idx];
    const [s11, , s21, s22] = n.s[idx];
    if (ctx.f0 < n.f[0] || ctx.f0 > n.f[n.f.length - 1]) warnings.push(`Marker f0 = ${MHz(ctx.f0)} is outside the sweep; showing the nearest point ${MHz(fA)}.`);
    sm.push({ name: 'Marker S11', x: [s11.re], y: [s11.im], type: 'scatter', size: 5, color: 'danger' });
    const den = sub(c(1), s11);
    const zin = abs(den) < 1e-12 ? null : mul(c(n.z0), div(add(c(1), s11), den));
    const g = abs(s11), vswr = g < 1 ? (1 + g) / (1 - g) : Infinity;
    const plots: PlotSpec[] = [
      { id: 'net-mag', title: 'S-parameter magnitude', xLabel: 'Frequency (MHz)', yLabel: 'dB', series: mag, vlines: [{ v: fA / 1e6, color: 'text-muted' }] },
      { id: 'net-smith', title: 'Smith chart (S11, S22)', kind: 'smith', series: sm },
      { id: 'net-phase', title: 'S-parameter phase', xLabel: 'Frequency (MHz)', yLabel: 'deg', series: ph },
      { id: 'net-vswr', title: 'Port VSWR', xLabel: 'Frequency (MHz)', yLabel: 'VSWR', series: vs },
    ];
    const rows = [
      row('Network', `${n.name} (${n.ports}-port)`),
      row('Ref Z0', `${fix(n.z0, 2)} Ω`),
      row('S11', polarDb(s11), 'strong'),
      ...(n.ports === 2 ? [row('S21', polarDb(s21)), row('S22', polarDb(s22))] : []),
      row('VSWR (port 1)', Number.isFinite(vswr) ? `${fix(vswr, 2)} : 1` : '∞'),
      row('Zin (port 1)', zin ? formatRect(zin, 2, 'Ω') : '∞ (|S11| = 1 open)'),
    ];
    return { sections: [{ title: `Marker @ ${MHz(fA)}`, rows }], warnings, plots };
  },
};
