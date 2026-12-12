/** Tab: mixer spurious products and frequency planning (port of Python Tab 9). Spur levels are uncalibrated heuristics. */
import { fix } from '../../math/units';
import { linspace } from '../num';
import type { TabDef, Series } from '../types';
import { num, str, bool, row } from './common';

export type Topo = 'double' | 'triple' | 'single' | 'unbal';
export interface Spur { m: number; n: number; sgn: number; formula: string; fc: number; fmin: number; fmax: number; level: number; status: 'IN-BAND COLLISION' | 'DESIRED IF' | 'ADJACENT' | 'Out-of-band'; desired: boolean }

export function spurLevel(m: number, n: number, sgn: number, mode: number, topo: Topo, prf: number, plo: number, closs: number, loIso: number, rfIso: number, iip3: number, iip2: number): [number, boolean] {
  if ((mode <= 1 && m === 1 && n === 1 && sgn === -1) || (mode === 2 && m === 1 && n === 1 && sgn === 1)) return [0, true];
  const pIf = prf - closs, bal = topo === 'double' || topo === 'triple';
  if (m === 0) return [plo - loIso - (n === 1 ? 0 : 12 * (n - 1) + (bal && n % 2 === 0 ? 18 : 0)) - pIf, false];
  if (n === 0) return [prf - rfIso - (m === 1 ? 0 : 15 * (m - 1) + (bal && m % 2 === 0 ? 15 : 0)) - pIf, false];
  if (m === 1 && n === 1) return [-1.5, false];
  if (m === 2 && n === 2) return [-(iip2 - prf) - (topo === 'triple' ? 6 : topo === 'double' ? 0 : -12), false];
  const backoff = Math.max(5, iip3 - prf);
  const rfS = m > 1 ? (m - 1) * (0.65 * backoff + 8) : 0;
  const loS = 20 * Math.log10(Math.max(n, 1)) + 4 * Math.max(0, n - 1);
  let b = 0;
  if (topo === 'double') { if (m % 2 === 0) b += 18; if (n % 2 === 0) b += 18; }
  else if (topo === 'triple') { if (m % 2 === 0) b += 24; if (n % 2 === 0) b += 24; }
  else if (topo === 'single') { if (n % 2 === 0) b += 16; }
  return [-(rfS + loS + b), false];
}

export const mixerTab: TabDef = {
  id: 'mixer', label: 'Mixer Spurs', title: 'Mixer spurs & frequency plan',
  intro: 'Enumerates |m·RF ± n·LO| products over the RF band, flags IF collisions and plots spur trajectories. Spur levels are a heuristic model, not vendor data. Frequencies here belong to this system plan.',
  groups: [
    { title: 'Frequency plan', fields: [
      { kind: 'select', key: 'mode', label: 'Conversion', def: '0', options: [['0', 'Down, low-side LO (LO < RF)'], ['1', 'Down, high-side LO (LO > RF)'], ['2', 'Up, sum (out = RF + LO)']] },
      { kind: 'select', key: 'topo', label: 'Topology', def: 'double', options: [['double', 'Double-balanced'], ['triple', 'Triple-balanced'], ['single', 'Single-balanced'], ['unbal', 'Unbalanced']] },
      { kind: 'num', key: 'frf', label: 'RF centre', unit: 'Hz', def: 2.45e9, eng: true, min: 1e3 },
      { kind: 'num', key: 'bwrf', label: 'RF bandwidth', unit: 'Hz', def: 100e6, eng: true, min: 1e3 },
      { kind: 'num', key: 'fif', label: 'IF (output) centre', unit: 'Hz', def: 350e6, eng: true, min: 1e3 },
      { kind: 'num', key: 'bwif', label: 'IF bandwidth', unit: 'Hz', def: 40e6, eng: true, min: 1e3 },
      { kind: 'toggle', key: 'manual', label: 'Manual LO', def: false },
      { kind: 'num', key: 'flo', label: 'LO frequency', unit: 'Hz', def: 2.1e9, eng: true, min: 1e3, showIf: (p) => p.manual === true },
      { kind: 'num', key: 'mmax', label: 'Max RF order m', def: 6, int: true, min: 1, max: 10 },
      { kind: 'num', key: 'nmax', label: 'Max LO order n', def: 6, int: true, min: 1, max: 10 },
    ] },
    { title: 'Mixer', fields: [
      { kind: 'num', key: 'prf', label: 'RF input level', unit: 'dBm', def: -15 },
      { kind: 'num', key: 'plo', label: 'LO drive', unit: 'dBm', def: 13 },
      { kind: 'num', key: 'closs', label: 'Conversion loss', unit: 'dB', def: 6.5 },
      { kind: 'num', key: 'loiso', label: 'LO–IF isolation', unit: 'dB', def: 40 },
      { kind: 'num', key: 'rfiso', label: 'RF–IF isolation', unit: 'dB', def: 35 },
      { kind: 'num', key: 'iip3', label: 'IIP3', unit: 'dBm', def: 20 },
      { kind: 'num', key: 'iip2', label: 'IIP2', unit: 'dBm', def: 55 },
      { kind: 'num', key: 'thresh', label: 'Display floor', unit: 'dBc', def: -95 },
    ] },
  ],
  compute(p) {
    const mode = Number(str(p, 'mode')), topo = str(p, 'topo') as Topo;
    const M = 1e6, frf = num(p, 'frf') / M, bwrf = num(p, 'bwrf') / M, fif = num(p, 'fif') / M, bwif = num(p, 'bwif') / M;
    if (!bool(p, 'manual') && ((mode === 0 && frf <= fif) || (mode === 2 && fif <= frf)))
      return { sections: [], plots: [], error: 'Infeasible automatic plan: low-side downconversion needs RF > IF; sum upconversion needs the output (IF) above the RF input.' };
    const flo = bool(p, 'manual') ? num(p, 'flo') / M : mode === 0 ? Math.max(0.1, frf - fif) : mode === 1 ? frf + fif : Math.max(0.1, Math.abs(fif - frf));
    const [prf, plo, closs, loiso, rfiso, iip3, iip2, th] = ['prf', 'plo', 'closs', 'loiso', 'rfiso', 'iip3', 'iip2', 'thresh'].map((k) => num(p, k));
    const rfMin = Math.max(0.01, frf - bwrf / 2), rfMax = frf + bwrf / 2, ifMin = Math.max(0, fif - bwif / 2), ifMax = fif + bwif / 2, adj = Math.max(bwif, 10);
    const fimg = mode === 0 ? Math.abs(flo - fif) : mode === 1 ? flo + fif : Math.abs(flo - frf);
    const fhalf = mode === 0 ? flo + fif / 2 : mode === 1 ? Math.abs(flo - fif / 2) : Math.abs(fif / 2 - flo);
    const spurs: Spur[] = [];
    for (let m = 0; m <= Math.round(num(p, 'mmax')); m++) for (let n = 0; n <= Math.round(num(p, 'nmax')); n++) {
      if (m === 0 && n === 0) continue;
      for (const sgn of m === 0 || n === 0 ? [1] : [-1, 1]) {
        const v1 = m * rfMin + sgn * n * flo, v2 = m * rfMax + sgn * n * flo;
        const fmin = v1 * v2 < 0 ? 0 : Math.min(Math.abs(v1), Math.abs(v2)), fmax = Math.max(Math.abs(v1), Math.abs(v2));
        const [level, desired] = spurLevel(m, n, sgn, mode, topo, prf, plo, closs, loiso, rfiso, iip3, iip2);
        if (!desired && level < th) continue;
        const status: Spur['status'] = desired ? 'DESIRED IF' : fmax >= ifMin && fmin <= ifMax ? 'IN-BAND COLLISION' : fmax >= Math.max(0, ifMin - adj) && fmin <= ifMax + adj ? 'ADJACENT' : 'Out-of-band';
        const formula = m === 0 ? `${n}·LO` : n === 0 ? `${m}·RF` : `|${m}·RF ${sgn > 0 ? '+' : '−'} ${n}·LO|`;
        spurs.push({ m, n, sgn, formula, fc: Math.abs(m * frf + sgn * n * flo), fmin, fmax, level, status, desired });
      }
    }
    const prio = { 'IN-BAND COLLISION': 0, 'DESIRED IF': 1, ADJACENT: 2, 'Out-of-band': 3 } as const;
    spurs.sort((a, b) => prio[a.status] - prio[b.status] || b.level - a.level);
    const inb = spurs.filter((s) => s.status === 'IN-BAND COLLISION'), w = inb[0];
    const col = (s: Spur) => (s.desired ? 'green' : s.status === 'IN-BAND COLLISION' ? 'danger' : s.status === 'ADJACENT' ? 'warn' : 'accent');
    const fl = th - 10, maxF = Math.max(fif * 3.5, frf * 1.4, flo * 1.4, 100);
    const stems: Record<string, Series> = {};
    for (const s of spurs) {
      if (s.fc > maxF) continue;
      const k = col(s);
      stems[k] ??= { name: { green: 'Desired', danger: 'In-band collision', warn: 'Adjacent', accent: 'Out-of-band' }[k], x: [], y: [], type: 'stem', base: fl, color: k, size: 2.6, width: k === 'accent' ? 1.2 : 2 };
      stems[k].x.push(s.fc); stems[k].y.push(s.level);
    }
    const rs = linspace(rfMin, rfMax, 120), yMax = Math.max(ifMax * 2.2, fif + bwif * 3, 50);
    const traj: Series[] = spurs.filter((s) => s.fmin <= yMax).map((s) => ({ x: rs, y: rs.map((r) => Math.abs(s.m * r + s.sgn * s.n * flo)), color: s.status === 'Out-of-band' ? 'text-faint' : col(s), width: s.desired ? 2.6 : s.status === 'IN-BAND COLLISION' ? 2 : 1, dash: s.status === 'ADJACENT' }));
    return {
      sections: [{ title: 'Frequency plan', rows: [
        row('RF band', `${fix(rfMin, 2)} – ${fix(rfMax, 2)} MHz`),
        row('LO frequency', `${fix(flo, 2)} MHz`, 'strong'),
        row('IF passband', `${fix(ifMin, 2)} – ${fix(ifMax, 2)} MHz`),
        row('Image frequency', `${fix(fimg, 2)} MHz`),
        row('Half-IF spur RF', `${fix(fhalf, 2)} MHz`),
        row('Desired IF power', `${fix(prf - closs, 2)} dBm`),
        row('In-band spurs', `${inb.length} colliding product(s)`, inb.length ? 'bad' : 'ok'),
        row('Worst in-band', w ? `${w.formula} @ ${fix(w.fc, 1)} MHz (${fix(w.level, 1)} dBc)` : 'None above the display floor (not a guarantee)'),
      ] }],
      warnings: ['Spur levels are uncalibrated heuristics, not derived from IIP2/IIP3 measurements. Use the vendor spur table for sign-off.'],
      table: { title: `Spur table (${Math.min(80, spurs.length)} of ${spurs.length}, by severity)`, head: ['(m, n)', 'Product', 'Centre (MHz)', 'Band min', 'Band max', 'Level (dBc)', 'IF status'],
        rows: spurs.slice(0, 80).map((s) => [`(${s.m}, ${s.n})`, s.formula, fix(s.fc, 2), fix(s.fmin, 2), fix(s.fmax, 2), fix(s.level, 1), s.status]),
        rowKinds: spurs.slice(0, 80).map((s) => (s.status === 'IN-BAND COLLISION' ? 'bad' : s.desired ? 'ok' : s.status === 'ADJACENT' ? 'warn' : '')) },
      plots: [
        { id: 'mx-spec', title: 'Output spur chart', xLabel: 'Output frequency (MHz)', yLabel: 'dBc', xRange: [0, maxF], yRange: [fl, 8], series: Object.values(stems), xBands: [{ a: ifMin, b: ifMax }] },
        { id: 'mx-traj', title: 'Spur trajectories across the RF band', xLabel: 'RF (MHz)', yLabel: 'Output (MHz)', xRange: [rfMin, rfMax], yRange: [Math.max(0, ifMin - bwif * 1.5), yMax], series: traj, yBands: [{ a: ifMin, b: ifMax }] },
      ],
    };
  },
};
