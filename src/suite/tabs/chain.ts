/** Tab: cascaded RF chain budget (port of Python Tab 2). Friis noise, cascaded OIP3/OP1dB, SNR, SFDR. */
import { fix } from '../../math/units';
import { KB } from '../num';
import type { TabDef, ChainStage } from '../types';
import { num, row } from './common';

export const DEFAULT_CHAIN: ChainStage[] = [
  { name: 'RF coax feed', type: 'Cable', gain: -1.2, nf: 1.2, oip3: 99, op1db: 99 },
  { name: 'Pre-select BPF', type: 'Filter', gain: -2.0, nf: 2.0, oip3: 90, op1db: 90 },
  { name: 'Low noise amp', type: 'LNA', gain: 18.5, nf: 1.4, oip3: 28, op1db: 16 },
  { name: 'Downconverter', type: 'Mixer', gain: -6.5, nf: 7.0, oip3: 22, op1db: 10 },
  { name: 'IF SAW filter', type: 'Filter', gain: -3.0, nf: 3.0, oip3: 85, op1db: 85 },
  { name: 'IF gain block', type: 'Amplifier', gain: 22.0, nf: 3.5, oip3: 33, op1db: 20 },
];
export const NEW_STAGE: ChainStage = { name: 'New stage', type: 'Amplifier', gain: 10, nf: 3, oip3: 25, op1db: 15 };
export const STAGE_TYPES = ['Amplifier', 'LNA', 'Mixer', 'Filter', 'Cable', 'Attenuator', 'Other'];

export interface ChainResult { gain: number[]; nf: number[]; oip3: number[]; op1db: number[]; pout: number[]; snr: number[]; iip3: number; mds: number; sfdr: number; compressed: boolean }

export function cascade(st: ChainStage[], pin: number, bw: number, t0: number): ChainResult {
  const n = st.length;
  const nfs = st.map((s) => Math.max(0.01, s.nf));
  const gain: number[] = [], nf: number[] = [], oip3: number[] = [], op1: number[] = [], pout: number[] = [], snr: number[] = [];
  let F = 10 ** (nfs[0] / 10), G = 10 ** (st[0].gain / 10);
  const noise = (nfDb: number) => 10 * Math.log10(KB * bw * (t0 + 290 * (10 ** (nfDb / 10) - 1)) * 1000);
  for (let i = 0; i < n; i++) {
    if (i === 0) { gain.push(st[0].gain); nf.push(nfs[0]); oip3.push(st[0].oip3); op1.push(st[0].op1db); }
    else {
      gain.push(gain[i - 1] + st[i].gain);
      F += (10 ** (nfs[i] / 10) - 1) / Math.max(G, 1e-20);
      nf.push(10 * Math.log10(F));
      G *= 10 ** (st[i].gain / 10);
      const gi = 10 ** (st[i].gain / 10);
      oip3.push(-10 * Math.log10(1 / (10 ** (oip3[i - 1] / 10) * gi) + 1 / 10 ** (st[i].oip3 / 10)));
      op1.push(-10 * Math.log10(1 / (10 ** (op1[i - 1] / 10) * gi) + 1 / 10 ** (st[i].op1db / 10)));
    }
    pout.push(pin + gain[i]);
    snr.push(pout[i] - (noise(nf[i]) + gain[i]));
  }
  const iip3 = oip3[n - 1] - gain[n - 1], mds = noise(nf[n - 1]);
  const compressed = pout.some((p, i) => p > st[i].op1db) || pout[n - 1] > op1[n - 1];
  return { gain, nf, oip3, op1db: op1, pout, snr, iip3, mds, sfdr: (2 / 3) * (iip3 - mds), compressed };
}

export const chainTab: TabDef = {
  id: 'chain', label: 'RF Chain', title: 'Cascaded RF chain budget',
  intro: 'Friis noise figure, cascaded OIP3 and OP1dB (stage-referred), output SNR and spur-free dynamic range. Edit stages in the table; passive stage NF equals its loss.',
  custom: 'chain',
  groups: [
    { title: 'System input', fields: [
      { kind: 'num', key: 'pin', label: 'Input power Pin', unit: 'dBm', def: -65 },
      { kind: 'num', key: 'bw', label: 'Channel bandwidth', unit: 'Hz', def: 20e6, eng: true, min: 1 },
      { kind: 'num', key: 't0', label: 'Source temperature', unit: 'K', def: 290, min: 1 },
    ] },
  ],
  compute(p, ctx) {
    const st = ctx.suite.chain;
    if (!st.length) return { sections: [], plots: [], error: 'Add at least one stage.' };
    const bad = st.findIndex((s) => ![s.gain, s.nf, s.oip3, s.op1db].every(Number.isFinite));
    if (bad >= 0) return { sections: [], plots: [], error: `Stage ${bad + 1} has a non-numeric value.` };
    const r = cascade(st, num(p, 'pin'), num(p, 'bw'), num(p, 't0'));
    const n = st.length, x = st.map((_, i) => i + 1);
    const xTicks = st.map((_, i) => [i + 1, String(i + 1)] as [number, string]);
    return {
      sections: [{ title: 'Cascaded system', rows: [
        row('Total gain', `${fix(r.gain[n - 1], 2)} dB`, 'strong'),
        row('Cascaded NF', `${fix(r.nf[n - 1], 2)} dB`, 'strong'),
        row('Cascaded OIP3', `${fix(r.oip3[n - 1], 2)} dBm`),
        row('Input IP3', `${fix(r.iip3, 2)} dBm`),
        row('Cascaded OP1dB (est.)', `${fix(r.op1db[n - 1], 2)} dBm`),
        row('Output power', `${fix(r.pout[n - 1], 2)} dBm`),
        row('Output SNR', `${fix(r.snr[n - 1], 2)} dB`),
        row('Noise floor (input, kTBF)', `${fix(r.mds, 2)} dBm`),
        row('Spur-free DR = ⅔(IIP3 − floor)', `${fix(r.sfdr, 2)} dB`),
        row('Status', r.compressed ? 'Gain compression: a stage output exceeds its OP1dB' : 'Linear operation', r.compressed ? 'bad' : 'ok'),
      ] }],
      table: { title: 'Per-stage cumulative values', head: ['#', 'Stage', 'Cum. G (dB)', 'Cum. NF (dB)', 'Cum. OIP3 (dBm)', 'Cum. OP1dB (dBm)', 'Pout (dBm)', 'SNR (dB)'],
        rows: st.map((s, i) => [String(i + 1), s.name, fix(r.gain[i], 2), fix(r.nf[i], 2), fix(r.oip3[i], 2), fix(r.op1db[i], 2), fix(r.pout[i], 2), fix(r.snr[i], 2)]),
        rowKinds: st.map((s, i) => (r.pout[i] > s.op1db ? 'bad' : '')) },
      plots: [
        { id: 'chain-gain', title: 'Cumulative gain, NF and OIP3', xLabel: 'Stage', yLabel: 'dB / dBm', xTicks, xRange: [0.5, n + 0.5], series: [
          { name: 'Cum. gain (dB)', x, y: r.gain, color: 'green', marker: true },
          { name: 'Cum. NF (dB)', x, y: r.nf, color: 'danger', marker: true },
          { name: 'Cum. OIP3 (dBm)', x, y: r.oip3, color: 'accent', marker: true },
        ] },
        { id: 'chain-power', title: 'Signal, OP1dB and SNR', xLabel: 'Stage', yLabel: 'dBm / dB', xTicks, xRange: [0.5, n + 0.5], series: [
          { name: 'Signal Pout (dBm)', x, y: r.pout, color: 'warn', marker: true },
          { name: 'Cum. OP1dB (dBm)', x, y: r.op1db, color: 'violet', dash: true, marker: true },
          { name: 'SNR (dB)', x, y: r.snr, color: 'teal', marker: true },
        ] },
      ],
    };
  },
};
