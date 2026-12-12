/** Tab: digital modulation with IQ impairments, EVM, SER, theoretical BER and PSD (port of Python Tab 5). */
import { fix } from '../../math/units';
import { erfc, linspace, rng, fft } from '../num';
import type { TabDef } from '../types';
import { num, str, row } from './common';

export const MODS = ['BPSK', 'QPSK', '8-PSK', '16-QAM', '64-QAM', '256-QAM'] as const;
export type Mod = (typeof MODS)[number];

export function alphabet(m: Mod): Array<[number, number]> {
  if (m === 'BPSK') return [[-1, 0], [1, 0]];
  if (m === 'QPSK') return [0, 1, 2, 3].map((k) => [Math.cos(Math.PI / 4 + k * Math.PI / 2), Math.sin(Math.PI / 4 + k * Math.PI / 2)]);
  if (m === '8-PSK') return Array.from({ length: 8 }, (_, k) => [Math.cos(k * Math.PI / 4), Math.sin(k * Math.PI / 4)]);
  const M = m === '16-QAM' ? 16 : m === '64-QAM' ? 64 : 256, k = Math.sqrt(M);
  const pam = Array.from({ length: k }, (_, i) => -(k - 1) + 2 * i);
  const pts: Array<[number, number]> = [];
  for (const q of pam) for (const i of pam) pts.push([i, q]);
  const rms = Math.sqrt(pts.reduce((s, [a, b]) => s + a * a + b * b, 0) / M);
  return pts.map(([a, b]) => [a / rms, b / rms]);
}

/** Theoretical BER in AWGN (Gray-coded approximations for 8-PSK and square M-QAM). */
export function theoreticalBer(m: Mod, ebn0Db: number): number {
  const e = 10 ** (ebn0Db / 10);
  if (m === 'BPSK' || m === 'QPSK') return 0.5 * erfc(Math.sqrt(e));
  if (m === '8-PSK') return (1 / 3) * erfc(Math.sqrt(3 * e) * Math.sin(Math.PI / 8));
  const M = m === '16-QAM' ? 16 : m === '64-QAM' ? 64 : 256, k = Math.log2(M);
  return (2 / k) * (1 - 1 / Math.sqrt(M)) * erfc(Math.sqrt((3 * k / (M - 1)) * e) / Math.SQRT2);
}

/** Two-sided Welch PSD (scipy defaults: periodic Hann, 50 % overlap, constant detrend, density scaling). Returns f sorted ascending. */
export function welch(re: number[], im: number[], fs: number, nseg = 256): { f: number[]; p: number[] } {
  const N = Math.min(nseg, re.length), step = N / 2;
  const w = Array.from({ length: N }, (_, n) => 0.5 - 0.5 * Math.cos((2 * Math.PI * n) / N));
  const U = w.reduce((s, v) => s + v * v, 0);
  const acc = new Array<number>(N).fill(0);
  let segs = 0;
  for (let s = 0; s + N <= re.length; s += step) {
    let mr = 0, mi = 0;
    for (let n = 0; n < N; n++) { mr += re[s + n]; mi += im[s + n]; }
    mr /= N; mi /= N;
    const F = fft(Array.from({ length: N }, (_, n) => (re[s + n] - mr) * w[n]), Array.from({ length: N }, (_, n) => (im[s + n] - mi) * w[n]));
    for (let k = 0; k < N; k++) acc[k] += F.re[k] ** 2 + F.im[k] ** 2;
    segs++;
  }
  const f: number[] = [], p: number[] = [];
  for (let j = 0; j < N; j++) { const k = (j + N / 2) % N; f.push(((k < N / 2 ? k : k - N) * fs) / N); p.push(acc[k] / (segs * fs * U)); }
  return { f, p };
}

export const modulationTab: TabDef = {
  id: 'modulation', label: 'Modulation', title: 'Digital modulation & IQ impairments',
  intro: 'Random symbol burst through IQ gain/phase imbalance, phase jitter, DC offset and AWGN. Statistics (EVM, SER) match the Python suite; individual random samples differ.',
  groups: [
    { title: 'Signal', fields: [
      { kind: 'select', key: 'mod', label: 'Scheme', def: '16-QAM', options: MODS.map((m) => [m, m] as [string, string]) },
      { kind: 'num', key: 'n', label: 'Symbol count', def: 1024, int: true, min: 128, max: 16384 },
      { kind: 'num', key: 'rs', label: 'Symbol rate', unit: 'Sps', def: 10e6, eng: true, min: 1 },
      { kind: 'num', key: 'ebn0', label: 'Eb/N0', unit: 'dB', def: 18 },
      { kind: 'num', key: 'seed', label: 'Random seed', def: 1, int: true, min: 0 },
    ] },
    { title: 'Impairments', fields: [
      { kind: 'num', key: 'pn', label: 'Phase noise', unit: '° rms', def: 1.5, min: 0 },
      { kind: 'num', key: 'gimb', label: 'IQ gain imbalance', unit: 'dB', def: 0.3 },
      { kind: 'num', key: 'skew', label: 'IQ phase skew', unit: '°', def: 1.5 },
      { kind: 'num', key: 'dci', label: 'I DC offset', unit: 'V', def: 0 },
      { kind: 'num', key: 'dcq', label: 'Q DC offset', unit: 'V', def: 0 },
    ] },
  ],
  actions: [{ label: 'New random burst', run: (p) => ({ params: { seed: (Math.round(num(p, 'seed')) + 1) % 1e9 } }) }],
  compute(p) {
    const m = str(p, 'mod') as Mod, n = Math.round(num(p, 'n')), rs = num(p, 'rs'), eb = num(p, 'ebn0');
    const A = alphabet(m), M = A.length, bps = Math.log2(M);
    const g = rng(Math.round(num(p, 'seed')) * 7919 + 17);
    const gi = 10 ** (num(p, 'gimb') / 40), gq = 10 ** (-num(p, 'gimb') / 40), sk = (num(p, 'skew') * Math.PI) / 180;
    const es = 10 ** (eb / 10) * bps, sd = Math.sqrt(1 / (2 * Math.max(es, 1e-6)));
    const tx: number[] = [], rxI: number[] = [], rxQ: number[] = [];
    let err2 = 0, sig2 = 0, serr = 0;
    for (let k = 0; k < n; k++) {
      const idx = Math.min(M - 1, Math.floor(g.uniform() * M)); tx.push(idx);
      const [ti, tq] = A[idx];
      const ii = gi * ti, qq = gq * (tq * Math.cos(sk) + ti * Math.sin(sk));
      const ph = (g.normal() * num(p, 'pn') * Math.PI) / 180;
      const ri = ii * Math.cos(ph) - qq * Math.sin(ph) + sd * g.normal() + num(p, 'dci');
      const rq = ii * Math.sin(ph) + qq * Math.cos(ph) + sd * g.normal() + num(p, 'dcq');
      rxI.push(ri); rxQ.push(rq);
      err2 += (ri - ti) ** 2 + (rq - tq) ** 2; sig2 += ti * ti + tq * tq;
      let best = 0, bd = Infinity;
      for (let a = 0; a < M; a++) { const d = (ri - A[a][0]) ** 2 + (rq - A[a][1]) ** 2; if (d < bd) { bd = d; best = a; } }
      if (best !== idx) serr++;
    }
    const evm = 100 * Math.sqrt(err2 / sig2), ber = theoreticalBer(m, eb);
    // 4× upsampling and 4-tap illustrative shaping (scipy upfirdn([1, .8, .4, .1], x, up=4))
    const h = [1, 0.8, 0.4, 0.1], sps = 4, L = n * sps;
    const uI = new Array<number>(L).fill(0), uQ = new Array<number>(L).fill(0);
    for (let k = 0; k < n; k++) for (let t = 0; t < h.length; t++) { const o = k * sps + t; if (o < L) { uI[o] += h[t] * rxI[k]; uQ[o] += h[t] * rxQ[k]; } }
    const psd = welch(uI, uQ, rs * sps);
    const ebAxis = linspace(0, 30, 150);
    const shown = Math.min(n, 4096);
    return {
      sections: [{ title: `${m} demodulation`, rows: [
        row('Bits per symbol', String(bps)),
        row('Raw bit rate', `${fix((rs * bps) / 1e6, 2)} Mbps`),
        row('Es/N0', `${fix(eb + 10 * Math.log10(bps), 2)} dB`),
        row('EVM (rms)', `${fix(evm, 2)} % (${fix(20 * Math.log10(Math.max(evm / 100, 1e-6)), 2)} dB)`, 'strong'),
        row('Simulated SER', fix(serr / n, 5)),
        row('Theoretical BER (AWGN)', ber.toExponential(3), 'strong'),
      ] }],
      notes: ['SER is per symbol and BER per bit, so they are not directly comparable. Phase noise is independent per-symbol jitter. The PSD uses an illustrative 4-tap pulse, not a standard transmit mask; its units are dB relative to 1 V²/Hz.'],
      warnings: n > shown ? [`Constellation shows the first ${shown} of ${n} symbols; statistics use all of them.`] : [],
      plots: [
        { id: 'mod-const', title: 'IQ constellation (received vs ideal)', equal: true, xLabel: 'I', yLabel: 'Q', series: [
          { name: 'Received', x: rxI.slice(0, shown), y: rxQ.slice(0, shown), type: 'scatter', size: 1.8, color: 'accent' },
          { name: 'Ideal', x: A.map((a) => a[0]), y: A.map((a) => a[1]), type: 'scatter', size: 3.5, color: 'danger' }] },
        { id: 'mod-ber', title: 'Theoretical BER vs Eb/N0', xLabel: 'Eb/N0 (dB)', yLabel: 'log10(BER)', yRange: [-10.2, 0], series: [
          { name: m, x: ebAxis, y: ebAxis.map((e) => Math.log10(Math.max(theoreticalBer(m, e), 1e-10))), color: 'green' },
          { name: 'Operating point', x: [eb], y: [Math.log10(Math.max(ber, 1e-10))], type: 'scatter', size: 5, color: 'danger' }] },
        { id: 'mod-psd', title: 'Baseband PSD (Welch, two-sided)', xLabel: 'Frequency (MHz)', yLabel: 'dB/Hz', series: [
          { name: 'PSD', x: psd.f.map((f) => f / 1e6), y: psd.p.map((v) => 10 * Math.log10(Math.max(v, 1e-30))), color: 'warn' }] },
        { id: 'mod-time', title: 'Baseband I and Q (first 200 samples)', xLabel: 'Sample', yLabel: 'Amplitude', series: [
          { name: 'I', x: uI.slice(0, 200).map((_, i) => i), y: uI.slice(0, 200), color: 'accent' },
          { name: 'Q', x: uQ.slice(0, 200).map((_, i) => i), y: uQ.slice(0, 200), color: 'danger' }] },
      ],
    };
  },
};
