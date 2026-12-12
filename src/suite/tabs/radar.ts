/** Tab: radar range equation, detection (Albersheim) and Doppler (port of Python Tab 8). */
import { fix } from '../../math/units';
import { C0, KB, linspace, rng } from '../num';
import type { TabDef } from '../types';
import { num, str, row } from './common';

/** Albersheim's required single-look SNR (dB) for N non-coherently integrated pulses, nonfluctuating target. */
export function albersheim(n: number, pd = 0.9, pfa = 1e-6): number {
  if (n < 1 || !(pd > 0 && pd < 1) || !(pfa > 0 && pfa < 1)) throw new Error('Invalid Albersheim inputs');
  const A = Math.log(0.62 / pfa), B = Math.log(pd / (1 - pd));
  return -5 * Math.log10(n) + (6.2 + 4.54 / Math.sqrt(n + 0.44)) * Math.log10(A + 0.12 * A * B + 1.7 * B);
}

const RCS: Array<[string, string, number]> = [
  ['jet', 'Commercial jetliner (20 m²)', 20], ['fighter', 'Fighter jet (3 m²)', 3], ['uav', 'Small drone / UAV (0.1 m²)', 0.1],
  ['bird', 'Bird / insect (0.001 m²)', 0.001], ['ship', 'Maritime vessel (500 m²)', 500], ['custom', 'Custom', NaN],
];

export const radarTab: TabDef = {
  id: 'radar', label: 'Radar', title: 'Radar range equation & Doppler',
  intro: 'Monostatic radar equation with matched-filter bandwidth B = 1/τ, coherent or non-coherent (Albersheim) integration, ambiguity limits and an illustrative pulse-Doppler spectrum. Detection reference Pd = 0.9, Pfa = 10⁻⁶.',
  groups: [
    { title: 'Radar', fields: [
      { kind: 'num', key: 'pt', label: 'Peak power', unit: 'W', def: 50e3, eng: true, min: 1e-6 },
      { kind: 'num', key: 'f', label: 'Frequency', unit: 'Hz', def: 9.4e9, eng: true, min: 1e6 },
      { kind: 'num', key: 'g', label: 'Antenna gain (Tx = Rx)', unit: 'dBi', def: 34 },
      { kind: 'num', key: 'tau', label: 'Pulse width τ', unit: 's', def: 2e-6, eng: true, min: 1e-12 },
      { kind: 'num', key: 'prf', label: 'PRF', unit: 'Hz', def: 2500, eng: true, min: 1 },
      { kind: 'num', key: 'nf', label: 'Receiver NF', unit: 'dB', def: 4.5, min: 0 },
      { kind: 'num', key: 'ls', label: 'System losses', unit: 'dB', def: 6, min: 0 },
      { kind: 'num', key: 'n', label: 'Pulses integrated N', def: 32, int: true, min: 1, max: 100000 },
      { kind: 'select', key: 'mode', label: 'Integration', def: 'coh', options: [['coh', 'Coherent (N gain)'], ['nc', 'Non-coherent (Albersheim)']] },
    ] },
    { title: 'Target', fields: [
      { kind: 'select', key: 'preset', label: 'RCS preset', def: 'fighter', options: RCS.map(([k, l]) => [k, l] as [string, string]),
        onPick: (v) => { const r = RCS.find((x) => x[0] === v); return r && Number.isFinite(r[2]) ? { rcs: r[2] } : {}; } },
      { kind: 'num', key: 'rcs', label: 'RCS σ', unit: 'm²', def: 3, min: 1e-9 },
      { kind: 'num', key: 'r', label: 'Target range', unit: 'km', def: 65, min: 0.001 },
      { kind: 'num', key: 'vr', label: 'Radial velocity', unit: 'm/s', def: 280 },
    ] },
  ],
  compute(p) {
    const pt = num(p, 'pt'), lam = C0 / num(p, 'f'), g = 10 ** (num(p, 'g') / 10), sig = num(p, 'rcs');
    const R = num(p, 'r') * 1000, tau = num(p, 'tau'), prf = num(p, 'prf'), ls = 10 ** (num(p, 'ls') / 10), n = Math.round(num(p, 'n'));
    const B = 1 / Math.max(tau, 1e-12);
    const Nw = KB * 290 * B * 10 ** (num(p, 'nf') / 10), NdBm = 10 * Math.log10(Nw * 1000);
    const numr = pt * g * g * lam * lam * sig, den = (4 * Math.PI) ** 3 * ls;
    const pr = numr / (den * R ** 4), prdBm = 10 * Math.log10(Math.max(pr * 1000, 1e-25));
    const snr1 = 10 * Math.log10(Math.max(pr / Nw, 1e-12));
    const det = albersheim(1);
    const ig = str(p, 'mode') === 'coh' ? 10 * Math.log10(n) : det - albersheim(n);
    const snrI = snr1 + ig;
    const fd = (2 * num(p, 'vr')) / lam;
    const fdA = ((((fd + prf / 2) % prf) + prf) % prf) - prf / 2;
    const Ru = C0 / (2 * prf), vu = (prf * lam) / 4;
    const rmax = (numr / (den * Nw * 10 ** ((det - ig) / 10))) ** 0.25;
    const warnings = R > Ru ? ['Target range exceeds the unambiguous range c/(2·PRF).'] : [];
    const rk = linspace(0.5, Math.max(150, (R / 1000) * 2.2), 300);
    const prs = rk.map((r) => 10 * Math.log10(Math.max((numr / (den * (r * 1000) ** 4)) * 1000, 1e-25)));
    const span = prf / 2000, df = linspace(-span, span, 500), sw = Math.max(0.05, 0.02 * span);
    const rnd = rng(8);
    const spec = df.map((x) => -45 + 1.2 * rnd.normal() + 40 * Math.exp(-0.5 * ((x - fdA / 1000) / sw) ** 2) + 25 * 0.8 * Math.exp(-0.5 * (x / (sw * 0.8)) ** 2));
    const detected = snrI >= det;
    return {
      sections: [{ title: 'Radar performance', rows: [
        row('Wavelength λ', `${fix(lam * 1000, 2)} mm`),
        row('Range resolution cτ/2', `${fix((C0 * tau) / 2, 2)} m`),
        row('Unambiguous range', `${fix(Ru / 1000, 2)} km`),
        row('Unambiguous velocity', `±${fix(vu, 2)} m/s`),
        row('Doppler true / apparent', `${fix(fd / 1000, 3)} / ${fix(fdA / 1000, 3)} kHz`),
        row('Rx noise floor kT₀BF', `${fix(NdBm, 2)} dBm`),
        row('Target echo power', `${fix(prdBm, 2)} dBm`),
        row('Single-pulse SNR', `${fix(snr1, 2)} dB`),
        row(`Integrated SNR (${n} pulses)`, `${fix(snrI, 2)} dB`, 'strong'),
        row('Max detection range', `${fix(rmax / 1000, 2)} km (threshold ${fix(det, 2)} dB)`, 'strong'),
        row('Detection status', detected ? 'Target detected' : 'Below threshold', detected ? 'ok' : 'bad'),
      ] }],
      notes: ['Nonfluctuating (Swerling 0) target. The Doppler spectrum is an illustrative picture (noise + clutter + target line), not a simulation.'],
      warnings,
      plots: [
        { id: 'rad-pr', title: 'Echo power vs range (1/R⁴)', xLabel: 'Range (km)', yLabel: 'dBm', series: [
          { name: 'Echo power', x: rk, y: prs, color: 'accent' }, { name: 'Target', x: [R / 1000], y: [prdBm], type: 'scatter', size: 5, color: 'danger' }],
          hlines: [{ v: NdBm, color: 'warn', label: 'noise floor' }] },
        { id: 'rad-dop', title: 'Pulse-Doppler spectrum (illustrative)', xLabel: 'Doppler (kHz)', yLabel: 'dB', series: [
          { name: 'Spectrum', x: df, y: spec, color: 'green', width: 1.4 }, { name: 'Target return', x: [fdA / 1000], y: [Math.max(...spec)], type: 'scatter', size: 5, color: 'danger' }],
          vlines: [{ v: 0, color: 'text-muted' }] },
        { id: 'rad-snr', title: 'SNR vs range', xLabel: 'Range (km)', yLabel: 'dB', series: [
          { name: 'Single pulse', x: rk, y: prs.map((v) => v - NdBm), color: 'text-muted', dash: true },
          { name: `Integrated (${n})`, x: rk, y: prs.map((v) => v - NdBm + ig), color: 'violet' },
          { name: 'Target', x: [R / 1000], y: [snrI], type: 'scatter', size: 5, color: 'green' }],
          hlines: [{ v: det, color: 'danger', label: 'detection threshold' }] },
      ],
    };
  },
};
