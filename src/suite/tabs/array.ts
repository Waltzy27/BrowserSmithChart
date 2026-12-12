/** Tab: uniform linear phased array (port of Python Tab 7, with the array-factor phase bug fixed). */
import { fix } from '../../math/units';
import { C0, linspace, trapz, interp } from '../num';
import { chebwin, hamming, hann, blackman } from '../windows';
import type { TabDef } from '../types';
import { num, str, row } from './common';

/** Contiguous half-power beamwidth around the peak, linear interpolation at the −3 dB crossings. */
export function contiguousHpbw(ang: number[], pw: number[]): number {
  let i = 0; for (let k = 1; k < pw.length; k++) if (pw[k] > pw[i]) i = k;
  const peak = pw[i]; if (!(peak > 0)) return NaN;
  const th = peak / 2; let lo = i, hi = i;
  while (lo > 0 && pw[lo - 1] >= th) lo--;
  while (hi < pw.length - 1 && pw[hi + 1] >= th) hi++;
  const left = lo === 0 ? ang[0] : interp(th, [pw[lo - 1], pw[lo]], [ang[lo - 1], ang[lo]]);
  const right = hi === pw.length - 1 ? ang[hi] : interp(th, [pw[hi + 1], pw[hi]], [ang[hi + 1], ang[hi]]);
  return right - left;
}

export function weights(N: number, win: string, sll: number): number[] {
  const w = N === 1 || win === 'uniform' ? new Array<number>(N).fill(1) : win === 'cheb' ? chebwin(N, sll) : win === 'hamming' ? hamming(N) : win === 'hann' ? hann(N) : blackman(N);
  const m = Math.max(...w);
  return w.map((v) => v / m);
}

/** Array factor |AF(θ)| normalised to Σw: AF = Σ wₙ exp(j n (k d sinθ + β)). */
export function arrayFactor(w: number[], dLam: number, beta: number, thetaRad: number): number {
  const u = 2 * Math.PI * dLam * Math.sin(thetaRad) + beta;
  let re = 0, im = 0, s = 0;
  w.forEach((wn, n) => { re += wn * Math.cos(n * u); im += wn * Math.sin(n * u); s += wn; });
  return Math.hypot(re, im) / Math.max(s, 1e-12);
}

export function elementPattern(kind: string, th: number): number {
  const deg = (Math.abs(th) * 180) / Math.PI;
  if (kind === 'iso') return 1;
  if (kind === 'cos') return deg <= 90 ? Math.cos(th) : 1e-4;
  if (kind === 'cos15') return deg <= 90 ? Math.max(Math.cos(th), 0) ** 1.5 : 1e-4;
  // half-wave dipole along the array axis: cos(π/2·sinθ)/cosθ (θ from broadside); peak value 1 at θ = 0
  const den = Math.abs(Math.cos(th)) < 1e-5 ? 1e-5 : Math.cos(th);
  return Math.abs(Math.cos(0.5 * Math.PI * Math.sin(th)) / den);
}

export const arrayTab: TabDef = {
  id: 'array', label: 'Phased Array', title: 'Phased array synthesis',
  intro: 'Uniform linear array with progressive phase steering, amplitude tapers and element patterns. This system tab keeps its own frequency.',
  groups: [
    { title: 'Array', fields: [
      { kind: 'num', key: 'f', label: 'Frequency', unit: 'Hz', def: 10e9, eng: true, min: 1e3 },
      { kind: 'num', key: 'N', label: 'Elements N', def: 16, int: true, min: 1, max: 256 },
      { kind: 'num', key: 'd', label: 'Spacing d', unit: 'λ', def: 0.5, min: 0.01 },
      { kind: 'num', key: 'steer', label: 'Steering angle θ0', unit: '°', def: 20, min: -90, max: 90 },
      { kind: 'num', key: 'extra', label: 'Extra phase per element', unit: '°', def: 0 },
      { kind: 'select', key: 'elem', label: 'Element pattern', def: 'iso', options: [['iso', 'Isotropic'], ['cos', 'Cosine patch (cos θ, front)'], ['cos15', 'High-gain patch (cos^1.5 θ)'], ['dipole', 'Half-wave dipole (collinear)']] },
      { kind: 'select', key: 'win', label: 'Amplitude taper', def: 'uniform', options: [['uniform', 'Uniform'], ['cheb', 'Dolph–Chebyshev'], ['hamming', 'Hamming'], ['hann', 'Hann'], ['blackman', 'Blackman']] },
      { kind: 'num', key: 'sll', label: 'Chebyshev sidelobe level', unit: 'dB', def: 30, min: 1, showIf: (p) => p.win === 'cheb' },
      { kind: 'num', key: 'floor', label: 'Plot floor', unit: 'dB', def: -45, max: -5 },
    ] },
  ],
  compute(p) {
    const lam = C0 / num(p, 'f'), N = Math.round(num(p, 'N')), dLam = num(p, 'd'), th0 = (num(p, 'steer') * Math.PI) / 180, floor = num(p, 'floor');
    const w = weights(N, str(p, 'win'), num(p, 'sll'));
    const beta = -2 * Math.PI * dLam * Math.sin(th0) + (num(p, 'extra') * Math.PI) / 180;
    const thDeg = linspace(-180, 180, 1441), th = thDeg.map((d) => (d * Math.PI) / 180);
    const af = th.map((t) => arrayFactor(w, dLam, beta, t));
    let ep = th.map((t) => elementPattern(str(p, 'elem'), t));
    if (str(p, 'elem') === 'dipole') { const m = Math.max(...ep); ep = ep.map((v) => v / Math.max(m, 1e-12)); }
    const tot = af.map((a, i) => a * ep[i]), tm = Math.max(...tot, 1e-12), tn = tot.map((v) => v / tm);
    const db = (v: number) => Math.max(20 * Math.log10(Math.max(v, 1e-12)), floor);
    const fwd = thDeg.map((d, i) => [d, i] as [number, number]).filter(([d]) => d >= -90 && d <= 90).map(([, i]) => i);
    const thF = fwd.map((i) => thDeg[i]), pF = fwd.map((i) => tn[i] ** 2);
    let pk = 0; fwd.forEach((i, k) => { if (tn[i] > tn[fwd[pk]]) pk = k; });
    const hpbw = contiguousHpbw(thF, pF);
    const prad = trapz(pF.map((v, k) => v * Math.cos((thF[k] * Math.PI) / 180)), thF.map((d) => (d * Math.PI) / 180));
    const D = 2 / Math.max(prad, 1e-9);
    const sw = w.reduce((a, b) => a + b, 0), sw2 = w.reduce((a, b) => a + b * b, 0);
    const gl = 1 / (1 + Math.abs(Math.sin(th0))), grating = dLam >= gl && N > 1;
    const r = (v: number) => (db(v) - floor) / -floor;
    const phases = w.map((_, n) => { const a = n * beta; return Math.atan2(Math.sin(a), Math.cos(a)); });
    return {
      sections: [{ title: 'Array summary', rows: [
        row('Wavelength λ', `${fix(lam * 1000, 2)} mm`),
        row('Element spacing', `${fix(dLam * lam * 1000, 2)} mm (${fix(dLam, 3)} λ)`),
        row('Aperture (N − 1)d', `${fix((N - 1) * dLam * lam * 1000, 2)} mm`),
        row('Progressive phase β', `${fix((beta * 180) / Math.PI, 2)}° / element`),
        row('Main-beam peak', `${fix(thF[pk], 2)}°`, 'strong'),
        row('Half-power beamwidth', `${fix(hpbw, 2)}°`, 'strong'),
        row('Directivity (symmetry estimate)', `${fix(10 * Math.log10(Math.max(D, 1e-6)), 2)} dBi`),
        row('Taper efficiency', `${fix((100 * sw * sw) / (N * sw2), 1)} %`),
        row('Grating-lobe-free limit', `d < ${fix(gl, 3)} λ`),
        row('Grating lobes', grating ? 'Present: reduce spacing or scan angle' : 'None', grating ? 'bad' : 'ok'),
      ] }],
      notes: ['Directivity assumes a pattern rotationally symmetric about the boresight axis (2 / ∫P cosθ dθ over the front half); patch presets are cut-only approximations.'],
      plots: [
        { id: 'pa-polar', title: 'Polar pattern (normalised dB)', kind: 'polar', polarFloor: floor, series: [
          { name: 'Element', x: ep.map((v, i) => r(v) * Math.sin(th[i])), y: ep.map((v, i) => r(v) * Math.cos(th[i])), color: 'warn', dash: true, width: 1.4 },
          { name: 'Total', x: tn.map((v, i) => r(v) * Math.sin(th[i])), y: tn.map((v, i) => r(v) * Math.cos(th[i])), color: 'green' }] },
        { id: 'pa-rect', title: 'Pattern: array factor, element and total', xLabel: 'θ (deg)', yLabel: 'dB', yRange: [floor, 2], series: [
          { name: 'Element', x: thF, y: fwd.map((i) => db(ep[i])), color: 'warn', dash: true, width: 1.4 },
          { name: 'Array factor', x: thF, y: fwd.map((i) => db(af[i])), color: 'accent', width: 1.5 },
          { name: 'Total', x: thF, y: fwd.map((i) => db(tn[i])), color: 'green' }], hlines: [{ v: -3, color: 'danger' }] },
        { id: 'pa-weights', title: 'Element excitation (amplitude and wrapped phase)', xLabel: 'Element n', yLabel: 'Weight / rad', wide: true, height: 220, series: [
          { name: 'Amplitude', x: w.map((_, i) => i + 1), y: w, color: 'green', marker: true },
          { name: 'Phase (rad)', x: w.map((_, i) => i + 1), y: phases, color: 'danger', dash: true, marker: true }] },
      ],
    };
  },
};
