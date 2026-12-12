/**
 * Tab: RF unit converters and attenuator pads (port of Python Tab 17).
 * Power/voltage at a reference Z0; VSWR/RL/|Γ|/mismatch; wavelength, skin depth δ = 1/√(πfμσ), Rs = 1/(σδ)
 * and the Hammerstad roughness factor; Π, T, bridged-T and minimum-loss L pads with exact dissipation.
 */
import { fix } from '../../math/units';
import { C0, MU0 } from '../num';
import type { TabDef, Row } from '../types';
import { num, str, row } from './common';

const g6 = (x: number) => (Number.isFinite(x) ? Number(x.toPrecision(6)).toString().replace('-', '−') : '∞');
const sgn = (x: number, d: number) => `${x >= 0 ? '+' : ''}${fix(x, d)}`;

export function powerLevels(mode: string, v: number, z0: number): Row[] | string {
  let pw: number;
  switch (mode) {
    case 'dbm': pw = 10 ** ((v - 30) / 10); break;
    case 'w': if (v <= 0) return 'Power in W must be positive; use dBm for logarithmic levels.'; pw = v; break;
    case 'mw': if (v <= 0) return 'Power in mW must be positive.'; pw = v * 1e-3; break;
    case 'vrms': pw = Math.max((v * v) / z0, 1e-21); break;
    case 'vpk': pw = Math.max((v / Math.SQRT2) ** 2 / z0, 1e-21); break;
    case 'vpp': pw = Math.max((v / (2 * Math.SQRT2)) ** 2 / z0, 1e-21); break;
    case 'dbv': pw = Math.max(10 ** (v / 10) / z0, 1e-21); break;
    default: pw = Math.max((10 ** (v / 20) * 1e-6) ** 2 / z0, 1e-21);
  }
  const vr = Math.sqrt(pw * z0);
  return [
    row('Power', `${sgn(10 * Math.log10(pw * 1e3), 3)} dBm | ${sgn(10 * Math.log10(pw), 3)} dBW`, 'strong'),
    row('Power (W / mW)', `${g6(pw)} W | ${g6(pw * 1e3)} mW`),
    row('V rms', `${g6(vr)} V`, 'strong'), row('V peak', `${g6(vr * Math.SQRT2)} V`), row('V peak-to-peak', `${g6(2 * Math.SQRT2 * vr)} V`),
    row('dBV / dBµV', `${sgn(20 * Math.log10(Math.max(vr, 1e-18)), 3)} dBV | ${sgn(20 * Math.log10(Math.max(vr * 1e6, 1e-18)), 3)} dBµV`),
    row('RMS current', `${Number(((vr / z0) * 1e3).toPrecision(4))} mA`),
  ];
}

export function mismatch(mode: string, v: number): Row[] {
  let g: number;
  switch (mode) {
    case 'vswr': { const s = Math.max(1, v); g = (s - 1) / (s + 1); break; }
    case 'rl': g = 10 ** (-Math.max(0, Math.abs(v)) / 20); break;
    case 'gamma': g = Math.min(Math.max(v, 0), 1); break;
    case 'ml': g = Math.sqrt(Math.max(0, 1 - 10 ** (-Math.max(0, Math.abs(v)) / 10))); break;
    default: g = Math.sqrt(Math.min(Math.max(v / 100, 0), 1));
  }
  g = Math.min(Math.max(g, 0), 1);
  const vswr = g < 1 ? (1 + g) / (1 - g) : Infinity, rl = g > 0 ? -20 * Math.log10(g) : Infinity, ml = g < 1 ? -10 * Math.log10(1 - g * g) : Infinity;
  const f = (x: number, d: number) => (Number.isFinite(x) ? fix(x, d) : '∞');
  return [
    row('VSWR', `${f(vswr, 4)} : 1`, 'strong'), row('Return loss', `${f(rl, 3)} dB (|S11| = ${Number.isFinite(rl) ? fix(-rl, 3) : '−∞'} dB)`, 'strong'),
    row('|Γ|', fix(g, 5)), row('Mismatch loss', `${f(ml, 4)} dB`),
    row('Reflected / accepted power', `${fix(100 * g * g, 3)} % / ${fix(100 - 100 * g * g, 3)} %`),
  ];
}

export function skin(f: number, er: number, sigma: number, mur: number, rq: number): Row[] {
  const lam0 = (C0 / f) * 1e3, vp = C0 / Math.sqrt(er), lg = (vp / f) * 1e3;
  const d = 1 / Math.sqrt(Math.PI * f * MU0 * mur * sigma), rs = (1 / (sigma * d)) * 1e3;
  const k = 1 + (2 / Math.PI) * Math.atan(1.4 * (rq / Math.max(d, 1e-12)) ** 2);
  return [
    row('Free-space λ0', `${fix(lam0, 3)} mm (λ0/4 = ${fix(lam0 / 4, 3)} mm)`),
    row('Guided λg', `${fix(lg, 3)} mm (λg/4 = ${fix(lg / 4, 3)} mm, λg/2 = ${fix(lg / 2, 3)} mm)`, 'strong'),
    row('Phase velocity / VF', `${fix(vp / 1e8, 4)}×10⁸ m/s (${fix(100 / Math.sqrt(er), 2)} % of c)`),
    row('Skin depth δ', `${fix(d * 1e6, 4)} µm`, 'strong'), row('Surface resistance Rs', `${fix(rs, 3)} mΩ/sq`),
    row('Hammerstad roughness Ksr', `${fix(k, 4)}× (effective Rs ${fix(rs * k, 3)} mΩ/sq)`),
  ];
}

export function pad(mode: string, adb: number, z1: number, z2: number, pin: number): Row[] {
  const K = 10 ** (adb / 20), pout = pin / (K * K), heat = pin - pout;
  const W = (x: number) => `${fix(x, 4)} W`;
  if (mode === 'pi') {
    const rsh = (z1 * (K + 1)) / Math.max(K - 1, 1e-9), rse = (z1 * (K * K - 1)) / (2 * K), vi = Math.sqrt(pin * z1), vo = vi / K;
    return [row('Shunt R1 (in)', `${fix(rsh, 2)} Ω (dissipates ${W((vi * vi) / rsh)})`, 'strong'), row('Series R2', `${fix(rse, 2)} Ω (dissipates ${W((vi - vo) ** 2 / rse)})`, 'strong'),
      row('Shunt R3 (out)', `${fix(rsh, 2)} Ω (dissipates ${W((vo * vo) / rsh)})`, 'strong'), row('Total heat / Pout', `${W(heat)} / ${W(pout)}`)];
  }
  if (mode === 'tee') {
    const rse = (z1 * (K - 1)) / (K + 1), rsh = (z1 * 2 * K) / Math.max(K * K - 1, 1e-9), ii = Math.sqrt(pin / z1), io = ii / K;
    return [row('Series R1 (in)', `${fix(rse, 2)} Ω (dissipates ${W(ii * ii * rse)})`, 'strong'), row('Shunt R2', `${fix(rsh, 2)} Ω (dissipates ${W((ii - io) ** 2 * rsh)})`, 'strong'),
      row('Series R3 (out)', `${fix(rse, 2)} Ω (dissipates ${W(io * io * rse)})`, 'strong'), row('Total heat / Pout', `${W(heat)} / ${W(pout)}`)];
  }
  if (mode === 'bt') {
    const rb = z1 * (K - 1), rsh = z1 / Math.max(K - 1, 1e-9), vi = Math.sqrt(pin * z1), vo = vi / K, vm = (vi + vo) / (K + 1);
    return [row('Bridge R', `${fix(rb, 2)} Ω (dissipates ${W((vi - vo) ** 2 / Math.max(rb, 1e-12))})`, 'strong'), row('Shunt R', `${fix(rsh, 2)} Ω (dissipates ${W((vm * vm) / Math.max(rsh, 1e-12))})`, 'strong'),
      row('2 × fixed arms Z0', `${fix(z1, 2)} Ω (in ${W((vi - vm) ** 2 / z1)}, out ${W((vm - vo) ** 2 / z1)})`), row('Total heat / Pout', `${W(heat)} / ${W(pout)}`)];
  }
  const hi = Math.max(z1, z2), lo = Math.min(z1, z2);
  if (Math.abs(hi - lo) < 1e-6) return [row('Minimum-loss L pad', 'Z1 = Z2: no matching pad needed (0 dB)')];
  const rse = Math.sqrt(hi * (hi - lo)), rsh = lo * Math.sqrt(hi / (hi - lo)), ml = 20 * Math.log10(Math.sqrt(hi / lo) + Math.sqrt(hi / lo - 1)), po = pin * 10 ** (-ml / 10);
  return [row('Minimum insertion loss', `${fix(ml, 3)} dB`, 'strong'),
    row(`Series R (${z1 >= z2 ? 'port 1' : 'port 2'}, ${fix(hi, 0)} Ω side)`, `${fix(rse, 2)} Ω`, 'strong'),
    row(`Shunt R (${z1 >= z2 ? 'port 2' : 'port 1'}, ${fix(lo, 0)} Ω side)`, `${fix(rsh, 2)} Ω`, 'strong'),
    row('Output power / heat', `${W(po)} / ${W(pin - po)}`)];
}

const METALS: Array<[string, string, number, number]> = [['cu', 'Copper (5.80e7 S/m)', 5.8e7, 1], ['ag', 'Silver (6.30e7 S/m)', 6.3e7, 1], ['au', 'Gold (4.10e7 S/m)', 4.1e7, 1],
  ['al', 'Aluminium (3.50e7 S/m)', 3.5e7, 1], ['ni', 'Nickel (1.43e7 S/m, µr 100)', 1.43e7, 100], ['brass', 'Brass (1.50e7 S/m)', 1.5e7, 1], ['custom', 'Custom', NaN, NaN]];
const PADS: Array<[string, string]> = [['pi', 'Symmetric Π pad'], ['tee', 'Symmetric T pad'], ['bt', 'Bridged-T pad'], ['ml', 'Minimum-loss L pad (Z1 → Z2)']];

export const utilitiesTab: TabDef = {
  id: 'utilities', label: 'Utilities', title: 'RF utilities & attenuator pads',
  intro: 'Power and voltage levels at the app-wide Z0, VSWR / return-loss conversions, wavelength and conductor skin depth at the app-wide f0, and resistive attenuator pads with per-resistor dissipation. The report action exports every tab’s readouts.',
  groups: [
    { title: 'Power & voltage', fields: [
      { kind: 'num', key: 'z0', label: 'Reference Z0', unit: 'Ω', def: 50, shared: 'Z0', min: 0.01 },
      { kind: 'select', key: 'pmode', label: 'Input quantity', def: 'dbm', options: [['dbm', 'dBm'], ['w', 'W'], ['mw', 'mW'], ['vrms', 'V rms'], ['vpk', 'V peak'], ['vpp', 'V peak-to-peak'], ['dbv', 'dBV'], ['dbuv', 'dBµV']] },
      { kind: 'num', key: 'pval', label: 'Value', def: 0, digits: 6 },
    ] },
    { title: 'Mismatch', fields: [
      { kind: 'select', key: 'mmode', label: 'Input quantity', def: 'vswr', options: [['vswr', 'VSWR'], ['rl', 'Return loss (dB)'], ['gamma', '|Γ|'], ['ml', 'Mismatch loss (dB)'], ['refl', 'Reflected power (%)']] },
      { kind: 'num', key: 'mval', label: 'Value', def: 1.5, digits: 6 },
    ] },
    { title: 'Wavelength & skin depth', fields: [
      { kind: 'num', key: 'f0', label: 'Frequency f0', unit: 'Hz', def: 2.45e9, eng: true, shared: 'f0', min: 1 },
      { kind: 'num', key: 'er', label: 'ε_r / ε_eff', def: 3.48, min: 1 },
      { kind: 'select', key: 'metal', label: 'Conductor', def: 'cu', options: METALS.map(([k, l]) => [k, l] as [string, string]),
        onPick: (v) => { const m = METALS.find((x) => x[0] === v); return m && Number.isFinite(m[2]) ? { sigma: m[2], mur: m[3] } : {}; } },
      { kind: 'num', key: 'sigma', label: 'Conductivity σ', unit: 'S/m', def: 5.8e7, eng: true, min: 1 },
      { kind: 'num', key: 'mur', label: 'Relative permeability µr', def: 1, min: 0.01 },
      { kind: 'num', key: 'rq', label: 'RMS roughness Rq', unit: 'm', def: 0.8e-6, eng: true, min: 0 },
    ] },
    { title: 'Attenuator pad', fields: [
      { kind: 'select', key: 'pad', label: 'Topology', def: 'pi', options: PADS },
      { kind: 'num', key: 'adb', label: 'Attenuation', unit: 'dB', def: 10, min: 0.01, max: 100, showIf: (p) => p.pad !== 'ml' },
      { kind: 'num', key: 'z1', label: 'Z0 / port Z1', unit: 'Ω', def: 50, min: 0.01 },
      { kind: 'num', key: 'z2', label: 'Port Z2', unit: 'Ω', def: 75, min: 0.01, showIf: (p) => p.pad === 'ml' },
      { kind: 'num', key: 'pin', label: 'Input power', unit: 'W', def: 1, min: 0 },
    ] },
  ],
  compute(p, ctx) {
    const pl = powerLevels(str(p, 'pmode'), num(p, 'pval'), ctx.Z0);
    const padName = PADS.find((x) => x[0] === str(p, 'pad'))![1];
    return {
      sections: [
        { title: `Equivalent levels (Z0 = ${fix(ctx.Z0, 1)} Ω)`, rows: typeof pl === 'string' ? [row('Error', pl, 'bad')] : pl },
        { title: 'Mismatch conversion', rows: mismatch(str(p, 'mmode'), num(p, 'mval')) },
        { title: 'Wavelength & conductor', rows: skin(ctx.f0, num(p, 'er'), num(p, 'sigma'), num(p, 'mur'), num(p, 'rq')) },
        { title: str(p, 'pad') === 'ml' ? padName : `${padName} (${fix(num(p, 'adb'), 2)} dB @ ${fix(num(p, 'z1'), 1)} Ω)`, rows: pad(str(p, 'pad'), num(p, 'adb'), num(p, 'z1'), num(p, 'z2'), num(p, 'pin')) },
      ],
      notes: ['Accepted power is the fraction not reflected; it is not necessarily radiated or delivered past further losses.'],
      plots: [],
    };
  },
};
