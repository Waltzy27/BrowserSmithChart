/**
 * Golden values: default-parameter readouts of the Python RF Master Suite v18 (run headless),
 * plus textbook cross-checks (Pozar 4th ed.) and scipy references for the signal-processing pieces.
 */
import { describe, it, expect } from 'vitest';
import welchRef from './fixtures/suite/welchref.json';
import { tabById, makeCtx, computeTab, suiteReport, sanitizeParams, resolveParams, SUITE_TABS } from '../src/suite/registry';
import type { Params, SuiteState, TabResult } from '../src/suite/types';
import { STACKUP_PRESETS, type Stackup } from '../src/tl/stackup';
import { DEFAULT_CHAIN } from '../src/suite/tabs/chain';
import { welch } from '../src/suite/tabs/modulation';
import { stripline, cpw } from '../src/suite/tabs/tlines';

const suite = (params: Record<string, Params> = {}): SuiteState => ({ params, chain: DEFAULT_CHAIN.map((s) => ({ ...s })), network: null });
function run(id: string, f0 = 2.45e9, params: Params = {}, stackup: Stackup = STACKUP_PRESETS[0]): TabResult {
  const r = computeTab(tabById(id)!, makeCtx(suite({ [id]: params }), f0, 50, stackup));
  expect(r.error, `${id} error`).toBeUndefined();
  return r;
}
/** Value text of the first row whose label starts with `label`. */
function val(r: TabResult, label: string): string {
  for (const s of r.sections) for (const x of s.rows) if (x[0].startsWith(label)) return x[1];
  throw new Error(`row "${label}" not found in ${r.sections.map((s) => s.rows.map((x) => x[0]).join(', ')).join(' / ')}`);
}
/** All numbers in a readout string (handles the typographic minus). */
const nums = (s: string) => (s.replace(/−/g, '-').match(/-?\d+(\.\d+)?(e[-+]?\d+)?/g) ?? []).map(Number);

describe('Python RF Master Suite golden readouts', () => {
  it('Network (marker 2406 MHz)', () => {
    const r = run('network', 2.4e9);
    expect(val(r, 'S11')).toBe('−5.13 dB ∠ 107.6°');
    expect(val(r, 'S21')).toBe('−2.14 dB ∠ −142.7°');
    expect(val(r, 'S22')).toBe('−4.45 dB ∠ 142.5°');
    expect(val(r, 'VSWR')).toBe('3.49 : 1');
    expect(val(r, 'Zin')).toBe('21.09 + j32.15 Ω');
  });
  it('RF chain', () => {
    const r = run('chain');
    expect(nums(val(r, 'Total gain'))[0]).toBe(27.8);
    expect(nums(val(r, 'Cascaded NF'))[0]).toBe(5.39);
    expect(nums(val(r, 'Cascaded OIP3'))[0]).toBe(31.74);
    expect(nums(val(r, 'Cascaded OP1dB'))[0]).toBe(18.97);
    expect(nums(val(r, 'Output power'))[0]).toBe(-37.2);
    expect(nums(val(r, 'Output SNR'))[0]).toBe(30.57);
    expect(val(r, 'Spur-free DR')).toContain('66.34 dB');
  });
  it('Propagation', () => {
    const r = run('propagation');
    expect(val(r, 'FSPL')).toBe('111.68 dB');
    expect(val(r, 'Net Rx power')).toBe('−73.30 dBm');
  });
  it('Filters L-match at 1 GHz', () => {
    const r = run('filters', 1e9);
    expect(val(r, 'Solution 1')).toBe('series L = 14.0618 nH; shunt C = 1.2293 pF');
    expect(val(r, 'Solution 2')).toBe('series C = 1.8014 pF; shunt L = 16.8923 nH');
  });
  it('Phased array 16 el, 0.5 λ, 20° steer', () => {
    const r = run('array');
    expect(val(r, 'Main-beam peak')).toBe('20.00°');
    expect(nums(val(r, 'Half-power beamwidth'))[0]).toBeCloseTo(6.8, 1);
  });
  it('Radar', () => { expect(val(run('radar'), 'Max detection range')).toContain('76.21 km'); });
  it('Amp stability (marker 2408.4 MHz)', () => {
    const r = run('amp', 2.4e9);
    expect(val(r, 'K / |Δ| / μ')).toBe('0.369 / 0.480 / 0.442');
    expect(val(r, 'MSG / |S21|²')).toBe('19.74 dB / 14.85 dB');
  });
  it('Power amplifier', () => {
    const r = run('pa');
    expect(nums(val(r, 'Cripps Ropt'))[0]).toBe(11.65);
    expect(nums(val(r, 'RF output power'))[0]).toBe(26.82);
    expect(nums(val(r, 'Drain efficiency'))[0]).toBe(58.97);
    expect(nums(val(r, 'PAE'))[0]).toBe(56.63);
  });
  it('Oscillator', () => { expect(val(run('osc'), 'Loaded candidate f')).toContain('1057.473 MHz'); });
  it('PLL 2nd order', () => {
    const r = run('pll');
    expect(val(r, 'R1')).toBe('334.9 Ω');
    expect(val(r, 'C1')).toBe('15.073 nF');
    expect(val(r, 'C2')).toBe('1.664 nF');
    expect(val(r, 'RMS time jitter')).toContain('325.5 fs');
  });
  it('PLL 3rd order (min-norm fit, within 0.05 % of Python)', () => {
    const r = run('pll', 2.45e9, { ord: '3' });
    const near = (x: number, v: number, tol = 5e-4) => expect(Math.abs(x / v - 1)).toBeLessThan(tol);
    near(nums(val(r, 'R1'))[0], 326.6); near(nums(val(r, 'C1'))[0], 25.470); near(nums(val(r, 'C2'))[0], 989.59);
    const r3c3 = nums(val(r, 'R3 / C3'));
    near(r3c3[0], 1.608, 1e-3); near(r3c3[1], 197.92);
    expect(Math.abs(nums(val(r, 'RMS time jitter'))[0] / 346.2 - 1)).toBeLessThan(1e-3);
  });
  it('Stabilization & bias (marker 2408.4 MHz)', () => {
    const r = run('stabbias', 2.4e9);
    expect(val(r, 'K @')).toContain('0.369 → 0.471');
    expect(val(r, 'RC / RE')).toBe('220.0 Ω / 59.4 Ω');
    expect(val(r, 'R1 / R2')).toContain('3.56 kΩ / 0.88 kΩ');
    expect(nums(val(r, 'Stability factor S'))[0]).toBe(11.52);
    expect(val(r, 'Choke SRF')).toBe('2595.5 MHz');
    expect(val(r, 'Insertion loss')).toBe('0.025 dB');
    expect(val(r, 'Return loss')).toBe('25.8 dB');
    expect(val(r, 'RF-to-DC isolation')).toBe('39.8 dB');
  });
  it('Nonlinear', () => {
    const r = run('nonlinear');
    expect(nums(val(r, 'Fundamental Pout'))[0]).toBe(12.83);
    expect(nums(val(r, 'IM3 / IM5'))[0]).toBe(-29.59);
    expect(nums(val(r, 'IIP3 / OIP3'))[1]).toBe(34.27);
    expect(nums(val(r, 'SFDR'))[0]).toBe(96.18);
  });
  it('Distributed single stub (manual ε_eff 2.75)', () => {
    const r = run('dist', 2.45e9, { eesrc: 'manual' });
    expect(val(r, 'Distance d')).toContain('0.1523 λ');
    expect(val(r, 'Stub length l')).toContain('0.3517 λ');
    expect(val(r, 'Stub susceptance')).toBe('−26.932 mS');
    expect(val(r, '10 dB return-loss bandwidth')).toBe('16.7 %');
  });
  it('Couplers: Wilkinson, branch-line, rat-race (Pozar 7.3, 7.5, 7.8)', () => {
    const w = run('dist', 2.45e9, { eesrc: 'manual', mode: 'wilk' });
    expect(val(w, 'Arm impedances')).toBe('70.71 Ω / 70.71 Ω');
    expect(val(w, 'Isolation resistor')).toBe('100.00 Ω');
    expect(val(w, '|S21| / |S31|')).toBe('−3.01 dB / −3.01 dB');
    const b = run('dist', 2.45e9, { eesrc: 'manual', mode: 'bl' });
    expect(val(b, 'Series arms')).toBe('35.35 Ω');
    expect(val(b, 'Phase difference')).toContain('90.00°');
    const rr = run('dist', 2.45e9, { eesrc: 'manual', mode: 'rr' });
    expect(val(rr, 'Phase Σ / Δ')).toBe('0.00° / 180.00°');
    expect(val(rr, '|S11| / |S41|')).toBe('< −100 dB / < −100 dB');
  });
  it('Utilities', () => {
    const r = run('utilities');
    expect(val(r, 'V rms')).toBe('0.223607 V');
    expect(val(r, 'Return loss')).toContain('13.979 dB');
    expect(val(r, 'Mismatch loss')).toBe('0.1773 dB');
    expect(val(r, 'Skin depth')).toBe('1.3351 µm');
    expect(val(r, 'Surface resistance')).toBe('12.914 mΩ/sq');
    expect(val(r, 'Hammerstad')).toContain('1.2965×');
    expect(val(r, 'Shunt R1')).toContain('96.25 Ω');
    expect(val(r, 'Series R2')).toContain('71.15 Ω');
  });
});

describe('textbook and scipy cross-checks', () => {
  it('Pozar Example 3.5 stripline (b = 0.32 cm, εr 2.2, W = 0.266 cm, 10 GHz)', () => {
    const t = 0.01e-3, s = { er: 2.2, h: (3.2e-3 - t) / 2, t, tanD: 0.001, sigma: 5.813e7, rough: 0 };
    const m = stripline(2.66e-3, s, 10e9);
    if (typeof m === 'string') throw new Error(m);
    expect(m.z0).toBeCloseTo(50, 0);
    expect(m.alphaD).toBeCloseTo(0.155, 3);
    expect(m.alphaC).toBeCloseTo(0.122, 2);
    expect(m.lambdaG * 100).toBeCloseTo(2.02, 2);
  });
  it('CPW tends to ε_eff = (εr + 1)/2 on a thick substrate', () => {
    const m = cpw(0.5e-3, 0.2e-3, { er: 9.8, h: 50e-3, t: 0, tanD: 0, sigma: 5.8e7, rough: 0 }, 1e9);
    if (typeof m === 'string') throw new Error(m);
    expect(m.eeff).toBeCloseTo(5.4, 3);
  });
  it('Welch PSD matches scipy.signal.welch (two-sided, nperseg 256)', () => {
    const W = welchRef as { re: number[]; im: number[]; f: number[]; p: number[] };
    const r = welch(W.re, W.im, 40, 256);
    r.f.forEach((f, i) => expect(f).toBeCloseTo(W.f[i], 10));
    r.p.forEach((p, i) => expect(Math.abs(p / W.p[i] - 1)).toBeLessThan(1e-9));
  });
});

describe('registry', () => {
  it('every tab computes with defaults and the report covers every tab', () => {
    const ctx = makeCtx(suite(), 2.45e9, 50, STACKUP_PRESETS[0]);
    for (const t of SUITE_TABS) expect(computeTab(t, ctx).error, t.id).toBeUndefined();
    const rep = suiteReport(ctx);
    for (const t of SUITE_TABS) expect(rep).toContain(`==== ${t.title} ====`);
  });
  it('stored params are validated; shared fields follow the app-wide f0 / Z0', () => {
    const t = tabById('utilities')!;
    expect(sanitizeParams(t, { pmode: 'bogus', pval: 'x', mval: 2, extra: 1 })).toEqual({ mval: 2 });
    const p = resolveParams(t, { f0: 1, z0: 75 }, 3e9, 75);
    expect(p.f0).toBe(3e9); expect(p.z0).toBe(75);
  });
});
