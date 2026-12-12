/**
 * Tab: resistive stabilization, DC bias synthesis and RF bias tee (port of Python Tab 14).
 * Stabilization is an exact ABCD cascade [Rp,in][Rs,in][device][Rs,out][Rp,out] (Pozar Table 4.1/4.2).
 */
import { c, add, div, mul, scale, abs, type Complex } from '../../math/complex';
import { fix } from '../../math/units';
import { linspace, nearestIndex } from '../num';
import type { TabDef, Params, Ctx } from '../types';
import { num, str, bool, row, MHz, abcdMul, seriesZ, shuntY, sToAbcd, abcdToS, type ABCD, type M2 } from './common';
import { ampDevice, stabMetrics, type TwoPort } from './amp';

type R = number | null;
export function stabNets(rsIn: R, rpIn: R, rsOut: R, rpOut: R): { min: ABCD; mout: ABCD } {
  const I: ABCD = [c(1), c(0), c(0), c(1)];
  let min = I, mout = I;
  if (rpIn && rpIn > 0) min = abcdMul(min, shuntY(c(1 / rpIn)));
  if (rsIn && rsIn > 0) min = abcdMul(min, seriesZ(c(rsIn)));
  if (rsOut && rsOut > 0) mout = abcdMul(mout, seriesZ(c(rsOut)));
  if (rpOut && rpOut > 0) mout = abcdMul(mout, shuntY(c(1 / rpOut)));
  return { min, mout };
}
export function cascadeStab(s: M2[], z0: number, rsIn: R, rpIn: R, rsOut: R, rpOut: R): M2[] {
  if (s.some((x) => abs(x[2]) < 1e-12)) throw new Error('the ABCD cascade is undefined where S21 = 0; select a transmissive two-port');
  const { min, mout } = stabNets(rsIn, rpIn, rsOut, rpOut);
  return s.map((x) => abcdToS(abcdMul(abcdMul(min, sToAbcd(x, z0)), mout), z0));
}

export function stabDevice(p: Params, ctx: Ctx): TwoPort | string {
  return ampDevice({ ...ctx.paramsOf('amp'), src: str(p, 'src') }, ctx);
}

const allStable = (s: M2[]) => s.every((x) => { const m = stabMetrics(x); return m.K > 1.05 && abs(m.delta) < 0.99; });

/** Python's search: smallest output series R (1…250 Ω), then output series + shunt combinations. */
export function autoStabilize(d: TwoPort): Partial<Params> | null {
  for (const rs of linspace(1, 250, 250)) if (allStable(cascadeStab(d.s, d.z0, null, null, rs, null))) return { en_rsin: false, en_rpin: false, en_rsout: true, en_rpout: false, rsout: rs };
  for (const rp of [300, 200, 150, 100, 75, 50]) for (const rs of linspace(5, 150, 60))
    if (allStable(cascadeStab(d.s, d.z0, null, null, rs, rp))) return { en_rsin: false, en_rpin: false, en_rsout: true, en_rpout: true, rsout: rs, rpout: rp };
  return null;
}

export interface BiasTee { s21: Complex; s11: Complex; s31: Complex }
export function biasTee(p: Params, f: number, f0: number, z0: number): BiasTee {
  const w = 2 * Math.PI * f, lumped = str(p, 'bt') === 'lumped', cblk = num(p, 'cblk');
  let zsh: Complex, zblk: Complex, s31: Complex;
  const node = (zs: Complex, zb: Complex) => { const zn = div(mul(zs, c(z0)), add(zs, c(z0))); return div(scale(zn, 2), add(add(c(z0), zb), zn)); };
  if (lumped) {
    const zind = c(0.5, w * num(p, 'lrfc'));
    const zch = div(c(1), add(div(c(1), zind), c(0, w * num(p, 'cpar'))));
    zblk = add(c(0.15, w * num(p, 'lesl')), div(c(1), c(0, w * cblk)));
    zsh = add(zch, c(z0));
    s31 = mul(node(zsh, zblk), div(c(z0), zsh));
  } else {
    const zhi = num(p, 'zhigh'), zst = num(p, 'zstub'), th = (Math.PI / 2) * (f / Math.max(f0, 1));
    const sn = Math.abs(Math.sin(th)) < 1e-6 ? 1e-6 : Math.sin(th), cs = Math.cos(th);
    const zstub = c(0.1, -zst * (cs / sn));
    const zdc = div(mul(zstub, c(z0)), add(zstub, c(z0)));
    const tn = Math.abs(cs) < 1e-6 ? 1e6 : sn / cs;
    zsh = scale(div(add(zdc, c(0, zhi * tn)), add(c(zhi), mul(c(0, tn), zdc))), zhi);
    zblk = div(c(1), c(0, w * cblk));
    const vdiv = div(zdc, add(add(scale(zdc, Math.cos(th)), c(0, zhi * Math.sin(th))), c(1e-12)));
    s31 = mul(node(zsh, zblk), vdiv);
  }
  const [s11, , s21] = abcdToS([add(c(1), div(zblk, zsh)), zblk, div(c(1), zsh), c(1)], z0);
  return { s21, s11, s31 };
}

const db = (z: Complex) => 20 * Math.log10(Math.max(abs(z), 1e-12));
const en = (key: string, label: string, def: boolean) => ({ kind: 'toggle' as const, key: `en_${key}`, label, def });

export const stabBiasTab: TabDef = {
  id: 'stabbias', label: 'Stab & Bias', title: 'Stabilization, DC bias & bias tee',
  intro: 'Resistive stabilization of the Amp Stability device (or the Network tab two-port) with broadband K and gain penalty, a BJT or depletion-FET DC bias synthesizer, and a lumped or λ/4 distributed RF bias tee evaluated at the app-wide f0.',
  groups: [
    { title: 'Resistive stabilization', fields: [
      { kind: 'select', key: 'src', label: 'Device', def: 'fet', options: [['fet', 'Amp Stability FET model'], ['network', 'Network tab two-port']] },
      { kind: 'num', key: 'f0', label: 'Design frequency f0', unit: 'Hz', def: 2.4e9, eng: true, shared: 'f0', min: 1 },
      en('rsin', 'Input series Rs,in', false), { kind: 'num', key: 'rsin', label: 'Rs,in', unit: 'Ω', def: 10, min: 0, showIf: (p) => p.en_rsin === true },
      en('rpin', 'Input shunt Rp,in', false), { kind: 'num', key: 'rpin', label: 'Rp,in', unit: 'Ω', def: 250, min: 1, showIf: (p) => p.en_rpin === true },
      en('rsout', 'Output series Rs,out', true), { kind: 'num', key: 'rsout', label: 'Rs,out', unit: 'Ω', def: 15, min: 0, showIf: (p) => p.en_rsout === true },
      en('rpout', 'Output shunt Rp,out', false), { kind: 'num', key: 'rpout', label: 'Rp,out', unit: 'Ω', def: 180, min: 1, showIf: (p) => p.en_rpout === true },
    ] },
    { title: 'DC bias network', fields: [
      { kind: 'select', key: 'bias', label: 'Topology', def: 'bjt', options: [['bjt', 'BJT voltage divider with emitter degeneration'], ['fet', 'FET self-bias (JFET / MESFET / pHEMT)']] },
      { kind: 'num', key: 'vcc', label: 'Supply VCC / VDD', unit: 'V', def: 12, min: 0.1 },
      { kind: 'num', key: 'vceq', label: 'Quiescent VCE / VDS', unit: 'V', def: 5, min: 0 },
      { kind: 'num', key: 'icq', label: 'Quiescent IC / ID', unit: 'A', def: 25e-3, eng: true, min: 1e-9 },
      { kind: 'num', key: 'beta', label: 'BJT β', def: 100, min: 1, showIf: (p) => p.bias === 'bjt' },
      { kind: 'num', key: 'vbe', label: 'BJT VBE', unit: 'V', def: 0.7, min: 0, showIf: (p) => p.bias === 'bjt' },
      { kind: 'num', key: 've', label: 'Emitter voltage VE', unit: 'V', def: 1.5, min: 0, showIf: (p) => p.bias === 'bjt' },
      { kind: 'num', key: 'idss', label: 'FET IDSS', unit: 'A', def: 80e-3, eng: true, min: 1e-9, showIf: (p) => p.bias === 'fet' },
      { kind: 'num', key: 'vp', label: 'FET pinch-off Vp', unit: 'V', def: -2, max: -0.01, showIf: (p) => p.bias === 'fet' },
    ] },
    { title: 'RF bias tee', fields: [
      { kind: 'select', key: 'bt', label: 'Type', def: 'lumped', options: [['lumped', 'Lumped (RF choke + DC block)'], ['dist', 'Distributed λ/4 high-Z line + open stub']] },
      { kind: 'num', key: 'lrfc', label: 'RF choke L', unit: 'H', def: 47e-9, eng: true, min: 1e-12, showIf: (p) => p.bt === 'lumped' },
      { kind: 'num', key: 'cpar', label: 'Choke parasitic C', unit: 'F', def: 0.08e-12, eng: true, min: 1e-18, showIf: (p) => p.bt === 'lumped' },
      { kind: 'num', key: 'cblk', label: 'DC block C', unit: 'F', def: 100e-12, eng: true, min: 1e-15 },
      { kind: 'num', key: 'lesl', label: 'Block capacitor ESL', unit: 'H', def: 0.35e-9, eng: true, min: 0, showIf: (p) => p.bt === 'lumped' },
      { kind: 'num', key: 'zhigh', label: 'λ/4 line Z (high)', unit: 'Ω', def: 110, min: 1, showIf: (p) => p.bt === 'dist' },
      { kind: 'num', key: 'zstub', label: 'λ/4 open stub Z', unit: 'Ω', def: 25, min: 1, showIf: (p) => p.bt === 'dist' },
    ] },
  ],
  actions: [{ label: 'Auto-stabilize', title: 'Smallest output series R giving K > 1.05 and |Δ| < 0.99 at every sampled frequency, then output series + shunt combinations.', run(p, ctx) {
    const d = stabDevice(p, ctx);
    if (typeof d === 'string') return { error: d };
    try {
      const r = autoStabilize(d);
      return r ? { params: r, message: r.en_rpout ? `Output Rs ${fix(Number(r.rsout), 1)} Ω with shunt ${fix(Number(r.rpout), 0)} Ω.` : `Output series Rs ${fix(Number(r.rsout), 1)} Ω.` }
        : { error: 'No output series/shunt combination in the search range reached K > 1.05 across the band.' };
    } catch (e) { return { error: (e as Error).message }; }
  } }],
  compute(p, ctx) {
    const fail = (e: string) => ({ sections: [], plots: [], error: e });
    const d = stabDevice(p, ctx);
    if (typeof d === 'string') return fail(d);
    const opt = (k: string) => (bool(p, `en_${k}`) ? num(p, k) : null);
    const rsIn = opt('rsin'), rpIn = opt('rpin'), rsOut = opt('rsout'), rpOut = opt('rpout');
    let ss: M2[];
    try { ss = cascadeStab(d.s, d.z0, rsIn, rpIn, rsOut, rpOut); } catch (e) { return fail(`Stabilization analysis unavailable: ${(e as Error).message}.`); }
    const mo = d.s.map(stabMetrics), mst = ss.map(stabMetrics), fM = d.f.map((f) => f / 1e6);
    const i = nearestIndex(d.f, ctx.f0), fm = d.f[i];
    const minK = (m: typeof mo) => Math.min(...m.map((x) => x.K));
    const bb = mst.every((x) => x.K > 1 && abs(x.delta) < 1);
    let il = 0;
    if ((rsIn && rsIn > 0) || (rpIn && rpIn > 0)) il = -db(abcdToS(stabNets(rsIn, rpIn, null, null).min, d.z0)[2]);
    // DC bias
    const vcc = num(p, 'vcc'), vce = num(p, 'vceq'), icq = num(p, 'icq');
    let bias: Array<[string, string] | [string, string, 'strong']>;
    if (str(p, 'bias') === 'bjt') {
      const beta = num(p, 'beta'), vbe = num(p, 'vbe'), ve = num(p, 've');
      if (ve < 0 || vcc <= vce + ve || vcc <= ve + vbe) return fail('Infeasible BJT bias: require VCC > VCE + VE and VCC > VE + VBE.');
      const ib = icq / beta, ie = icq + ib, re = ve / Math.max(ie, 1e-9), rc = Math.max(0, (vcc - vce - ve) / Math.max(icq, 1e-9));
      const vb = ve + vbe, idiv = 10 * ib, r2 = vb / Math.max(idiv, 1e-9), r1 = Math.max(0, (vcc - vb) / Math.max(idiv + ib, 1e-9));
      const rth = (r1 * r2) / Math.max(r1 + r2, 1e-9), S = (1 + beta) / (1 + beta * (re / Math.max(re + rth, 1e-9)));
      bias = [row('RC / RE', `${fix(rc, 1)} Ω / ${fix(re, 1)} Ω`, 'strong'), row('R1 / R2', `${fix(r1 / 1e3, 2)} kΩ / ${fix(r2 / 1e3, 2)} kΩ (VB ${fix(vb, 2)} V, divider 10·IB)`, 'strong'),
        row('Stability factor S = ∂IC/∂ICBO', fix(S, 2)), row('P device / P DC', `${fix(vce * icq * 1e3, 1)} mW / ${fix(vcc * (icq + idiv + ib) * 1e3, 1)} mW`)] as typeof bias;
    } else {
      const idss = num(p, 'idss'), vp = num(p, 'vp');
      if (!(icq > 0 && icq <= idss) || vp >= 0) return fail('Infeasible depletion-FET self-bias: require 0 < IDQ ≤ IDSS and Vp < 0.');
      const vgs = vp * (1 - Math.sqrt(icq / idss)), rs = Math.abs(vgs) / Math.max(icq, 1e-9);
      if (vcc <= vce + Math.abs(vgs)) return fail('Infeasible FET bias: VDD must exceed VDS + VS.');
      bias = [row('Required VGSQ', `${fix(vgs, 3)} V (IDQ/IDSS ${fix((100 * icq) / idss, 1)} %)`), row('RS / RD', `${fix(rs, 1)} Ω / ${fix((vcc - vce - Math.abs(vgs)) / icq, 1)} Ω (RG 100 kΩ to ground)`, 'strong'),
        row('P device / P DC', `${fix(vce * icq * 1e3, 1)} mW / ${fix(vcc * icq * 1e3, 1)} mW`)] as typeof bias;
    }
    // Bias tee
    const fb = linspace(10e6, Math.max(6e9, ctx.f0 * 2.5), 500), bt = fb.map((f) => biasTee(p, f, ctx.f0, d.z0)), b0 = biasTee(p, ctx.f0, ctx.f0, d.z0);
    const lumped = str(p, 'bt') === 'lumped';
    const srf = 1 / (2 * Math.PI * Math.sqrt(num(p, 'lrfc') * num(p, 'cpar')));
    const fbM = fb.map((f) => f / 1e6), vl = [{ v: fm / 1e6, color: 'text-muted' }];
    return {
      sections: [
        { title: `Stabilization @ ${MHz(fm, 1)} (${d.label})`, rows: [
          row('Minimum band K', `${fix(minK(mo), 3)} → ${fix(minK(mst), 3)}`, bb ? 'ok' : 'warn'),
          row('Band status', bb ? 'Unconditionally stable at all sampled points' : 'Not stable over the sampled band', bb ? 'ok' : 'bad'),
          row(`K @ ${MHz(fm, 0)}`, `${fix(mo[i].K, 3)} → ${fix(mst[i].K, 3)} (μ ${fix(mst[i].mu, 3)})`, 'strong'),
          row('Gain penalty (MAG/MSG)', `${fix(mo[i].magDb - mst[i].magDb, 2)} dB`),
          row('Matched input-network IL', `${fix(il, 2)} dB (amplifier NF not calculated)`),
        ] },
        { title: str(p, 'bias') === 'bjt' ? 'DC bias: BJT voltage divider' : 'DC bias: FET self-bias', rows: bias },
        { title: `RF bias tee @ ${MHz(ctx.f0, 1)}`, rows: [
          row(lumped ? 'Choke SRF' : 'λ/4 resonance', lumped ? MHz(srf, 1) : MHz(ctx.f0, 1), lumped && srf < ctx.f0 ? 'bad' : undefined),
          row('Insertion loss', `${fix(-db(b0.s21), 3)} dB`, 'strong'), row('Return loss', `${fix(-db(b0.s11), 1)} dB`), row('RF-to-DC isolation', `${fix(-db(b0.s31), 1)} dB`),
        ] },
      ],
      notes: lumped ? ['Choke modelled as L with 0.5 Ω DCR in parallel with its parasitic C; block capacitor as 0.15 Ω ESR + ESL + C. The DC port is terminated in Z0.'] : ['Distributed tee: λ/4 high-Z line at f0 into an open λ/4 stub (0.1 Ω loss) in parallel with the Z0 DC port; the DC block is treated as an ideal series capacitor.'],
      plots: [
        { id: 'sb-k', title: 'Original vs stabilized K and μ', xLabel: 'Frequency (MHz)', yLabel: 'factor', yRange: [-0.2, 3], series: [
          { name: 'Original K', x: fM, y: mo.map((m) => Math.max(-1, Math.min(6, m.K))), color: 'text-muted', dash: true },
          { name: 'Stabilized K', x: fM, y: mst.map((m) => Math.max(-1, Math.min(6, m.K))), color: 'green', width: 2.5 },
          { name: 'Stabilized μ', x: fM, y: mst.map((m) => Math.max(-1, Math.min(6, m.mu))), color: 'accent' }], hlines: [{ v: 1, color: 'danger' }], vlines: vl },
        { id: 'sb-g', title: 'Gain penalty', xLabel: 'Frequency (MHz)', yLabel: 'dB', series: [
          { name: 'Original MAG/MSG', x: fM, y: mo.map((m) => m.magDb), color: 'text-muted', dash: true },
          { name: 'Stabilized MAG/MSG', x: fM, y: mst.map((m) => m.magDb), color: 'green', width: 2.5 },
          { name: 'Stabilized |S21|²', x: fM, y: mst.map((m) => m.s21Db), color: 'warn' }], vlines: vl },
        { id: 'sb-bt', title: 'RF bias tee response', xLabel: 'Frequency (MHz)', yLabel: 'dB', wide: true, series: [
          { name: '|S21| RF path', x: fbM, y: bt.map((b) => db(b.s21)), color: 'green', width: 2.5 },
          { name: '|S11|', x: fbM, y: bt.map((b) => db(b.s11)), color: 'accent' },
          { name: '|S31| RF-to-DC', x: fbM, y: bt.map((b) => db(b.s31)), color: 'danger', dash: true }], vlines: [{ v: ctx.f0 / 1e6, color: 'text-muted' }] },
      ],
    };
  },
};
