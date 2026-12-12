/**
 * Ordered list of suite tabs (Python RF Master Suite order) plus the parameter resolver.
 * Stored params are validated against the field specs; shared fields always read the app-wide f0 / Z0.
 */
import type { Ctx, FieldSpec, Params, PVal, SuiteState, TabDef, TabResult } from './types';
import type { Stackup } from '../tl/stackup';
import { networkTab } from './tabs/network';
import { chainTab } from './tabs/chain';
import { tlinesTab } from './tabs/tlines';
import { propagationTab } from './tabs/propagation';
import { modulationTab } from './tabs/modulation';
import { filtersTab } from './tabs/filters';
import { arrayTab } from './tabs/array';
import { radarTab } from './tabs/radar';
import { mixerTab } from './tabs/mixer';
import { ampTab } from './tabs/amp';
import { paTab } from './tabs/pa';
import { oscTab } from './tabs/osc';
import { pllTab } from './tabs/pll';
import { stabBiasTab } from './tabs/stabbias';
import { nonlinearTab } from './tabs/nonlinear';
import { distTab } from './tabs/dist';
import { utilitiesTab } from './tabs/utilities';

export const SUITE_TABS: TabDef[] = [networkTab, chainTab, tlinesTab, propagationTab, modulationTab, filtersTab, arrayTab, radarTab, mixerTab,
  ampTab, paTab, oscTab, pllTab, stabBiasTab, nonlinearTab, distTab, utilitiesTab];
export const SUITE_IDS = SUITE_TABS.map((t) => t.id);
export const tabById = (id: string): TabDef | undefined => SUITE_TABS.find((t) => t.id === id);

export const allFields = (t: TabDef): FieldSpec[] => t.groups.flatMap((g) => g.fields);

export function defaultParams(t: TabDef): Params {
  return Object.fromEntries(allFields(t).map((f) => [f.key, f.def]));
}

/** Coerce one stored value to its field spec; returns undefined when invalid (the default is used instead). */
export function validValue(f: FieldSpec, v: unknown): PVal | undefined {
  if (f.kind === 'num') {
    if (typeof v !== 'number' || !Number.isFinite(v)) return undefined;
    if ((f.min !== undefined && v < f.min) || (f.max !== undefined && v > f.max)) return undefined;
    return f.int ? Math.round(v) : v;
  }
  if (f.kind === 'select') return typeof v === 'string' && f.options.some((o) => o[0] === v) ? v : undefined;
  return typeof v === 'boolean' ? v : undefined;
}

/** Sanitise a stored params object for a tab (drops unknown keys and invalid values). */
export function sanitizeParams(t: TabDef, raw: unknown): Params {
  const out: Params = {};
  if (!raw || typeof raw !== 'object') return out;
  for (const f of allFields(t)) {
    const v = validValue(f, (raw as Record<string, unknown>)[f.key]);
    if (v !== undefined) out[f.key] = v;
  }
  return out;
}

export function resolveParams(t: TabDef, stored: Params | undefined, f0: number, Z0: number): Params {
  const p: Params = { ...defaultParams(t), ...sanitizeParams(t, stored) };
  for (const f of allFields(t)) if (f.kind === 'num' && f.shared) p[f.key] = f.shared === 'f0' ? f0 : Z0;
  return p;
}

export function makeCtx(suite: SuiteState, f0: number, Z0: number, stackup: Stackup): Ctx {
  const ctx: Ctx = {
    f0, Z0, stackup, suite,
    paramsOf: (id) => { const t = tabById(id); return t ? resolveParams(t, suite.params[id], f0, Z0) : {}; },
  };
  return ctx;
}

/** Compute a tab safely: a kernel exception becomes a visible error, never a silent wrong answer. */
export function computeTab(t: TabDef, ctx: Ctx): TabResult {
  try {
    return t.compute(ctx.paramsOf(t.id), ctx);
  } catch (e) {
    return { sections: [], plots: [], error: e instanceof Error ? e.message : String(e) };
  }
}

/** Plain-text report of every tab's readouts (Utilities → export). */
export function suiteReport(ctx: Ctx, when = new Date()): string {
  const out = [`Browser Smith Chart RF suite readouts, ${when.toISOString()}`, `App-wide f0 = ${ctx.f0} Hz, Z0 = ${ctx.Z0} Ω, stackup "${ctx.stackup.name}"`, ''];
  for (const t of SUITE_TABS) {
    const r = computeTab(t, ctx);
    out.push(`==== ${t.title} ====`);
    if (r.error) out.push(`ERROR: ${r.error}`);
    for (const s of r.sections) {
      out.push(`-- ${s.title}`);
      const w = Math.max(0, ...s.rows.map((x) => x[0].length));
      for (const x of s.rows) out.push(`  ${x[0].padEnd(w)} : ${x[1]}${x[2] === 'bad' || x[2] === 'warn' ? `  [${x[2]}]` : ''}`);
    }
    if (r.table) {
      out.push(`-- ${r.table.title}`, '  ' + r.table.head.join(' | '));
      for (const row of r.table.rows) out.push('  ' + row.join(' | '));
    }
    for (const w of r.warnings ?? []) out.push(`  WARNING: ${w}`);
    for (const n of r.notes ?? []) out.push(`  Note: ${n}`);
    out.push('');
  }
  return out.join('\n');
}

utilitiesTab.actions = [...(utilitiesTab.actions ?? []), {
  label: 'Export all readouts (.txt)', title: 'Compile the readouts of every suite tab into one text report',
  run: (_p, ctx) => ({ download: { name: 'rf-suite-readouts.txt', data: suiteReport(ctx), mime: 'text/plain' }, message: 'Report exported.' }),
}];
