/**
 * Application state with undo/redo and local autosave.
 *
 * State objects are treated as immutable: every change produces a new top-level
 * object, so history snapshots share large arrays (imported traces) by reference.
 */
import { type Complex, c } from '../math/complex';
import { zToGamma } from '../math/smith';
import type { Element, LoadModel } from '../rf/network';
import { kvSet, kvGet, libraryAvailable } from './library';
import { setInteractive } from './interactive';
import { STACKUP_PRESETS, type Stackup } from '../tl/stackup';
import { substrateError } from '../tl/microstrip';
import type { StubPart, StubTerm } from '../tl/stub';
import type { SuiteState, ChainStage, NetData } from '../suite/types';
import { SUITE_IDS, tabById, sanitizeParams } from '../suite/registry';
import { DEFAULT_CHAIN, STAGE_TYPES } from '../suite/tabs/chain';

declare const __APP_VERSION__: string;
export const APP_VERSION: string = typeof __APP_VERSION__ === 'string' ? __APP_VERSION__ : 'dev';

export type GridMode = 'Z' | 'Y' | 'ZY' | 'YZ';
export type Tool = 'select' | 'place' | 'compass' | 'protractor' | 'ruler';
export type SnapMode = 'off' | 'grid' | 'guides';

export type Construction =
  | { id: string; type: 'circle'; cx: number; cy: number; r: number }
  | { id: string; type: 'radial'; angle: number }        // radians, Γ-plane angle
  | { id: string; type: 'ruler'; ax: number; ay: number; bx: number; by: number };

export interface Trace {
  id: string;
  name: string;
  param: string;          // e.g. "S11"
  freqs: number[];        // Hz
  gamma: Complex[];       // referenced to the trace's own z0
  z0: number;
  visible: boolean;
  applyNetwork: boolean;  // show the design network applied over this trace
  sourcePorts: number;
  allParams?: Record<string, Complex[]>; // available reflection/transmission params for n-port files
}

export interface Marker { id: string; traceId: string; f: number; }

export type Selection =
  | { kind: 'load' }
  | { kind: 'input' }
  | { kind: 'element'; id: string }
  | { kind: 'marker'; id: string }
  | { kind: 'construction'; id: string }
  | { kind: 'none' };

/** Workspace mode: the Smith chart, the LineCalc microstrip calculator, or one of the RF suite tabs (ids from src/suite/registry). */
export type AppMode = 'smith' | 'linecalc' | (string & { readonly __suiteTab?: never });
export const isSuiteMode = (m: AppMode): boolean => SUITE_IDS.includes(m);

export function defaultSuite(): SuiteState {
  return { params: {}, chain: DEFAULT_CHAIN.map((st) => ({ ...st })), network: null };
}

/** LineCalc inputs (SI units). Frequency and the reference Z0 are the shared f0 and Z0. */
export interface LineCalcState {
  stackup: Stackup;
  /** Which width field is the input: W (Z0 solved) or Z0 (W solved). */
  widthGiven: 'W' | 'Z0';
  W: number;
  z0Target: number;
  /** Which length field is the input: physical L (θ solved) or angle θ (L solved). */
  lengthGiven: 'L' | 'angle';
  L: number;
  angleDeg: number;
  stub: { part: StubPart; values: Record<StubPart, number>; term: StubTerm; conn: 'shunt' | 'series'; z0: number };
  qw: { zs: number; zl: number };
  /** Set by "Microstrip dimensions" on a chart element, so LineCalc can show where the values came from. */
  origin: { kind: 'line' | 'stub'; term?: StubTerm; label: string } | null;
}

export function defaultLineCalc(): LineCalcState {
  return {
    stackup: { ...STACKUP_PRESETS[2] },
    widthGiven: 'Z0', W: 1.1e-3, z0Target: 50,
    lengthGiven: 'angle', L: 10e-3, angleDeg: 90,
    stub: { part: 'L', values: { L: 2e-9, C: 1e-12, X: 25 }, term: 'short', conn: 'shunt', z0: 50 },
    qw: { zs: 50, zl: 100 },
    origin: null,
  };
}

export interface AppState {
  /** 1 = v0.1–v0.2.x, 2 = v0.3 (adds mode and lineCalc), 3 = v0.4 (adds the RF suite tabs). */
  schema: 3;
  /** RF suite tabs: stored (non-shared) parameters per tab, the RF chain table and an imported 2-port. */
  suite: SuiteState;
  mode: AppMode;
  lineCalc: LineCalcState;
  Z0: number;
  f0: number;
  load: { gamma: Complex; model: LoadModel };
  elements: Element[];
  constructions: Construction[];
  traces: Trace[];
  markers: Marker[];
  activeTraceId: string | null;
  gridMode: GridMode;
  overlays: {
    vswrCircle: boolean;
    matchCircles: boolean;  // r = 1 and g = 1 guide circles
    qCircle: number;        // 0 = off
    scales: boolean;        // angle + wavelength rings
    paperY: boolean;        // show the 180°-reflected admittance point (paper method)
    labels: boolean;
    /** Double-stub spacing (λ) whose rotated g = 1 circle and forbidden region are drawn; 0 = off. */
    stubGuide: number;
  };
  sweep: { enabled: boolean; spanPct: number; points: number };
  snap: SnapMode;
  tool: Tool;
  selection: Selection;
  theme: 'dark' | 'light';
}

let uid = 0;
export const newId = (p = 'id'): string => `${p}_${Date.now().toString(36)}_${(uid++).toString(36)}`;

export function defaultState(): AppState {
  // Pozar Example 5.1 load (200 − j100 Ω at 500 MHz, Z0 = 100 Ω) would be one choice;
  // the default uses a familiar 50 Ω problem from Example 5.2.
  return {
    schema: 3,
    suite: defaultSuite(),
    mode: 'smith',
    lineCalc: defaultLineCalc(),
    Z0: 50,
    f0: 2e9,
    load: { gamma: zToGamma(c(1.2, -1.6)), model: 'series' },
    elements: [],
    constructions: [],
    traces: [],
    markers: [],
    activeTraceId: null,
    gridMode: 'ZY',
    overlays: { vswrCircle: true, matchCircles: false, qCircle: 0, scales: true, paperY: false, labels: true, stubGuide: 0 },
    sweep: { enabled: false, spanPct: 50, points: 201 },
    snap: 'off',
    tool: 'select',
    selection: { kind: 'load' },
    theme: 'dark',
  };
}

type Listener = (s: AppState, prev: AppState) => void;

/**
 * Autosave keys. Each major app version uses its own key so an archived version
 * (e.g. /v0.1/) and the current one never overwrite each other's work; on first
 * start the newest older key is migrated.
 */
const STORAGE_KEY = 'browser-smith-chart:project:v4';
const LEGACY_KEYS = ['browser-smith-chart:project:v3', 'browser-smith-chart:project:v2', 'browser-smith-chart:project:v1'];
const IDB_FLAG = 'browser-smith-chart:autosave-in-idb';
const MAX_HISTORY = 150;

/** Keys whose changes are view-only and should not create undo steps. */
const TRANSIENT: ReadonlyArray<keyof AppState> = ['tool', 'selection', 'theme', 'mode'];

export class Store {
  private state: AppState;
  private past: AppState[] = [];
  private future: AppState[] = [];
  private listeners = new Set<Listener>();
  private saveTimer: number | undefined;
  /** When set, the next commit merges into this pending gesture instead of a new step. */
  private gestureBase: AppState | null = null;

  constructor(initial: AppState) { this.state = initial; }

  get(): AppState { return this.state; }

  subscribe(fn: Listener): () => void {
    this.listeners.add(fn);
    return () => this.listeners.delete(fn);
  }

  /** Apply a change. `record=false` for transient view changes. */
  update(fn: (s: AppState) => AppState, record = true): void {
    const prev = this.state;
    const next = fn(prev);
    if (next === prev) return;
    if (record && !this.gestureBase && this.isMeaningful(prev, next)) {
      this.past.push(prev);
      if (this.past.length > MAX_HISTORY) this.past.shift();
      this.future = [];
    }
    this.state = next;
    this.emit(prev);
  }

  /** Begin a continuous gesture (drag): intermediate updates collapse to one undo step. */
  beginGesture(): void {
    if (this.gestureBase) return;
    this.gestureBase = this.state;
    setInteractive(true);
  }
  endGesture(): void {
    if (!this.gestureBase) return;
    if (this.isMeaningful(this.gestureBase, this.state)) {
      this.past.push(this.gestureBase);
      if (this.past.length > MAX_HISTORY) this.past.shift();
      this.future = [];
    }
    this.gestureBase = null;
    setInteractive(false);
    // re-emit so views recompute anything that was decimated during the drag
    const prev = this.state;
    this.state = { ...this.state };
    this.emit(prev);
    this.scheduleSave();
  }

  canUndo(): boolean { return this.past.length > 0; }
  canRedo(): boolean { return this.future.length > 0; }

  undo(): void {
    const p = this.past.pop();
    if (!p) return;
    const prev = this.state;
    this.future.push(prev);
    this.state = { ...p, tool: prev.tool, theme: prev.theme, mode: prev.mode };
    this.emit(prev);
  }
  redo(): void {
    const n = this.future.pop();
    if (!n) return;
    const prev = this.state;
    this.past.push(prev);
    this.state = { ...n, tool: prev.tool, theme: prev.theme, mode: prev.mode };
    this.emit(prev);
  }

  replace(next: AppState, resetHistory = true): void {
    const prev = this.state;
    if (resetHistory) { this.past = []; this.future = []; } else this.past.push(prev);
    this.state = next;
    this.emit(prev);
  }

  private isMeaningful(a: AppState, b: AppState): boolean {
    for (const k of Object.keys(b) as Array<keyof AppState>) {
      if (TRANSIENT.includes(k)) continue;
      if (a[k] !== b[k]) return true;
    }
    return false;
  }

  private emit(prev: AppState): void {
    for (const l of this.listeners) l(this.state, prev);
    if (!this.gestureBase) this.scheduleSave();
  }

  private scheduleSave(): void {
    if (typeof window === 'undefined') return;
    window.clearTimeout(this.saveTimer);
    this.saveTimer = window.setTimeout(() => {
      const json = serializeProject(this.state);
      try {
        localStorage.setItem(STORAGE_KEY, json);
        localStorage.removeItem(IDB_FLAG);
      } catch {
        // Too large for localStorage (big Touchstone data) → IndexedDB
        if (libraryAvailable()) kvSet(STORAGE_KEY, json).then(() => { try { localStorage.setItem(IDB_FLAG, '1'); } catch { /* ignore */ } }).catch(() => { /* private mode */ });
      }
    }, 400);
  }
}

/* ------------------------------------------------------------------ */
/* Project files                                                       */
/* ------------------------------------------------------------------ */

export const PROJECT_FORMAT = 'browser-smith-chart-project';

export function serializeProject(s: AppState): string {
  const { selection: _sel, tool: _tool, ...rest } = s;
  void _sel; void _tool;
  return JSON.stringify({ format: PROJECT_FORMAT, app: APP_VERSION, savedAt: new Date().toISOString(), state: rest });
}

const isNum = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v);
const toC = (v: unknown): Complex => {
  const o = v as { re?: unknown; im?: unknown };
  return c(isNum(o?.re) ? o.re : 0, isNum(o?.im) ? o.im : 0);
};

const pos = (v: unknown, d: number): number => (isNum(v) && v > 0 ? v : d);
const oneOf = <T extends string>(v: unknown, opts: readonly T[], d: T): T => (opts.includes(v as T) ? (v as T) : d);

/** Validate LineCalc state; schema-1 projects have none and get the defaults. */
function migrateLineCalc(v: unknown): LineCalcState {
  const d = defaultLineCalc();
  if (!v || typeof v !== 'object') return d;
  const o = v as Partial<LineCalcState>;
  const st = (o.stackup ?? {}) as Partial<Stackup>;
  const stackup: Stackup = {
    name: typeof st.name === 'string' ? st.name.slice(0, 80) : d.stackup.name,
    er: isNum(st.er) ? st.er : d.stackup.er, h: isNum(st.h) ? st.h : d.stackup.h, t: isNum(st.t) ? st.t : d.stackup.t,
    tanD: isNum(st.tanD) ? st.tanD : d.stackup.tanD, sigma: isNum(st.sigma) ? st.sigma : d.stackup.sigma, rough: isNum(st.rough) ? st.rough : 0,
  };
  const sb = (o.stub ?? {}) as Partial<LineCalcState['stub']>;
  const vals = (sb.values ?? {}) as Partial<Record<StubPart, number>>;
  return {
    stackup: substrateError(stackup) ? d.stackup : stackup,
    widthGiven: oneOf(o.widthGiven, ['W', 'Z0'] as const, d.widthGiven),
    W: pos(o.W, d.W), z0Target: pos(o.z0Target, d.z0Target),
    lengthGiven: oneOf(o.lengthGiven, ['L', 'angle'] as const, d.lengthGiven),
    L: isNum(o.L) && o.L >= 0 ? o.L : d.L, angleDeg: isNum(o.angleDeg) && o.angleDeg >= 0 ? o.angleDeg : d.angleDeg,
    stub: {
      part: oneOf(sb.part, ['L', 'C', 'X'] as const, d.stub.part),
      values: { L: pos(vals.L, d.stub.values.L), C: pos(vals.C, d.stub.values.C), X: isNum(vals.X) && vals.X !== 0 ? vals.X : d.stub.values.X },
      term: oneOf(sb.term, ['open', 'short'] as const, d.stub.term),
      conn: oneOf(sb.conn, ['shunt', 'series'] as const, d.stub.conn),
      z0: pos(sb.z0, d.stub.z0),
    },
    qw: { zs: pos(o.qw?.zs, d.qw.zs), zl: pos(o.qw?.zl, d.qw.zl) },
    origin: null,
  };
}

const MAX_STAGES = 40;
/** Validate suite state; schema 1/2 projects have none and get the defaults. */
function migrateSuite(v: unknown): SuiteState {
  const d = defaultSuite();
  if (!v || typeof v !== 'object') return d;
  const o = v as Partial<SuiteState>;
  const params: SuiteState['params'] = {};
  if (o.params && typeof o.params === 'object') {
    for (const [id, raw] of Object.entries(o.params)) {
      const t = tabById(id);
      if (t) { const p = sanitizeParams(t, raw); if (Object.keys(p).length) params[id] = p; }
    }
  }
  let chain: ChainStage[] = d.chain;
  if (Array.isArray(o.chain)) {
    const ok = o.chain.slice(0, MAX_STAGES).filter((st): st is ChainStage => !!st && typeof st === 'object'
      && isNum(st.gain) && isNum(st.nf) && st.nf >= 0 && isNum(st.oip3) && isNum(st.op1db))
      .map((st) => ({ name: typeof st.name === 'string' ? st.name.slice(0, 60) : 'Stage', type: STAGE_TYPES.includes(st.type) ? st.type : 'Other', gain: st.gain, nf: st.nf, oip3: st.oip3, op1db: st.op1db }));
    if (ok.length) chain = ok;
  }
  let network: NetData | null = null;
  const n = o.network as Partial<NetData> | null | undefined;
  if (n && Array.isArray(n.f) && Array.isArray(n.s) && n.f.length === n.s.length && n.f.length >= 2
    && n.f.every(isNum) && n.s.every((r) => Array.isArray(r) && r.length === 8 && r.every(isNum)) && isNum(n.z0) && n.z0 > 0) {
    network = { name: typeof n.name === 'string' ? n.name.slice(0, 120) : 'network', z0: n.z0, f: n.f, s: n.s, ports: n.ports === 1 ? 1 : 2 };
  }
  return { params, chain, network };
}

/** Validate and migrate an untrusted project JSON string. Throws with a readable message. */
export function loadProject(text: string): AppState {
  let raw: unknown;
  try { raw = JSON.parse(text); } catch { throw new Error('Not a valid JSON project file.'); }
  const obj = raw as { format?: string; state?: Partial<AppState> };
  if (obj?.format !== PROJECT_FORMAT || !obj.state) throw new Error('This file is not a Browser Smith Chart project.');
  const d = defaultState();
  const s = obj.state;
  // schema 1 (v0.1–v0.2.x) → 2: add mode and lineCalc; 2 → 3 (v0.4): add the suite. Everything else is unchanged.
  const out: AppState = {
    ...d,
    schema: 3,
    suite: migrateSuite(s.suite),
    mode: typeof s.mode === 'string' && (s.mode === 'smith' || s.mode === 'linecalc' || SUITE_IDS.includes(s.mode)) ? s.mode : 'smith',
    lineCalc: migrateLineCalc(s.lineCalc),
    Z0: isNum(s.Z0) && s.Z0 > 0 ? s.Z0 : d.Z0,
    f0: isNum(s.f0) && s.f0 > 0 ? s.f0 : d.f0,
    load: { gamma: toC(s.load?.gamma), model: (['constant', 'series', 'parallel'] as const).includes(s.load?.model as LoadModel) ? (s.load!.model as LoadModel) : 'constant' },
    elements: Array.isArray(s.elements) ? (s.elements.filter((e) => e && typeof e === 'object' && typeof e.kind === 'string') as Element[]) : [],
    constructions: Array.isArray(s.constructions) ? s.constructions : [],
    traces: Array.isArray(s.traces)
      ? s.traces.map((t) => ({ ...t, gamma: (t.gamma ?? []).map(toC), freqs: (t.freqs ?? []).filter(isNum),
          allParams: t.allParams ? Object.fromEntries(Object.entries(t.allParams).map(([k, v]) => [k, (v as unknown[]).map(toC)])) : undefined }))
      : [],
    markers: Array.isArray(s.markers) ? s.markers : [],
    activeTraceId: typeof s.activeTraceId === 'string' ? s.activeTraceId : null,
    gridMode: (['Z', 'Y', 'ZY', 'YZ'] as const).includes(s.gridMode as GridMode) ? (s.gridMode as GridMode) : d.gridMode,
    overlays: { ...d.overlays, ...(s.overlays ?? {}) },
    sweep: { ...d.sweep, ...(s.sweep ?? {}) },
    snap: (['off', 'grid', 'guides'] as const).includes(s.snap as SnapMode) ? (s.snap as SnapMode) : 'off',
    theme: s.theme === 'light' ? 'light' : 'dark',
    selection: { kind: 'load' },
    tool: 'select',
  };
  return out;
}

export function loadAutosave(): AppState | null {
  try {
    for (const k of [STORAGE_KEY, ...LEGACY_KEYS]) {
      const t = localStorage.getItem(k);
      if (t) return loadProject(t);
    }
  } catch { /* corrupt or unavailable */ }
  return null;
}

/** Autosaves too large for localStorage live in IndexedDB; resolve them asynchronously. */
export async function loadLargeAutosave(): Promise<AppState | null> {
  try {
    if (localStorage.getItem(IDB_FLAG) !== '1' || !libraryAvailable()) return null;
    const t = await kvGet(STORAGE_KEY);
    return t ? loadProject(t) : null;
  } catch { return null; }
}
