/** Shared types for the RF suite tabs. Kernels are DOM-free; the view renders these specs. */
import type { Stackup } from '../tl/stackup';

export type PVal = number | string | boolean;
export type Params = Record<string, PVal>;

interface FieldBase { key: string; label: string; title?: string; showIf?: (p: Params) => boolean }
export interface NumFieldSpec extends FieldBase {
  kind: 'num'; def: number; unit?: string; min?: number; max?: number; int?: boolean;
  /** Show with SI prefixes (e.g. 2.45 G + Hz). */
  eng?: boolean; digits?: number;
  /** Bound to the app-wide value shared with the Smith chart and LineCalc. */
  shared?: 'f0' | 'Z0';
}
export interface SelectFieldSpec extends FieldBase {
  kind: 'select'; def: string; options: Array<[string, string]>;
  /** Preset selectors: other parameters to set when this option is picked. */
  onPick?: (v: string) => Partial<Params>;
}
export interface ToggleFieldSpec extends FieldBase { kind: 'toggle'; def: boolean }
export type FieldSpec = NumFieldSpec | SelectFieldSpec | ToggleFieldSpec;
export interface Group { title: string; fields: FieldSpec[]; note?: string; showIf?: (p: Params) => boolean }

export interface ChainStage { name: string; type: string; gain: number; nf: number; oip3: number; op1db: number }
/** Two-port S-parameter data (per frequency: S11, S12, S21, S22 as [re, im]). */
export interface NetData { name: string; z0: number; f: number[]; s: Array<[number, number, number, number, number, number, number, number]>; ports: 1 | 2 }

export interface SuiteState {
  params: Record<string, Params>;
  chain: ChainStage[];
  network: NetData | null;
}

export interface Ctx {
  f0: number; Z0: number; stackup: Stackup; suite: SuiteState;
  /** Resolved parameters (defaults filled in) of another tab, for cross-tab data such as the Network tab's two-port. */
  paramsOf: (tabId: string) => Params;
}

export type RowKind = 'strong' | 'warn' | 'ok' | 'bad';
export type Row = [string, string] | [string, string, RowKind];
export interface Section { title: string; rows: Row[] }

export interface Series {
  name?: string; x: number[]; y: number[];
  color?: string; dash?: boolean; dot?: boolean; width?: number;
  type?: 'line' | 'scatter' | 'stem' | 'bar' | 'step';
  size?: number; base?: number; barWidth?: number;
  /** Draw point markers on a line series. */
  marker?: boolean;
}
export interface RefLine { v: number; color?: string; label?: string; dash?: boolean }
export interface PlotSpec {
  id: string; title: string;
  kind?: 'xy' | 'smith' | 'polar';
  xLabel?: string; yLabel?: string; xLog?: boolean;
  xRange?: [number, number]; yRange?: [number, number];
  equal?: boolean; series: Series[];
  vlines?: RefLine[]; hlines?: RefLine[];
  /** Shaded spans: x-bands (vertical strips) or y-bands (horizontal strips). */
  xBands?: Array<{ a: number; b: number; color?: string }>; yBands?: Array<{ a: number; b: number; color?: string }>;
  /** Polar plots: dB value at the centre. Series are already in Cartesian (x = r sinθ, y = r cosθ). */
  polarFloor?: number;
  texts?: Array<{ x: number; y: number; text: string; color?: string }>;
  height?: number; wide?: boolean;
  xTicks?: Array<[number, string]>;
}

export interface TabResult {
  sections: Section[];
  notes?: string[];
  warnings?: string[];
  plots: PlotSpec[];
  error?: string;
  table?: { title: string; head: string[]; rows: string[][]; rowKinds?: Array<RowKind | ''> };
}

export type ActionResult = { params?: Partial<Params>; download?: { name: string; data: string; mime?: string }; message?: string; error?: string };
export interface TabAction { label: string; title?: string; run: (p: Params, ctx: Ctx) => ActionResult }

export interface TabDef {
  id: string; label: string; title: string; intro: string;
  groups: Group[];
  compute: (p: Params, ctx: Ctx) => TabResult;
  usesStackup?: boolean;
  custom?: 'chain' | 'network';
  actions?: TabAction[];
}
