/**
 * RF suite tab view: renders any TabDef from src/suite/registry as a form
 * (field groups) plus readouts, notes, a table and SVG plots. The maths lives in
 * the DOM-free tab kernels; this file only lays out and commits to the Store.
 *
 * Shared fields (f0, Z0) read and write the app-wide values used by the Smith
 * chart and LineCalc; tabs that need a substrate show the LineCalc stackup card.
 */
import type { AppState, Store } from '../state/store';
import type { ChainStage, FieldSpec, NetData, Params, PVal, TabDef, TabResult } from '../suite/types';
import { tabById, makeCtx, computeTab, resolveParams } from '../suite/registry';
import { DEFAULT_CHAIN, NEW_STAGE, STAGE_TYPES } from '../suite/tabs/chain';
import { renderPlot } from '../suite/plot';
import { parseTouchstone } from '../io/touchstone';
import type { LineCalcView } from './lineCalc';
import { h, numField, selectField, toggle, download, toast } from './dom';

const MAX_STAGES = 40;

export class SuiteView {
  readonly el = h('section', { class: 'suite', 'aria-label': 'RF suite' });
  private visible = false;
  private dirty = true;
  private fileInput = h('input', { type: 'file', accept: '.s1p,.s2p,.S1P,.S2P,.ts,.txt', hidden: true });

  constructor(private store: Store, private lineCalc: LineCalcView) {
    this.fileInput.addEventListener('change', () => void this.importNetwork());
    store.subscribe((s, p) => {
      if (s.suite !== p.suite || s.f0 !== p.f0 || s.Z0 !== p.Z0 || s.lineCalc.stackup !== p.lineCalc.stackup || s.mode !== p.mode || s.theme !== p.theme) {
        this.dirty = true;
        if (this.visible) this.render();
      }
    });
  }

  setVisible(v: boolean): void {
    this.visible = v;
    if (v && this.dirty) this.render();
  }

  private tab(): TabDef | undefined { return tabById(this.store.get().mode); }

  private setParams(id: string, patch: Partial<Params>): void {
    this.store.update((s) => {
      const t = tabById(id);
      if (!t) return s;
      let { f0, Z0 } = s;
      const own: Params = { ...(s.suite.params[id] ?? {}) };
      for (const [k, v] of Object.entries(patch)) {
        if (v === undefined) continue;
        const f = t.groups.flatMap((g) => g.fields).find((x) => x.key === k);
        if (f?.kind === 'num' && f.shared === 'f0') f0 = v as number;
        else if (f?.kind === 'num' && f.shared === 'Z0') Z0 = v as number;
        else own[k] = v as PVal;
      }
      return { ...s, f0, Z0, suite: { ...s.suite, params: { ...s.suite.params, [id]: own } } };
    });
  }

  render(): void {
    this.dirty = false;
    const t = this.tab();
    if (!t) { this.el.replaceChildren(); return; }
    const active = document.activeElement as HTMLElement | null;
    const key = active && this.el.contains(active) ? active.getAttribute('data-key') : null;
    const scroll = this.el.parentElement?.scrollTop ?? 0;
    const s = this.store.get();
    const ctx = makeCtx(s.suite, s.f0, s.Z0, s.lineCalc.stackup);
    const p = resolveParams(t, s.suite.params[t.id], s.f0, s.Z0);
    const r = computeTab(t, ctx);

    const controls: Node[] = [];
    if (t.custom === 'network') controls.push(this.networkCard(s));
    for (const g of t.groups) {
      if (g.showIf && !g.showIf(p)) continue;
      const fields = g.fields.filter((f) => !f.showIf || f.showIf(p));
      if (!fields.length) continue;
      controls.push(h('div', { class: 'card su-card' }, h('h3', {}, g.title),
        h('div', { class: 'su-fields' }, ...fields.map((f) => this.field(t, f, p))),
        g.note ? h('p', { class: 'hint' }, g.note) : null));
    }
    if (t.usesStackup) controls.push(this.lineCalc.stackupCard(s));
    if (t.actions?.length) {
      controls.push(h('div', { class: 'card su-card' }, h('h3', {}, 'Actions'),
        h('div', { class: 'row' }, ...t.actions.map((a) => h('button', { type: 'button', class: 'btn', title: a.title ?? a.label, onclick: () => this.runAction(t, a.run) }, a.label)))));
    }

    this.el.replaceChildren(
      h('div', { class: 'lc-head' }, h('div', {}, h('h2', {}, t.title), h('p', { class: 'hint' }, t.intro))),
      h('div', { class: 'su-layout' },
        h('div', { class: 'su-controls' }, ...controls),
        h('div', { class: 'su-results' }, ...(t.custom === 'chain' ? [this.chainCard(s.suite.chain)] : []), ...this.results(r))),
      this.fileInput,
    );
    if (this.el.parentElement) this.el.parentElement.scrollTop = scroll;
    if (key) this.el.querySelector<HTMLElement>(`[data-key="${CSS.escape(key)}"]`)?.focus();
  }

  private runAction(t: TabDef, run: NonNullable<TabDef['actions']>[number]['run']): void {
    const s = this.store.get();
    let res;
    try { res = run(resolveParams(t, s.suite.params[t.id], s.f0, s.Z0), makeCtx(s.suite, s.f0, s.Z0, s.lineCalc.stackup)); }
    catch (e) { toast(e instanceof Error ? e.message : String(e), 'error'); return; }
    if (res.error) { toast(res.error, 'error'); return; }
    if (res.params) this.setParams(t.id, res.params);
    if (res.download) download(res.download.name, res.download.data, res.download.mime);
    if (res.message) toast(res.message);
  }

  private field(t: TabDef, f: FieldSpec, p: Params): HTMLElement {
    const key = `su:${t.id}:${f.key}`;
    if (f.kind === 'num') {
      const shared = f.shared ? ' (shared with the Smith chart and LineCalc)' : '';
      return numField({
        label: f.label + (f.shared ? ' ·' : ''), unit: f.unit, value: p[f.key] as number, key, engineering: f.eng, integer: f.int, digits: f.digits, min: f.min,
        title: (f.title ?? f.label) + shared + (f.min !== undefined || f.max !== undefined ? `. Range ${f.min ?? '−∞'} … ${f.max ?? '∞'}` : ''),
        onCommit: (v) => {
          if (f.max !== undefined && v > f.max) { toast(`${f.label}: maximum is ${f.max}${f.unit ? ' ' + f.unit : ''}.`, 'error'); this.render(); return; }
          this.setParams(t.id, { [f.key]: f.int ? Math.round(v) : v });
        },
      });
    }
    if (f.kind === 'select') {
      const el = selectField<string>(f.label, f.options, p[f.key] as string, (v) => this.setParams(t.id, { [f.key]: v, ...(f.onPick?.(v) ?? {}) }));
      el.querySelector('select')?.setAttribute('data-key', key);
      if (f.title) el.title = f.title;
      return el;
    }
    const el = toggle(f.label, p[f.key] as boolean, (v) => this.setParams(t.id, { [f.key]: v }), f.title);
    el.querySelector('input')?.setAttribute('data-key', key);
    return el;
  }

  private results(r: TabResult): Node[] {
    const out: Node[] = [];
    if (r.error) out.push(h('p', { class: 'lc-error', role: 'alert' }, `Cannot compute: ${r.error}`));
    if (r.warnings?.length) out.push(h('div', { class: 'lc-badge warn', role: 'status' }, h('strong', {}, 'Check'), h('ul', {}, ...r.warnings.map((w) => h('li', {}, w)))));
    if (r.sections.length) {
      out.push(h('div', { class: 'su-readouts' }, ...r.sections.map((sec) => h('div', { class: 'card su-card' }, h('h3', {}, sec.title),
        h('dl', { class: 'kv' }, ...sec.rows.map((x) => h('div', { class: `kv-row${x[2] ? ' ' + x[2] : ''}` }, h('dt', {}, x[0]), h('dd', { class: 'mono' }, x[1]))))))));
    }
    if (r.table) {
      const tb = r.table;
      out.push(h('div', { class: 'card su-card su-table-card' }, h('h3', {}, tb.title),
        h('div', { class: 'su-table-wrap' }, h('table', { class: 'su-table' },
          h('thead', {}, h('tr', {}, ...tb.head.map((c) => h('th', { scope: 'col' }, c)))),
          h('tbody', {}, ...tb.rows.map((row, i) => h('tr', { class: tb.rowKinds?.[i] || '' }, ...row.map((c) => h('td', { class: 'mono' }, c)))))))));
    }
    if (r.notes?.length) out.push(h('ul', { class: 'su-notes' }, ...r.notes.map((n) => h('li', {}, n))));
    if (r.plots.length) out.push(h('div', { class: 'su-plots' }, ...r.plots.map((pl) => renderPlot(pl))));
    return out;
  }

  /* ---------------- RF chain table ---------------- */

  private setChain(fn: (c: ChainStage[]) => ChainStage[]): void {
    this.store.update((s) => ({ ...s, suite: { ...s.suite, chain: fn(s.suite.chain) } }));
  }

  private chainCard(chain: ChainStage[]): HTMLElement {
    const upd = (i: number, patch: Partial<ChainStage>) => this.setChain((c) => c.map((st, k) => (k === i ? { ...st, ...patch } : st)));
    const numCell = (i: number, k: 'gain' | 'nf' | 'oip3' | 'op1db', label: string, min?: number) => {
      const inp = h('input', { class: 'num', type: 'text', inputmode: 'decimal', 'data-key': `su:chain:${i}:${k}`, value: String(chain[i][k]), 'aria-label': `Stage ${i + 1} ${label}` });
      inp.addEventListener('change', () => {
        const v = Number(inp.value.replace('−', '-'));
        if (!Number.isFinite(v) || (min !== undefined && v < min)) { inp.classList.add('invalid'); toast(`${label} must be a number${min !== undefined ? ` ≥ ${min}` : ''}.`, 'error'); return; }
        upd(i, { [k]: v });
      });
      inp.addEventListener('keydown', (e) => { if (e.key === 'Enter') inp.blur(); });
      return h('td', {}, inp);
    };
    const rows = chain.map((st, i) => {
      const name = h('input', { type: 'text', class: 'num su-name', 'data-key': `su:chain:${i}:name`, value: st.name, maxlength: 60, 'aria-label': `Stage ${i + 1} name` });
      name.addEventListener('change', () => upd(i, { name: name.value.slice(0, 60) }));
      const type = h('select', { 'aria-label': `Stage ${i + 1} type`, 'data-key': `su:chain:${i}:type`, onchange: (e: Event) => upd(i, { type: (e.target as HTMLSelectElement).value }) },
        ...STAGE_TYPES.map((x) => h('option', { value: x, selected: x === st.type }, x)));
      const mv = (d: number) => this.setChain((c) => { const n = [...c]; const j = i + d; if (j < 0 || j >= n.length) return c; [n[i], n[j]] = [n[j], n[i]]; return n; });
      return h('tr', {},
        h('td', { class: 'mono su-idx' }, String(i + 1)), h('td', {}, name), h('td', {}, type),
        numCell(i, 'gain', 'Gain (dB)'), numCell(i, 'nf', 'NF (dB)', 0), numCell(i, 'oip3', 'OIP3 (dBm)'), numCell(i, 'op1db', 'OP1dB (dBm)'),
        h('td', { class: 'su-rowbtns' },
          h('button', { type: 'button', class: 'icon-btn', 'aria-label': `Move stage ${i + 1} up`, title: 'Move up', disabled: i === 0, onclick: () => mv(-1) }, '↑'),
          h('button', { type: 'button', class: 'icon-btn', 'aria-label': `Move stage ${i + 1} down`, title: 'Move down', disabled: i === chain.length - 1, onclick: () => mv(1) }, '↓'),
          h('button', { type: 'button', class: 'icon-btn', 'aria-label': `Remove stage ${i + 1}`, title: 'Remove', disabled: chain.length <= 1, onclick: () => this.setChain((c) => c.filter((_, k) => k !== i)) }, '×')));
    });
    return h('div', { class: 'card su-card su-table-card' }, h('h3', {}, 'Stages (input → output)'),
      h('div', { class: 'su-table-wrap' }, h('table', { class: 'su-table su-edit' },
        h('thead', {}, h('tr', {}, ...['#', 'Name', 'Type', 'Gain dB', 'NF dB', 'OIP3 dBm', 'OP1dB dBm', ''].map((c) => h('th', { scope: 'col' }, c)))),
        h('tbody', {}, ...rows))),
      h('div', { class: 'row' },
        h('button', { type: 'button', class: 'btn', disabled: chain.length >= MAX_STAGES, onclick: () => this.setChain((c) => [...c, { ...NEW_STAGE }]) }, 'Add stage'),
        h('button', { type: 'button', class: 'btn', onclick: () => this.setChain(() => DEFAULT_CHAIN.map((x) => ({ ...x }))) }, 'Reset to default chain')),
      h('p', { class: 'hint' }, 'Passive stages (filter, cable, attenuator): enter a negative gain and NF equal to the loss. OIP3 / OP1dB are output-referred.'));
  }

  /* ---------------- Touchstone import ---------------- */

  private networkCard(s: AppState): HTMLElement {
    const n = s.suite.network;
    return h('div', { class: 'card su-card' }, h('h3', {}, 'Touchstone file'),
      h('p', { class: 'hint' }, n ? `Loaded: ${n.name} (${n.ports}-port, ${n.f.length} points, Z0 ${n.z0} Ω). Choose “Imported Touchstone file” below to view it.` : 'No file loaded. Import an .s1p or .s2p file (Touchstone 1.x or 2.0).'),
      h('div', { class: 'row' },
        h('button', { type: 'button', class: 'btn', onclick: () => { this.fileInput.value = ''; this.fileInput.click(); } }, 'Import Touchstone'),
        n ? h('button', { type: 'button', class: 'btn', onclick: () => this.store.update((st) => ({ ...st, suite: { ...st.suite, network: null, params: { ...st.suite.params, network: { ...(st.suite.params.network ?? {}), source: 'synthetic' } } } })) }, 'Remove file') : null));
  }

  private async importNetwork(): Promise<void> {
    const file = this.fileInput.files?.[0];
    if (!file) return;
    try {
      const res = parseTouchstone(await file.text(), file.name);
      const nw = res.network;
      if (!nw) throw new Error(res.diagnostics.find((d) => d.level === 'error')?.message ?? 'Could not read the file.');
      if (nw.ports !== 1 && nw.ports !== 2) throw new Error(`The Network tab takes 1- or 2-port files; this file has ${nw.ports} ports. Use the Smith chart Data tab for n-port files.`);
      if (nw.freqs.length < 2) throw new Error('The file needs at least two frequency points.');
      const z = { re: 0, im: 0 };
      const data: NetData = {
        name: file.name.slice(0, 120), z0: nw.z0, ports: nw.ports,
        f: nw.freqs.slice(),
        s: nw.s.map((m) => {
          const s11 = m[0][0], s12 = nw.ports === 2 ? m[0][1] : z, s21 = nw.ports === 2 ? m[1][0] : z, s22 = nw.ports === 2 ? m[1][1] : z;
          return [s11.re, s11.im, s12.re, s12.im, s21.re, s21.im, s22.re, s22.im];
        }),
      };
      this.store.update((st) => ({ ...st, suite: { ...st.suite, network: data, params: { ...st.suite.params, network: { ...(st.suite.params.network ?? {}), source: 'file' } } } }));
      const warn = res.diagnostics.filter((d) => d.level === 'warning').length;
      toast(`Loaded ${file.name}${warn ? ` (${warn} warning${warn > 1 ? 's' : ''})` : ''}.`);
    } catch (e) {
      toast((e as Error).message, 'error');
    }
  }
}
