/**
 * Lightweight SVG plotting for the suite tabs: XY (linear / log x), Smith and
 * polar backgrounds, lines, scatter, stems, bars, reference lines and a legend.
 * Colours are resolved from the theme's CSS variables at render time so that
 * exported SVG files keep their colours.
 */
import type { PlotSpec, Series } from './types';
import { h, download } from '../ui/dom';

const NS = 'http://www.w3.org/2000/svg';
const PALETTE = ['teal', 'accent', 'violet', 'green', 'danger', 'warn'];

function el<K extends keyof SVGElementTagNameMap>(tag: K, attrs: Record<string, string | number>, text?: string): SVGElementTagNameMap[K] {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v));
  if (text !== undefined) e.textContent = text;
  return e;
}

function cssVar(name: string): string {
  return getComputedStyle(document.documentElement).getPropertyValue(`--${name}`).trim() || '#888';
}
const color = (c: string | undefined, i: number): string => cssVar(c ?? PALETTE[i % PALETTE.length]);

/** "Nice" tick positions covering [a, b]. */
export function niceTicks(a: number, b: number, target = 6): number[] {
  if (!(b > a)) return [a];
  const raw = (b - a) / target, mag = 10 ** Math.floor(Math.log10(raw)), r = raw / mag;
  const step = (r >= 5 ? 10 : r >= 2 ? 5 : r >= 1 ? 2 : 1) * mag;
  const out: number[] = [];
  for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
export function fmtTick(v: number): string {
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e5 || a < 1e-3) return v.toExponential(0).replace('e+', 'e');
  return String(+v.toPrecision(4));
}

function finiteRange(vals: number[], log = false): [number, number] {
  let lo = Infinity, hi = -Infinity;
  for (const v of vals) if (Number.isFinite(v) && (!log || v > 0)) { if (v < lo) lo = v; if (v > hi) hi = v; }
  if (!Number.isFinite(lo)) return [0, 1];
  if (lo === hi) { const d = Math.abs(lo) * 0.1 || 1; return [lo - d, hi + d]; }
  return [lo, hi];
}

export function renderPlot(spec: PlotSpec): HTMLElement {
  const W = spec.wide ? 900 : 640;
  const H = spec.height ?? (spec.kind === 'smith' || spec.kind === 'polar' || spec.equal ? 420 : 280);
  const m = { l: 58, r: 14, t: 12, b: spec.xLabel ? 40 : 26 };
  const svg = el('svg', { viewBox: `0 0 ${W} ${H}`, class: 'sp-svg', role: 'img', 'aria-label': spec.title, xmlns: NS });
  const bg = cssVar('chart-bg'), grid = cssVar('border'), axis = cssVar('border-strong'), tick = cssVar('text-muted'), font = 'JetBrains Mono, ui-monospace, monospace';
  svg.append(el('rect', { x: 0, y: 0, width: W, height: H, fill: bg }));
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  const round = spec.kind === 'smith' || spec.kind === 'polar';

  // Ranges
  const xs = spec.series.flatMap((s) => s.x), ys = spec.series.flatMap((s) => s.y);
  let [x0, x1] = spec.xRange ?? (round ? [-1.08, 1.08] : finiteRange([...xs, ...(spec.vlines ?? []).map((v) => v.v)], spec.xLog));
  let [y0, y1] = spec.yRange ?? (round ? [-1.08, 1.08] : finiteRange([...ys, ...(spec.hlines ?? []).map((v) => v.v)]));
  if (!spec.yRange && !round) { const pad = (y1 - y0) * 0.06; y0 -= pad; y1 += pad; }
  let ox = m.l, oy = m.t, sw = pw, sh = ph;
  if (round || spec.equal) {
    // equal aspect: shrink the larger dimension
    const kx = pw / (x1 - x0), ky = ph / (y1 - y0), k = Math.min(kx, ky);
    sw = (x1 - x0) * k; sh = (y1 - y0) * k;
    ox = m.l + (pw - sw) / 2; oy = m.t + (ph - sh) / 2;
  }
  const lx0 = spec.xLog ? Math.log10(x0) : x0, lx1 = spec.xLog ? Math.log10(x1) : x1;
  const X = (v: number) => ox + (((spec.xLog ? Math.log10(v) : v) - lx0) / (lx1 - lx0)) * sw;
  const Y = (v: number) => oy + sh - ((v - y0) / (y1 - y0)) * sh;

  const clipId = `clip-${spec.id}-${Math.random().toString(36).slice(2, 7)}`;
  const defs = el('defs', {});
  const cp = el('clipPath', { id: clipId });
  cp.append(el('rect', { x: ox, y: oy, width: sw, height: sh }));
  defs.append(cp); svg.append(defs);

  const g = el('g', {});
  svg.append(g);
  if (spec.kind === 'smith') drawSmith(g, X, Y, grid, axis, tick, font);
  else if (spec.kind === 'polar') drawPolar(g, X, Y, grid, tick, font, spec.polarFloor ?? -40);
  else {
    // grid + ticks
    const xt = spec.xTicks ?? (spec.xLog ? logTicks(x0, x1).map((v) => [v, fmtTick(v)] as [number, string]) : niceTicks(x0, x1, spec.wide ? 10 : 7).map((v) => [v, fmtTick(v)] as [number, string]));
    for (const [v, label] of xt) {
      if (v < Math.min(x0, x1) - 1e-12 || v > Math.max(x0, x1) + 1e-12) continue;
      g.append(el('line', { x1: X(v), x2: X(v), y1: oy, y2: oy + sh, stroke: grid, 'stroke-width': 1 }));
      g.append(el('text', { x: X(v), y: oy + sh + 14, 'text-anchor': 'middle', fill: tick, 'font-size': 10, 'font-family': font }, label));
    }
    for (const v of niceTicks(y0, y1, 6)) {
      g.append(el('line', { x1: ox, x2: ox + sw, y1: Y(v), y2: Y(v), stroke: grid, 'stroke-width': 1 }));
      g.append(el('text', { x: ox - 6, y: Y(v) + 3.5, 'text-anchor': 'end', fill: tick, 'font-size': 10, 'font-family': font }, fmtTick(v)));
    }
    g.append(el('rect', { x: ox, y: oy, width: sw, height: sh, fill: 'none', stroke: axis, 'stroke-width': 1.2 }));
    if (spec.xLabel) g.append(el('text', { x: ox + sw / 2, y: H - 8, 'text-anchor': 'middle', fill: tick, 'font-size': 11 }, spec.xLabel));
    if (spec.yLabel) g.append(el('text', { x: 13, y: oy + sh / 2, 'text-anchor': 'middle', fill: tick, 'font-size': 11, transform: `rotate(-90 13 ${oy + sh / 2})` }, spec.yLabel));
  }

  const data = el('g', { 'clip-path': `url(#${clipId})` });
  g.append(data);
  for (const b of spec.xBands ?? []) data.append(el('rect', { x: Math.min(X(b.a), X(b.b)), y: oy, width: Math.abs(X(b.b) - X(b.a)), height: sh, fill: cssVar(b.color ?? 'green'), opacity: 0.14 }));
  for (const b of spec.yBands ?? []) data.append(el('rect', { x: ox, y: Math.min(Y(b.a), Y(b.b)), width: sw, height: Math.abs(Y(b.b) - Y(b.a)), fill: cssVar(b.color ?? 'green'), opacity: 0.14 }));
  for (const r of spec.vlines ?? []) {
    data.append(el('line', { x1: X(r.v), x2: X(r.v), y1: oy, y2: oy + sh, stroke: cssVar(r.color ?? 'accent'), 'stroke-width': 1.2, 'stroke-dasharray': r.dash === false ? '' : '4 3', opacity: 0.8 }));
    if (r.label) data.append(el('text', { x: X(r.v) + 4, y: oy + 12, fill: cssVar(r.color ?? 'accent'), 'font-size': 10, 'font-family': font }, r.label));
  }
  for (const r of spec.hlines ?? []) {
    data.append(el('line', { x1: ox, x2: ox + sw, y1: Y(r.v), y2: Y(r.v), stroke: cssVar(r.color ?? 'danger'), 'stroke-width': 1.2, 'stroke-dasharray': r.dash === false ? '' : '2 3', opacity: 0.8 }));
    if (r.label) data.append(el('text', { x: ox + sw - 4, y: Y(r.v) - 4, 'text-anchor': 'end', fill: cssVar(r.color ?? 'danger'), 'font-size': 10, 'font-family': font }, r.label));
  }
  spec.series.forEach((s, i) => drawSeries(data, s, color(s.color, i), X, Y, y0, y1, spec.xLog === true));
  for (const t of spec.texts ?? []) data.append(el('text', { x: X(t.x) + 5, y: Y(t.y) - 5, fill: cssVar(t.color ?? 'text'), 'font-size': 10, 'font-family': font }, t.text));

  const legend = h('div', { class: 'sp-legend' }, ...spec.series.map((s, i) => s.name ? h('span', { class: 'sp-key' },
    h('i', { style: `background:${color(s.color, i)}${s.dash || s.dot ? ';opacity:.75' : ''}` }), s.name) : null));
  const tools = h('div', { class: 'sp-tools' },
    h('button', { type: 'button', class: 'sp-btn', title: 'Download the plotted data as CSV', onclick: () => download(`${spec.id}.csv`, toCSV(spec), 'text/csv') }, 'CSV'),
    h('button', { type: 'button', class: 'sp-btn', title: 'Download this plot as an SVG image', onclick: () => download(`${spec.id}.svg`, new XMLSerializer().serializeToString(svg), 'image/svg+xml') }, 'SVG'));
  return h('figure', { class: `sp-fig${spec.wide ? ' wide' : ''}` },
    h('figcaption', { class: 'sp-cap' }, h('span', {}, spec.title), tools), svg as unknown as Node, legend);
}

function logTicks(a: number, b: number): number[] {
  const out: number[] = [];
  for (let e = Math.floor(Math.log10(a)); e <= Math.ceil(Math.log10(b)); e++) { const v = 10 ** e; if (v >= a * 0.999 && v <= b * 1.001) out.push(v); }
  return out;
}

function drawSeries(g: SVGGElement, s: Series, col: string, X: (v: number) => number, Y: (v: number) => number, y0: number, y1: number, xLog: boolean): void {
  const type = s.type ?? 'line';
  const ok = (i: number) => Number.isFinite(s.x[i]) && Number.isFinite(s.y[i]) && (!xLog || s.x[i] > 0);
  const lim = (v: number) => Math.max(y0 - (y1 - y0) * 2, Math.min(y1 + (y1 - y0) * 2, v));
  if (type === 'line' || type === 'step') {
    let d = '', pen = false;
    for (let i = 0; i < s.x.length; i++) {
      if (!ok(i)) { pen = false; continue; }
      const px = X(s.x[i]).toFixed(1), py = Y(lim(s.y[i])).toFixed(1);
      if (type === 'step' && pen) d += `H${px}`;
      d += `${pen ? 'L' : 'M'}${px} ${py}`; pen = true;
    }
    g.append(el('path', { d, fill: 'none', stroke: col, 'stroke-width': s.width ?? 1.8, 'stroke-linejoin': 'round', 'stroke-dasharray': s.dash ? '6 4' : s.dot ? '2 3' : '' }));
    if (s.marker) for (let i = 0; i < s.x.length; i++) if (ok(i)) g.append(el('circle', { cx: X(s.x[i]), cy: Y(lim(s.y[i])), r: s.size ?? 3, fill: col }));
  } else if (type === 'scatter') {
    for (let i = 0; i < s.x.length; i++) if (ok(i)) g.append(el('circle', { cx: X(s.x[i]), cy: Y(lim(s.y[i])), r: s.size ?? 3, fill: col, opacity: 0.85 }));
  } else if (type === 'stem') {
    const b = s.base ?? y0;
    for (let i = 0; i < s.x.length; i++) if (ok(i)) {
      g.append(el('line', { x1: X(s.x[i]), x2: X(s.x[i]), y1: Y(lim(b)), y2: Y(lim(s.y[i])), stroke: col, 'stroke-width': s.width ?? 2 }));
      g.append(el('circle', { cx: X(s.x[i]), cy: Y(lim(s.y[i])), r: s.size ?? 3.2, fill: col }));
    }
  } else if (type === 'bar') {
    const bw = s.barWidth ?? 0.6, b = s.base ?? 0;
    for (let i = 0; i < s.x.length; i++) if (ok(i)) {
      const xa = X(s.x[i] - bw / 2), xb = X(s.x[i] + bw / 2), ya = Y(lim(Math.max(b, s.y[i]))), yb = Y(lim(Math.min(b, s.y[i])));
      g.append(el('rect', { x: Math.min(xa, xb), y: ya, width: Math.abs(xb - xa), height: Math.max(0.5, yb - ya), fill: col, opacity: 0.8 }));
    }
  }
}

function drawSmith(g: SVGGElement, X: (v: number) => number, Y: (v: number) => number, grid: string, axis: string, tick: string, font: string): void {
  const k = X(1) - X(0);
  const circ = (cx: number, cy: number, r: number, stroke = grid, w = 1) => el('circle', { cx: X(cx), cy: Y(cy), r: Math.abs(r * k), fill: 'none', stroke, 'stroke-width': w });
  const clip = el('g', {});
  for (const r of [0.2, 0.5, 1, 2, 5]) clip.append(circ(r / (1 + r), 0, 1 / (1 + r)));
  for (const x of [0.2, 0.5, 1, 2, 5]) for (const sgn of [1, -1]) {
    // reactance arc: centre (1, 1/x), radius 1/x, only the part inside |Γ| ≤ 1
    const cy = sgn / x, r = 1 / x;
    // intersection with the unit circle: Γ = ((x²−1) + 2jx·sgn)/(x²+1)
    const ex = (x * x - 1) / (x * x + 1), ey = (2 * x * sgn) / (x * x + 1);
    clip.append(el('path', { d: `M${X(1)} ${Y(0)} A${r * k} ${r * k} 0 0 ${sgn > 0 ? 0 : 1} ${X(ex)} ${Y(ey)}`, fill: 'none', stroke: grid, 'stroke-width': 1 }));
    void cy;
  }
  clip.append(el('line', { x1: X(-1), x2: X(1), y1: Y(0), y2: Y(0), stroke: grid, 'stroke-width': 1 }));
  clip.append(circ(0, 0, 1, axis, 1.4));
  for (const [r, lab] of [[0.2, '0.2'], [0.5, '0.5'], [1, '1'], [2, '2'], [5, '5']] as Array<[number, string]>) {
    clip.append(el('text', { x: X((r - 1) / (r + 1)) + 2, y: Y(0) - 3, fill: tick, 'font-size': 9, 'font-family': font }, lab));
  }
  g.append(clip);
}

function drawPolar(g: SVGGElement, X: (v: number) => number, Y: (v: number) => number, grid: string, tick: string, font: string, floor: number): void {
  const k = X(1) - X(0);
  const step = Math.abs(floor) > 40 ? 20 : 10;
  for (let d = 0; d > floor; d -= step) {
    const r = (d - floor) / -floor;
    g.append(el('circle', { cx: X(0), cy: Y(0), r: r * k, fill: 'none', stroke: grid, 'stroke-width': 1 }));
    g.append(el('text', { x: X(0) + 3, y: Y(r) - 2, fill: tick, 'font-size': 9, 'font-family': font }, `${d} dB`));
  }
  for (let a = 0; a < 360; a += 30) {
    const t = (a * Math.PI) / 180, xe = Math.sin(t), ye = Math.cos(t);
    g.append(el('line', { x1: X(0), y1: Y(0), x2: X(xe), y2: Y(ye), stroke: grid, 'stroke-width': 1 }));
    const lab = a > 180 ? a - 360 : a;
    g.append(el('text', { x: X(1.06 * xe), y: Y(1.06 * ye) + 3, 'text-anchor': 'middle', fill: tick, 'font-size': 9, 'font-family': font }, `${lab}°`));
  }
}

export function toCSV(spec: PlotSpec): string {
  const lines: string[] = [`# ${spec.title}`];
  spec.series.forEach((s, i) => {
    lines.push(`# series ${i + 1}: ${s.name ?? ''}`, `${spec.xLabel ?? 'x'},${s.name ?? spec.yLabel ?? 'y'}`);
    for (let k = 0; k < s.x.length; k++) lines.push(`${s.x[k]},${s.y[k]}`);
  });
  return lines.join('\n');
}
