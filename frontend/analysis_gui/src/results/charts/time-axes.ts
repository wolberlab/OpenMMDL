import {LigandDepiction} from '../../core/api';
import {modeColor, typeInfo, typeRank} from '../../core/colors';
import {BindingMode} from '../../compute/derive';
import {h, hideTooltip, icon, pct, s, showTooltip} from '../../core/dom';
import {FeatureView, ResultsContext} from '../context';
import {depiction, ligandThumbnail} from '../modes/ligand2d';

/** Height of the binding-mode strip under a time chart, and its gap to the plot. */
const STRIP = 12;
const STRIP_GAP = 4;

const pictures = new Map<string, LigandDepiction | null>();

/** Start loading the ligand depiction used by modePicture. */
export function preloadPictures(ctx: ResultsContext): void {
  const name = ctx.summary.ligand;
  if (!name || ctx.summary.peptide) return;
  const key = `${ctx.root}|${name}`;
  if (pictures.has(key)) return;
  pictures.set(key, null);
  depiction(ctx.root, name).then((data) => pictures.set(key, data)).catch(() => pictures.delete(key));
}

/** The ligand in 2D with a binding mode's interactions highlighted, once the depiction has loaded. */
export function modePicture(ctx: ResultsContext, mode: BindingMode): HTMLElement | null {
  preloadPictures(ctx);
  const data = pictures.get(`${ctx.root}|${ctx.summary.ligand}`);
  if (!data) return null;
  const features = mode.features.map((id) => ctx.byId.get(id)).filter((f): f is FeatureView => Boolean(f));
  return h('div', {class: 'oa-mode-pic'}, ligandThumbnail(data, features));
}

function modeTip(ctx: ResultsContext, mode: BindingMode, extra: Node | null = null): HTMLElement {
  return h('div', null, h('b', null, mode.label), extra,
    h('div', null, `${pct(mode.percent)} of the frames · ${mode.features.length} interactions`),
    modePicture(ctx, mode), h('div', {class: 'oa-muted'}, 'Click for its interactions'));
}

/** What interacts with what in a binding mode, grouped by interaction type; hovering one shows it in 3D. */
export function modeInteractions(ctx: ResultsContext, mode: BindingMode): HTMLElement {
  const features = mode.features.map((id) => ctx.byId.get(id)).filter((f): f is FeatureView => Boolean(f))
    .sort((a, b) => typeRank(a.type) - typeRank(b.type) || a.label.localeCompare(b.label));
  return h('div', {class: 'oa-mode-ints'}, ...features.map((f) => {
    const row = h('div', {class: 'oa-mode-int', title: f.id},
      h('span', {class: 'sw', style: {background: typeInfo(f.type).color}}), h('b', null, f.label), h('span', null, f.sublabel));
    row.addEventListener('mouseenter', () => ctx.hoverFeatures([f.id]));
    row.addEventListener('mouseleave', () => ctx.hoverFeatures([]));
    return row;
  }));
}

let closeCard: (() => void) | null = null;

/** A card next to the pointer with the binding mode in 2D and its interactions; closes on Escape or a click elsewhere. */
function showModeCard(ctx: ResultsContext, mode: BindingMode, event: MouseEvent): void {
  closeCard?.();
  const card = h('div', {class: 'oa-mode-card-pop', role: 'dialog'},
    h('div', {class: 'head'}, h('b', null, mode.label),
      h('span', {class: 'oa-muted'}, `${pct(mode.percent)} of the frames · ${mode.features.length} interactions`),
      h('button', {class: 'oa-btn oa-btn-sm oa-btn-icon', title: 'Close', onclick: () => closeCard?.()}, icon('x'))),
    modePicture(ctx, mode), modeInteractions(ctx, mode),
    ctx.openTab ? h('button', {class: 'oa-btn oa-btn-sm', onclick: () => { closeCard?.(); ctx.openTab?.('modes'); }},
      'Open in Binding modes') : null);
  document.body.append(card);
  const left = Math.min(event.clientX + 14, window.innerWidth - card.offsetWidth - 12);
  const top = Math.min(event.clientY + 14, window.innerHeight - card.offsetHeight - 12);
  card.style.left = `${Math.max(12, left)}px`;
  card.style.top = `${Math.max(12, top)}px`;
  const outside = (e: MouseEvent) => { if (!card.contains(e.target as Node)) closeCard?.(); };
  const escape = (e: KeyboardEvent) => { if (e.key === 'Escape') closeCard?.(); };
  setTimeout(() => document.addEventListener('mousedown', outside), 0);
  document.addEventListener('keydown', escape);
  closeCard = () => {
    card.remove();
    document.removeEventListener('mousedown', outside);
    document.removeEventListener('keydown', escape);
    ctx.hoverFeatures([]);
    closeCard = null;
  };
}

/** Trajectory frames and analysed-frame positions a time chart shows: all, or the range when zoomed. */
export function chartFrames(ctx: ResultsContext): {lo: number; hi: number; from: number; to: number} {
  const {start, end} = ctx.zoomCharts ? ctx.range : {start: 0, end: ctx.nFrames};
  return {lo: ctx.frames[start], hi: ctx.frames[end - 1], from: start, to: end};
}

export function niceStep(range: number, ticks: number): number {
  const raw = range / ticks;
  const mag = 10 ** Math.floor(Math.log10(raw || 1));
  const norm = raw / mag;
  return (norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10) * mag;
}

export const W = 900;
/** The bottom margin holds the binding-mode strip, then the frame ticks. */
export const M = {left: 48, right: 16, top: 12, bottom: 48};

export interface TimeChart {
  svg: SVGSVGElement;
  /** Where the caller draws grid and data, under the out-of-range shading. */
  plot: SVGGElement;
  xOf: (frame: number) => number;
  yOf: (v: number) => number;
  dispose: () => void;
}

interface TimeChartOptions {
  height: number;
  yMax: number;
  /** Bottom of the y axis; 0 unless given. */
  yMin?: number;
  yTicks: number[];
  yFormat: (v: number) => string;
  /** Trajectory frame nearest to the pointer at plot x; by default the nearest analysed frame. */
  nearest?: (x: number) => number;
  tip: (frame: number) => Node;
  /** x domain when not zoomed, if it differs from the analysed frames. */
  domain?: [number, number];
}

/** A chart over trajectory frames with mode strip, out-of-range shading, frame cursor and shared hover line. */
export function timeChart(ctx: ResultsContext, o: TimeChartOptions): TimeChart {
  const H = o.height;
  const {lo, hi, from, to} = chartFrames(ctx);
  const [x0, x1] = !ctx.zoomCharts && o.domain ? o.domain : [lo, hi];
  const plotW = W - M.left - M.right;
  const xOf = (f: number) => M.left + ((f - x0) / Math.max(x1 - x0, 1)) * plotW;
  const yMin = o.yMin ?? 0;
  const yOf = (v: number) => H - M.bottom - ((v - yMin) / (o.yMax - yMin || 1)) * (H - M.top - M.bottom);
  const svg = s('svg', {class: 'oa-chart', viewBox: `0 0 ${W} ${H}`});
  const plot = s('g');
  svg.append(plot);
  for (const v of o.yTicks)
    plot.append(s('line', {class: 'grid', x1: M.left, x2: W - M.right, y1: yOf(v), y2: yOf(v)}),
      s('text', {x: M.left - 6, y: yOf(v) + 4, 'text-anchor': 'end'}, o.yFormat(v)));
  const xStep = niceStep(x1 - x0, 8);
  for (let f = Math.ceil(x0 / xStep) * xStep; f <= x1; f += xStep)
    svg.append(s('text', {x: xOf(f), y: H - M.bottom + STRIP_GAP + STRIP + 14, 'text-anchor': 'middle'}, String(f)));
  svg.append(modeStrip(ctx, xOf, H - M.bottom + STRIP_GAP, M.left - 6));
  const {start, end} = ctx.range;
  if (!ctx.zoomCharts && (start > 0 || end < ctx.nFrames)) {
    const a = xOf(ctx.frames[start]);
    const b = xOf(ctx.frames[end - 1]);
    svg.append(s('rect', {class: 'out', x: M.left, y: M.top, width: Math.max(0, a - M.left), height: H - M.top - M.bottom}),
      s('rect', {class: 'out', x: b, y: M.top, width: Math.max(0, W - M.right - b), height: H - M.top - M.bottom}));
  }
  const disposers = [trackLine(ctx, svg, xOf, H, 'cursor', 'frame'), trackLine(ctx, svg, xOf, H, 'oa-hover-line', 'hoverFrame')];
  const nearest = o.nearest ?? ((x: number) =>
    ctx.frames[Math.min(to - 1, Math.max(from, from + Math.round(((x - M.left) / plotW) * (to - 1 - from))))]);
  const overlay = s('rect', {x: M.left, y: M.top, width: plotW, height: H - M.top - M.bottom, fill: 'transparent',
    style: 'cursor: crosshair'});
  const frameAt = (e: MouseEvent) => {
    const rect = svg.getBoundingClientRect();
    return nearest(((e.clientX - rect.left) / rect.width) * W);
  };
  overlay.addEventListener('mousemove', (e) => {
    const frame = frameAt(e);
    ctx.hoverFrame(frame);
    showTooltip(e, o.tip(frame));
  });
  overlay.addEventListener('mouseleave', () => { ctx.hoverFrame(null); hideTooltip(); });
  overlay.addEventListener('click', (e) => ctx.setFrame(frameAt(e)));
  svg.append(overlay);
  return {svg, plot, xOf, yOf, dispose: () => disposers.forEach((d) => d())};
}

/** A vertical line that follows the shown frame or the frame hovered in any time chart; returns the disposer. */
function trackLine(ctx: ResultsContext, svg: SVGSVGElement, xOf: (frame: number) => number, height: number, cls: string,
  event: 'frame' | 'hoverFrame'): () => void {
  const line = s('line', {class: cls, y1: M.top, y2: height - M.bottom, visibility: 'hidden'});
  svg.append(line);
  const move = (frame: number | null) => {
    const {lo, hi} = chartFrames(ctx);
    const visible = frame !== null && frame >= lo && frame <= hi;
    line.setAttribute('visibility', visible ? 'visible' : 'hidden');
    if (!visible) return;
    line.setAttribute('x1', String(xOf(frame)));
    line.setAttribute('x2', String(xOf(frame)));
  };
  if (event === 'frame') move(ctx.frame);
  return ctx.on(event, move);
}

/** One value per analysed frame as a line, with its mean over the range (or over the given
 * positions, such as a binding mode's frames) as a dashed reference. */
export function frameLineChart(ctx: ResultsContext, values: ArrayLike<number>, o: Omit<TimeChartOptions, 'nearest' | 'domain'> & {
  color: string; meanLabel: (mean: number) => string; meanOver?: number[]}): TimeChart {
  const chart = timeChart(ctx, o);
  const {frames, range} = ctx;
  const {from, to} = chartFrames(ctx);
  let d = '';
  for (let p = from; p < to; p++) d += `${d ? 'L' : 'M'}${chart.xOf(frames[p]).toFixed(1)},${chart.yOf(values[p]).toFixed(1)}`;
  const over = o.meanOver ?? Array.from({length: range.end - range.start}, (_, k) => range.start + k);
  const mean = over.reduce((sum, p) => sum + values[p], 0) / Math.max(over.length, 1);
  const xEnd = chart.xOf(frames[range.end - 1]);
  chart.plot.append(s('path', {d, fill: 'none', stroke: o.color, 'stroke-width': 1.8, 'stroke-linejoin': 'round'}),
    s('line', {class: 'ref', x1: chart.xOf(frames[range.start]), x2: xEnd, y1: chart.yOf(mean), y2: chart.yOf(mean)}),
    s('text', {class: 'ref-label', x: xEnd - 4, y: chart.yOf(mean) - 5, 'text-anchor': 'end'}, o.meanLabel(mean)));
  return chart;
}

/** The binding mode of every frame under a time chart; hovering a stretch shows the mode in 2D. */
function modeStrip(ctx: ResultsContext, xOfFrame: (frame: number) => number, y: number, labelX: number): SVGGElement {
  const g = s('g', {class: 'oa-mode-strip-svg'});
  g.append(s('text', {class: 'strip-label', x: labelX, y: y + STRIP - 2, 'text-anchor': 'end'}, 'mode'));
  const {labels} = ctx.modes;
  const byIndex = new Map(ctx.modes.modes.map((m) => [m.index, m]));
  const {from, to} = chartFrames(ctx);
  const edge = (p: number) => (p <= from ? ctx.frames[from] : p >= to ? ctx.frames[to - 1]
    : (ctx.frames[p] + ctx.frames[p - 1]) / 2);
  let start = from;
  for (let p = from + 1; p <= to; p++) {
    if (p < to && labels[p] === labels[start]) continue;
    const mode = byIndex.get(labels[start]);
    if (mode) {
      const x0 = xOfFrame(edge(start));
      const rect = s('rect', {x: x0, y, width: Math.max(1, xOfFrame(edge(p)) - x0), height: STRIP, fill: modeColor(mode)});
      rect.addEventListener('mousemove', (e) => showTooltip(e, modeTip(ctx, mode)));
      rect.addEventListener('mouseleave', hideTooltip);
      rect.addEventListener('click', (e) => {
        hideTooltip();
        ctx.selectMode(mode);
        showModeCard(ctx, mode, e);
      });
      g.append(rect);
    }
    start = p;
  }
  return g;
}
