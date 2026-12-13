import {Dynamics, LigandProperty} from '../../core/api';
import {modeColor} from '../../core/colors';
import {BindingMode, histogram} from '../../compute/derive';
import {h, icon, pct, s} from '../../core/dom';
import {downloadCsv, exportButtons} from '../../core/export';
import {frameLineChart, M, modeInteractions, modePicture, niceStep, preloadPictures} from '../charts/time-axes';
import {ResultsContext} from '../context';
import {depiction} from '../modes/ligand2d';

const HEIGHT = 170;
const BINS = 16;
const HIST_W = 130;
const TABLE_MODES = 10;

const PROPERTIES: {key: LigandProperty; title: string; short: string; unit: string; digits: number; color: string}[] = [
  {key: 'buried', title: 'Buried fraction', short: 'Buried', unit: '%', digits: 1, color: '#0d9488'},
  {key: 'sasa', title: 'Solvent-accessible surface', short: 'SASA', unit: 'Å²', digits: 0, color: '#4f46e5'},
  {key: 'psa', title: '3D polar surface area', short: 'Polar surface', unit: 'Å²', digits: 0, color: '#e11d48'},
  {key: 'rgyr', title: 'Radius of gyration', short: 'Rgyr', unit: 'Å', digits: 2, color: '#d97706'},
  {key: 'hbonds', title: 'Intramolecular H-bonds', short: 'Intra H-bonds', unit: '', digits: 1, color: '#2563eb'},
];

const format = (p: (typeof PROPERTIES)[number], v: number) => `${v.toFixed(p.digits)}${p.unit ? ` ${p.unit}` : ''}`;

/** The frames the statistics cover when they are not the whole range: a binding mode's. */
export interface Focus {mode: BindingMode; positions: number[]}

/** Ligand surfaces, shape and intramolecular H-bonds: a table of their means per binding mode, and
 * every frame as a time chart with the distribution beside it on the same y axis. */
export class LigandProperties {
  readonly el: HTMLElement;
  private table = h('div', {class: 'oa-life-table oa-dyn-table'});
  private charts = h('div');
  private values = new Map<LigandProperty, Float64Array>();
  private focus: Focus | null = null;
  private expanded = new Set<number>();
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext, private onPick: (mode: BindingMode | null) => void) {
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Ligand properties'),
          h('div', {class: 'oa-small oa-muted'}, 'Surfaces by Shrake–Rupley (probe 1.4 Å, MDTraj) with the waters left out. ' +
            'Buried fraction: share of the ligand\'s own surface covered by the receptor. Polar surface: N, O and their hydrogens, ' +
            'of the ligand alone. H-bonds: donor–acceptor ≤ 3.0 Å, angle ≥ 150°, at least three bonds apart.')),
        h('span', {class: 'grow'}),
        exportButtons({CSV: () => this.exportCsv()})),
      h('div', {class: 'oa-small oa-muted'}, 'Mean per binding mode (the 10 most frequent); click a row to use its frames below and for the RMSF.'),
      this.table, this.charts);
    preloadPictures(ctx);
    const ligand = ctx.summary.peptide ? null : ctx.summary.ligand;
    if (ligand) depiction(ctx.root, ligand).then(() => this.values.size && this.drawTable()).catch(() => {});
  }

  render(data: Dynamics): void {
    const position = new Map(data.frames.map((f, i) => [f, i]));
    for (const {key} of PROPERTIES)
      this.values.set(key, Float64Array.from(this.ctx.frames, (f) => data.properties[key][position.get(f) ?? 0] ?? 0));
    this.redraw();
  }

  setFocus(focus: Focus | null): void {
    this.focus = focus;
    if (this.values.size) this.redraw();
  }

  redraw(): void {
    this.drawTable();
    this.drawCharts();
  }

  private mean(key: LigandProperty, positions: ArrayLike<number>): number {
    const values = this.values.get(key)!;
    let sum = 0;
    for (let i = 0; i < positions.length; i++) sum += values[positions[i]];
    return sum / Math.max(positions.length, 1);
  }

  private drawTable(): void {
    const {start, end} = this.ctx.range;
    const range = Array.from({length: end - start}, (_, k) => start + k);
    const row = (mode: BindingMode | null, positions: number[]) => {
      const selected = (this.focus?.mode.index ?? null) === (mode?.index ?? null);
      const open = mode !== null && this.expanded.has(mode.index);
      const toggle = mode ? h('button', {class: 'oa-expand-btn', type: 'button', 'aria-expanded': String(open),
        title: open ? 'Hide the interactions' : 'Show what interacts with what in this binding mode',
        onclick: (e: MouseEvent) => {
          e.stopPropagation();
          if (open) this.expanded.delete(mode.index);
          else this.expanded.add(mode.index);
          this.drawTable();
        }}, icon(open ? 'down' : 'next')) : null;
      const el = h('div', {class: `oa-life-row ${selected ? 'selected' : ''}`}, h('span', null, toggle),
        mode ? h('span', {class: 'oa-dwell-mode'}, modePicture(this.ctx, mode),
          h('span', null, h('span', {class: 'sw', style: {background: modeColor(mode)}}), h('b', null, ` ${mode.label}`),
            h('small', null, `${pct(mode.percent, 0)} of the frames`)))
          : h('span', null, h('b', null, 'All frames in the range'), h('small', null, `${positions.length} frames`)),
        ...PROPERTIES.map((p) => h('span', null, format(p, this.mean(p.key, positions)))));
      el.addEventListener('click', () => this.onPick(mode));
      if (!open || !mode) return [el];
      return [el, h('div', {class: 'oa-life-expand'}, modeInteractions(this.ctx, mode),
        this.ctx.openTab ? h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => {
          this.ctx.selectMode(mode);
          this.ctx.openTab?.('modes');
        }}, 'Open in Binding modes') : null)];
    };
    this.table.replaceChildren(
      h('div', {class: 'oa-life-row head'}, h('span'), h('span', null, 'Frames'), ...PROPERTIES.map((p) => h('span', null, p.short))),
      ...row(null, range),
      ...this.ctx.modes.modes.slice(0, TABLE_MODES).flatMap((mode) => row(mode, mode.positions)));
  }

  private drawCharts(): void {
    this.disposers.forEach((d) => d());
    this.disposers = [];
    const {start, end} = this.ctx.range;
    const focus = this.focus;
    this.charts.replaceChildren(...PROPERTIES.map((p) => {
      const values = this.values.get(p.key)!;
      const inRange = values.subarray(start, end);
      const shown = focus ? Float64Array.from(focus.positions, (i) => values[i]) : inRange;
      let lo = Math.min(...inRange);
      let hi = Math.max(...inRange);
      const pad = Math.max((hi - lo) * 0.15, p.key === 'hbonds' ? 1 : (Math.abs(hi) || 1) * 0.02);
      lo = Math.max(0, lo - pad);
      hi += pad;
      const step = p.key === 'hbonds' ? Math.max(1, Math.ceil((hi - lo) / 4)) : niceStep(hi - lo, 4);
      const yTicks: number[] = [];
      for (let v = Math.ceil(lo / step) * step; v <= hi; v += step) yTicks.push(v);
      const chart = frameLineChart(this.ctx, values, {height: HEIGHT, yMin: lo, yMax: hi, yTicks,
        yFormat: (v) => v.toFixed(Math.max(0, -Math.floor(Math.log10(step)))), color: p.color,
        meanOver: focus?.positions, meanLabel: (mean) => `mean${focus ? ` in ${focus.mode.label}` : ''} ${format(p, mean)}`,
        tip: (frame) => {
          const mode = this.ctx.modeAt(frame);
          return h('div', null, h('b', null, `Frame ${frame}`), ` · ${format(p, values[this.ctx.position(frame)])}`,
            mode ? h('div', {class: 'oa-muted'}, mode.label) : null);
        }});
      this.disposers.push(chart.dispose);
      return h('div', {class: 'oa-prop'}, h('div', {class: 'oa-prop-title'}, p.title, p.unit ? h('span', null, ` (${p.unit})`) : null),
        h('div', {class: 'oa-prop-charts'}, chart.svg,
          this.distribution(shown, lo, hi, chart.yOf, focus ? modeColor(focus.mode) : p.color)));
    }));
  }

  /** Histogram of the shown frames' values, bars growing to the right on the chart's own y scale. */
  private distribution(values: Float64Array, lo: number, hi: number, yOf: (v: number) => number, color: string): SVGSVGElement {
    const counts = histogram(values, lo, hi, BINS);
    const most = Math.max(1, ...counts);
    const width = (hi - lo) / BINS;
    // Stretched to the rendered height of the time chart beside it, so both share the y axis.
    const svg = s('svg', {class: 'oa-prop-hist', viewBox: `0 0 ${HIST_W} ${HEIGHT}`, preserveAspectRatio: 'none'});
    svg.append(s('line', {x1: 2, x2: 2, y1: M.top, y2: HEIGHT - M.bottom, stroke: '#cbd5e1', 'vector-effect': 'non-scaling-stroke'}));
    counts.forEach((count, b) => {
      if (!count) return;
      const y0 = yOf(lo + (b + 1) * width);
      svg.append(s('rect', {x: 2, y: y0, width: (count / most) * (HIST_W - 8), height: Math.max(1, yOf(lo + b * width) - y0 - 1),
        fill: color, 'fill-opacity': 0.55}));
    });
    return svg;
  }

  private exportCsv(): void {
    const unit = (p: (typeof PROPERTIES)[number]) => (p.unit ? `_${p.unit.replace('Å²', 'A2').replace('Å', 'A').replace('%', 'percent')}` : '');
    downloadCsv([['frame', 'binding_mode', ...PROPERTIES.map((p) => `${p.key}${unit(p)}`)],
      ...this.ctx.frames.map((f, i) => [f, this.ctx.modeAt(f)?.label ?? '', ...PROPERTIES.map((p) => this.values.get(p.key)![i])])],
    `${this.ctx.summary.name}_ligand_properties`);
  }

  dispose(): void {
    this.disposers.forEach((d) => d());
  }
}
