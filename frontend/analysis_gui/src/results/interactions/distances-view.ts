import {api} from '../../core/api';
import {typeInfo} from '../../core/colors';
import {h, s} from '../../core/dom';
import {downloadCsv, exportButtons} from '../../core/export';
import {frameLineChart, M, niceStep} from '../charts/time-axes';
import {FeatureView, ResultsContext} from '../context';

const HEIGHT = 160;
const DEFAULT_SHOWN = 6;
/** Water bridges and metal complexes have no single ligand–protein distance. */
const UNTRACED = new Set(['waterbridge', 'metal']);

/** The actual ligand–protein distance of interactions in every frame, present or not, against the
 * cutoff PLIP detects them by, so interactions that are nearly formed become visible. */
export class DistancesView {
  readonly el: HTMLElement;
  private list = h('div');
  private note = h('div', {class: 'oa-small oa-muted'});
  private traces = new Map<string, {values: Float64Array; cutoff: number | null}>();
  private shown: FeatureView[] = [];
  private disposers: (() => void)[] = [];
  private request = 0;

  constructor(private ctx: ResultsContext, private features: () => FeatureView[]) {
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'},
        h('span', {class: 'oa-small oa-muted'}, 'Distance between the ligand and protein side of each interaction in every frame; the dashed ' +
          'line is the cutoff PLIP detects it by, and the coloured ticks on top mark the frames where it was found. Under the cutoff ' +
          'without the interaction, another criterion (an angle) failed, or PLIP kept a closer hydrophobic contact of that residue.'),
        h('span', {class: 'grow'}), exportButtons({CSV: () => this.exportCsv()})),
      this.note, this.list);
  }

  async render(): Promise<void> {
    const ref = this.ctx.trajectory;
    if (!ref) {
      this.list.replaceChildren(h('div', {class: 'oa-empty'}, 'Needs the trajectory written by the analysis.'));
      return;
    }
    const traceable = this.features().filter((f) => !UNTRACED.has(f.type));
    const selected = traceable.filter((f) => this.ctx.selected.has(f.id));
    this.shown = selected.length ? selected : [...traceable].sort((a, b) => this.ctx.share(b) - this.ctx.share(a)).slice(0, DEFAULT_SHOWN);
    this.note.textContent = selected.length ? `The ${selected.length} selected interaction${selected.length === 1 ? '' : 's'}.`
      : `The ${this.shown.length} most frequent interactions; select interactions (for example in the timeline) to see those instead.`;
    const missing = this.shown.filter((f) => !this.traces.has(f.id)).map((f) => f.id);
    if (missing.length) {
      const token = ++this.request;
      this.list.replaceChildren(h('div', {class: 'oa-small oa-muted'}, h('span', {class: 'oa-spinner'}), ' Measuring the distances in every frame…'));
      try {
        const data = await api.distances(ref, this.ctx.schemaDir, missing, this.ctx.frames);
        const position = new Map(data.frames.map((f, i) => [f, i]));
        for (const [id, trace] of Object.entries(data.distances))
          this.traces.set(id, {cutoff: trace.cutoff, values: Float64Array.from(this.ctx.frames, (f) => trace.values[position.get(f) ?? 0] ?? 0)});
      } catch (e) {
        this.list.replaceChildren(h('div', {class: 'oa-note error'}, (e as Error).message));
        return;
      }
      if (token !== this.request) return;
    }
    this.draw();
  }

  private draw(): void {
    this.disposers.forEach((d) => d());
    this.disposers = [];
    const {frames, range} = this.ctx;
    this.list.replaceChildren(...this.shown.map((f) => {
      const trace = this.traces.get(f.id);
      if (!trace) return h('div', {class: 'oa-small oa-muted'}, `${f.label} · ${f.sublabel}: the two sides could not be matched in the structure.`);
      const inRange = trace.values.subarray(range.start, range.end);
      const lo = Math.max(0, Math.min(...inRange, trace.cutoff ?? Infinity) - 0.4);
      const hi = Math.max(...inRange, trace.cutoff ?? 0) + 0.4;
      const step = niceStep(hi - lo, 4);
      const yTicks: number[] = [];
      for (let v = Math.ceil(lo / step) * step; v <= hi; v += step) yTicks.push(v);
      const color = typeInfo(f.type).color;
      const chart = frameLineChart(this.ctx, trace.values, {height: HEIGHT, yMin: lo, yMax: hi, yTicks,
        yFormat: (v) => v.toFixed(step < 1 ? 1 : 0), color, meanLabel: (mean) => `mean ${mean.toFixed(2)} Å`,
        tip: (frame) => {
          const p = this.ctx.position(frame);
          return h('div', null, h('b', null, `Frame ${frame}`), ` · ${trace.values[p].toFixed(2)} Å`,
            h('div', {class: 'oa-muted'}, f.flags[p] ? 'interaction found' : 'interaction not found'));
        }});
      this.disposers.push(chart.dispose);
      if (trace.cutoff !== null)
        chart.plot.append(s('line', {class: 'oa-cutoff', x1: M.left, x2: chart.xOf(frames[frames.length - 1]),
          y1: chart.yOf(trace.cutoff), y2: chart.yOf(trace.cutoff)}));
      const half = (frames[1] - frames[0] || 1) / 2;
      for (let p = 0; p < frames.length; p++)
        if (f.flags[p]) {
          const x0 = chart.xOf(frames[p] - half);
          chart.plot.append(s('rect', {x: x0, y: M.top - 8, width: Math.max(1, chart.xOf(frames[p] + half) - x0), height: 5, fill: color}));
        }
      const title = h('div', {class: 'oa-prop-title'}, h('span', {class: 'sw', style: {background: color}}), ` ${f.label}`,
        h('span', null, ` · ${f.sublabel}${trace.cutoff !== null ? ` · cutoff ${trace.cutoff} Å` : ''}`));
      title.addEventListener('mouseenter', () => this.ctx.hoverFeatures([f.id]));
      title.addEventListener('mouseleave', () => this.ctx.hoverFeatures([]));
      return h('div', {class: 'oa-prop'}, title, chart.svg);
    }));
  }

  private exportCsv(): void {
    const shown = this.shown.filter((f) => this.traces.has(f.id));
    downloadCsv([['frame', ...shown.map((f) => f.id)], ...this.ctx.frames.map((fr, p) => [fr, ...shown.map((f) => this.traces.get(f.id)!.values[p])])],
      `${this.ctx.summary.name}_interaction_distances`);
  }

  dispose(): void {
    this.request++;
    this.disposers.forEach((d) => d());
  }
}
