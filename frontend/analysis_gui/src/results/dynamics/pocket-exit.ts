import {Dynamics} from '../../core/api';
import {h, pct, s} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {frameLineChart, M, niceStep} from '../charts/time-axes';
import {ResultsContext} from '../context';

const HEIGHT = 200;

/** How far the ligand centre is from where it started, with the frames beyond a threshold flagged:
 * partial unbinding shows up here before contacts are lost. */
export class PocketExit {
  readonly el: HTMLElement;
  private chart = h('div');
  private summary = h('div', {class: 'oa-small'});
  private values = new Float64Array(0);
  private threshold = 5;
  private disposeChart = () => {};

  constructor(private ctx: ResultsContext) {
    const out = h('output', null, `${this.threshold} Å`);
    const slider = h('input', {type: 'range', min: 1, max: 15, step: 0.5, value: this.threshold, oninput: () => {
      this.threshold = Number(slider.value);
      out.textContent = `${this.threshold} Å`;
      this.draw();
    }});
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Pocket exit'),
          h('div', {class: 'oa-small oa-muted'}, 'Distance of the ligand centre from its position in the first analysed frame, with every ' +
            'frame fitted on the protein backbone. Frames beyond the threshold are flagged in red.')),
        h('span', {class: 'grow'}),
        h('label', {class: 'oa-range'}, h('span', {class: 'oa-small oa-muted'}, 'Flag beyond'), slider, out),
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_pocket_exit`),
        exportButtons({CSV: () => downloadCsv([['frame', 'ligand_displacement_A'], ...ctx.frames.map((f, p) => [f, this.values[p]])],
          `${ctx.summary.name}_pocket_exit`)})),
      this.summary, this.chart);
  }

  render(data: Dynamics): void {
    const position = new Map(data.frames.map((f, i) => [f, i]));
    const start = data.path[0];
    this.values = Float64Array.from(this.ctx.frames, (f) => {
      const p = data.path[position.get(f) ?? 0];
      return p && start ? Math.hypot(p[0] - start[0], p[1] - start[1], p[2] - start[2]) : 0;
    });
    this.draw();
  }

  draw(): void {
    this.disposeChart();
    if (!this.values.length) return;
    const {frames, range} = this.ctx;
    const yMax = Math.max(this.threshold * 1.2, ...this.values.subarray(range.start, range.end)) * 1.05;
    const step = niceStep(yMax, 4);
    const chart = frameLineChart(this.ctx, this.values, {height: HEIGHT, yMax, yTicks: Array.from({length: Math.floor(yMax / step) + 1}, (_, k) => k * step),
      yFormat: (v) => v.toFixed(step < 1 ? 1 : 0), color: '#ea580c', meanLabel: (mean) => `mean ${mean.toFixed(2)} Å`,
      tip: (frame) => h('div', null, h('b', null, `Frame ${frame}`), ` · ${this.values[this.ctx.position(frame)].toFixed(2)} Å`)});
    this.disposeChart = chart.dispose;
    const half = (frames[1] - frames[0] || 1) / 2;
    const flagged: number[] = [];
    for (let p = range.start; p < range.end; p++) {
      if (this.values[p] <= this.threshold) continue;
      flagged.push(p);
      const x0 = chart.xOf(frames[p] - half);
      chart.plot.prepend(s('rect', {class: 'oa-exit', x: x0, y: M.top, width: Math.max(1, chart.xOf(frames[p] + half) - x0), height: HEIGHT - M.top - M.bottom}));
    }
    chart.plot.append(s('line', {class: 'oa-exit-line', x1: M.left, x2: chart.xOf(frames[range.end - 1]), y1: chart.yOf(this.threshold), y2: chart.yOf(this.threshold)}));
    let far = range.start;
    for (let p = range.start; p < range.end; p++) if (this.values[p] > this.values[far]) far = p;
    const n = range.end - range.start;
    this.summary.textContent = flagged.length
      ? `${flagged.length} of ${n} frames (${pct((100 * flagged.length) / n, 0)}) beyond ${this.threshold} Å, first at frame ${frames[flagged[0]]}; farthest ${this.values[far].toFixed(2)} Å at frame ${frames[far]}.`
      : `No frame beyond ${this.threshold} Å; farthest ${this.values[far].toFixed(2)} Å at frame ${frames[far]}.`;
    this.chart.replaceChildren(chart.svg);
  }

  dispose(): void {
    this.disposeChart();
  }
}
