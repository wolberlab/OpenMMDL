import {api} from '../../core/api';
import {contactRecall} from '../../compute/derive';
import {h, s} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {ResultsContext} from '../context';
import {SimilarityMap} from './similarity';
import {chartFrames, frameLineChart, M, niceStep, preloadPictures, timeChart, W} from '../charts/time-axes';

const COLORS = ['#4f46e5', '#0ea5e9', '#f97316', '#10b981', '#e11d48'];
const H = 316;

export function seriesLabel(name: string): string {
  if (name === 'backbone') return 'Backbone';
  if (name === 'protein') return 'Protein';
  if (name === 'nucleicbackbone') return 'Nucleic backbone';
  if (name === 'nucleic') return 'Nucleic acid';
  if (name.startsWith('resname ')) return `Ligand (${name.slice(8)})`;
  if (name.startsWith('chainID ')) return `Peptide (chain ${name.slice(8)})`;
  return name;
}

export function stats(values: (number | null)[]): {mean: number; median: number; max: number; last: number} {
  const v = values.filter((x): x is number => x !== null);
  const sorted = [...v].sort((a, b) => a - b);
  return {
    mean: v.reduce((a, b) => a + b, 0) / Math.max(v.length, 1),
    median: sorted[Math.floor(sorted.length / 2)] ?? 0,
    max: sorted[sorted.length - 1] ?? 0,
    last: v[v.length - 1] ?? 0,
  };
}

/** RMSD over time (RMSD/RMSD_over_time.csv) as an interactive line chart. */
export class RmsdPanel {
  readonly el: HTMLElement;
  private chart = h('div');
  private hidden = new Set<string>();
  private disposers: (() => void)[] = [];
  private similarity: SimilarityMap;
  private statsHost = h('div');
  private recall = h('div');
  private charts: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    const rmsd = ctx.summary.rmsd;
    const matrix = ctx.summary.rmsdMatrix;
    const matrixFile = ctx.summary.files.find((f) => f.path === matrix);
    this.similarity = new SimilarityMap(ctx);
    preloadPictures(ctx);
    this.el = h('div', null,
      h('div', {class: 'oa-panel-head'},
        h('div', null, h('h3', null, 'RMSD over time'),
          h('div', {class: 'oa-small oa-muted'}, 'Every series is fitted on the protein backbone of frame 0. The ligand is not refitted, ' +
            'so its RMSD measures how far the pose moves in the pocket, not the ligand\'s own flexibility. The strip under the chart is the binding mode of every frame. ' +
            'Click the chart to show that frame in 3D.')),
        rmsd ? h('div', {class: 'oa-panel-tools'},
          svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_rmsd`),
          exportButtons({CSV: () => downloadCsv([['frame', ...rmsd.series.map((sr) => seriesLabel(sr.name))],
            ...rmsd.frames.map((f, i) => [f, ...rmsd.series.map((sr) => sr.values[i])])], `${ctx.summary.name}_rmsd`)})) : null),
      rmsd ? this.chart : h('div', {class: 'oa-empty'}, 'No RMSD/RMSD_over_time.csv in this folder.'),
      rmsd ? this.statsHost : null,
      this.recall,
      h('div', {class: 'oa-two', style: {marginTop: '18px'}},
        this.similarity.el,
        matrix ? h('div', null,
          h('div', {class: 'oa-h4'}, 'RMSD between frames'),
          matrixFile?.inline === false ? h('a', {href: api.fileUrl(ctx.root, matrix), target: '_blank'}, 'Open the RMSD matrix figure') :
            h('img', {class: 'oa-fig', src: api.fileUrl(ctx.root, matrix), alt: 'RMSD between frames', loading: 'lazy'})) :
          h('div', {class: 'oa-small oa-muted'}, 'Run the analysis with “RMSD between frames” (-r) to compare with the pairwise RMSD matrix.')));
    this.redraw();
    this.disposers.push(ctx.on('filter', () => this.redraw()), ctx.on('modes', () => this.redraw()));
  }

  private redraw(): void {
    this.charts.forEach((d) => d());
    this.charts = [];
    if (this.ctx.summary.rmsd) {
      this.draw();
      this.fillStats();
    }
    this.drawRecall();
  }

  /** Statistics over the frames in the range, with the share of frames within 2 Å of the start. */
  private fillStats(): void {
    const rmsd = this.ctx.summary.rmsd!;
    const {frames, range} = this.ctx;
    const lo = frames[range.start];
    const hi = frames[range.end - 1];
    const rows = rmsd.series.map((series) => {
      const values = series.values.filter((_, i) => rmsd.frames[i] >= lo && rmsd.frames[i] <= hi);
      const st = stats(values);
      const present = values.filter((v): v is number => v !== null);
      const under = present.filter((v) => v < 2).length / Math.max(present.length, 1);
      return h('tr', null, h('td', null, seriesLabel(series.name)),
        ...[st.mean, st.median, st.max, st.last].map((v) => h('td', null, `${v.toFixed(2)} Å`)),
        h('td', null, `${Math.round(100 * under)}%`));
    });
    const whole = range.start === 0 && range.end === this.ctx.nFrames;
    this.statsHost.replaceChildren(h('table', {class: 'oa-kv', style: {marginTop: '10px', maxWidth: '720px'}},
      h('tr', null, ...[whole ? '' : `Frames ${lo}–${hi}`, 'Mean', 'Median', 'Max', 'Last frame', 'Under 2 Å'].map((text) =>
        h('td', {style: {fontWeight: '700'}, title: text === 'Under 2 Å' ? 'Share of frames within 2 Å of the starting structure: for the ligand, how often the pose is kept' : undefined}, text))),
      ...rows));
  }

  /** Share of the first analysed frame's interactions still present in every frame. */
  private drawRecall(): void {
    const recall = contactRecall(this.ctx.features, 0, this.ctx.nFrames);
    if (!recall) {
      this.recall.replaceChildren();
      return;
    }
    const native = this.ctx.features.filter((f) => f.flags[0]).length;
    const chart = frameLineChart(this.ctx, recall, {height: 216, yMax: 1, yTicks: [0, 0.25, 0.5, 0.75, 1],
      yFormat: (v) => v.toFixed(2), color: '#7c3aed', meanLabel: (mean) => `mean ${Math.round(100 * mean)}% kept`,
      tip: (frame) => {
        const mode = this.ctx.modeAt(frame);
        return h('div', null, h('b', null, `Frame ${frame}`),
          ` · ${Math.round(recall[this.ctx.position(frame)] * native)} of ${native} kept`,
          mode ? h('div', {class: 'oa-muted'}, mode.label) : null);
      }});
    this.charts.push(chart.dispose);
    this.recall.replaceChildren(h('div', {class: 'oa-h4', style: {marginTop: '18px'}}, 'Starting contacts kept'),
      h('div', {class: 'oa-small oa-muted'}, `Share of the ${native} interactions of the first analysed frame (frame ${this.ctx.frames[0]}) ` +
        'present in each frame: a contact-based measure of whether the starting pose is kept.'), chart.svg);
  }

  private draw(): void {
    const rmsd = this.ctx.summary.rmsd!;
    const frames = rmsd.frames;
    const {lo, hi} = chartFrames(this.ctx);
    const [x0, x1] = this.ctx.zoomCharts ? [lo, hi] : [frames[0], frames[frames.length - 1] || 1];
    const inView = (j: number) => frames[j] >= x0 && frames[j] <= x1;
    const series = rmsd.series.filter((sr) => !this.hidden.has(sr.name));
    const yMax = Math.max(0.5, ...series.flatMap((sr) => sr.values.filter((v, j): v is number => v !== null && inView(j)))) * 1.08;
    const yStep = niceStep(yMax, 5);
    const index = new Map(frames.map((f, j) => [f, j]));
    const chart = timeChart(this.ctx, {height: H, yMax, domain: [x0, x1],
      yTicks: Array.from({length: Math.floor(yMax / yStep) + 1}, (_, k) => k * yStep),
      yFormat: (v) => v.toFixed(yStep < 1 ? 1 : 0),
      nearest: (x) => {
        const target = x0 + ((x - M.left) / (W - M.left - M.right)) * (x1 - x0);
        let best = frames.findIndex((f) => f >= x0);
        for (let j = best + 1; j < frames.length && frames[j] <= x1; j++) if (Math.abs(frames[j] - target) < Math.abs(frames[best] - target)) best = j;
        return frames[best];
      },
      tip: (frame) => {
        const mode = this.ctx.modeAt(frame);
        const j = index.get(frame)!;
        return h('div', null, h('b', null, `Frame ${frame}`), mode ? ` · ${mode.label}` : '',
          ...series.map((sr) => h('div', null, `${seriesLabel(sr.name)}: ${sr.values[j]?.toFixed(2) ?? '–'} Å`)));
      }});
    this.charts.push(chart.dispose);
    chart.plot.append(s('line', {class: 'axis', x1: M.left, x2: W - M.right, y1: H - M.bottom, y2: H - M.bottom}),
      s('text', {x: (W + M.left) / 2, y: H - 2, 'text-anchor': 'middle'}, 'Frame'),
      s('text', {x: 12, y: (H - M.bottom) / 2, transform: `rotate(-90 12 ${(H - M.bottom) / 2})`, 'text-anchor': 'middle'}, 'RMSD (Å)'));
    rmsd.series.forEach((sr, i) => {
      if (this.hidden.has(sr.name)) return;
      let d = '';
      sr.values.forEach((v, j) => {
        if (v !== null && inView(j)) d += `${d ? 'L' : 'M'}${chart.xOf(frames[j]).toFixed(1)},${chart.yOf(v).toFixed(1)}`;
      });
      chart.plot.append(s('path', {d, fill: 'none', stroke: COLORS[i % COLORS.length], 'stroke-width': 1.8}));
    });

    const legend = h('div', {class: 'oa-chips', style: {marginBottom: '8px'}}, ...rmsd.series.map((sr, i) =>
      h('button', {class: `oa-chip ${this.hidden.has(sr.name) ? 'off' : ''}`, onclick: () => {
        if (!this.hidden.delete(sr.name)) this.hidden.add(sr.name);
        this.redraw();
      }}, h('span', {class: 'sw', style: {background: COLORS[i % COLORS.length]}}), seriesLabel(sr.name))));
    this.chart.replaceChildren(legend, chart.svg);
  }

  dispose(): void {
    this.similarity.dispose();
    this.charts.forEach((d) => d());
    this.disposers.forEach((d) => d());
  }
}
