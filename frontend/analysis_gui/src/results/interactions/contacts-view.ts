import {clear, h, hideTooltip, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {FeatureView, ResultsContext} from '../context';
import {residueOf} from './residue-fractions';
import {chartFrames, frameLineChart, preloadPictures} from '../charts/time-axes';

const MAX_RESIDUES = 16;

/** Interactions per frame (Desmond's contact timeline) and a residue × frame strip, darker for more contacts. */
export class ContactsView {
  readonly el: HTMLElement;
  private chart = h('div');
  private strip = h('div', {class: 'oa-contact-strip'});
  private counts = new Uint16Array(0);
  private disposeChart: (() => void) | null = null;

  constructor(private ctx: ResultsContext, private features: () => FeatureView[]) {
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'},
        h('span', {class: 'oa-small oa-muted'}, 'Interactions present in each frame (the filtered ones) with the binding mode below, then per residue.'),
        h('span', {class: 'grow'}),
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_contacts_per_frame`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.chart, this.strip);
    preloadPictures(ctx);
  }

  render(): void {
    const features = this.features();
    const n = this.ctx.nFrames;
    this.counts = new Uint16Array(n);
    for (const f of features) for (let p = 0; p < n; p++) this.counts[p] += f.flags[p];
    this.drawChart();
    this.drawStrip(features);
  }

  private drawChart(): void {
    this.disposeChart?.();
    const {from, to} = chartFrames(this.ctx);
    const yMax = Math.max(1, ...this.counts.subarray(from, to));
    const step = Math.max(1, Math.ceil(yMax / 5));
    const yTicks = Array.from({length: Math.floor(yMax / step) + 1}, (_, k) => k * step);
    const chart = frameLineChart(this.ctx, this.counts, {height: 216, yMax, yTicks, yFormat: String, color: '#4f46e5',
      meanLabel: (mean) => `mean ${mean.toFixed(1)}`,
      tip: (frame) => {
        const mode = this.ctx.modeAt(frame);
        return h('div', null, h('b', null, `Frame ${frame}`), ` · ${this.counts[this.ctx.position(frame)]} interactions`,
          mode ? h('div', {class: 'oa-muted'}, mode.label) : null);
      }});
    this.disposeChart = chart.dispose;
    this.chart.replaceChildren(chart.svg);
  }

  private drawStrip(features: FeatureView[]): void {
    clear(this.strip);
    const n = this.ctx.nFrames;
    const {start, end} = this.ctx.range;
    const {from, to} = chartFrames(this.ctx);
    const cols = to - from;
    const byResidue = new Map<string, FeatureView[]>();
    for (const f of features) {
      const key = residueOf(f).key;
      byResidue.set(key, [...(byResidue.get(key) ?? []), f]);
    }
    const rows = [...byResidue].map(([key, fs]) => {
      const counts = new Uint8Array(n);
      for (const f of fs) for (let p = 0; p < n; p++) counts[p] += f.flags[p];
      let present = 0;
      for (let p = start; p < end; p++) present += counts[p] ? 1 : 0;
      return {key, fs, counts, present};
    }).sort((a, b) => b.present - a.present).slice(0, MAX_RESIDUES);
    if (!rows.length) return;
    const canvas = h('canvas', {class: 'oa-contact-canvas', width: cols, height: rows.length});
    const g = canvas.getContext('2d')!;
    const image = g.createImageData(cols, rows.length);
    const top = Math.max(1, ...rows.map((r) => Math.max(...r.counts)));
    rows.forEach((row, i) => {
      for (let c = 0; c < cols; c++) {
        const p = from + c;
        const v = row.counts[p] / top;
        const inRange = p >= start && p < end;
        const shade = inRange ? [Math.round(238 - 159 * v), Math.round(242 - 172 * v), Math.round(255 - 26 * v)]
          : [Math.round(226 - 90 * v), Math.round(232 - 90 * v), Math.round(240 - 90 * v)];
        image.data.set(v ? [...shade, 255] : inRange ? [241, 245, 249, 255] : [203, 213, 225, 255], 4 * (i * cols + c));
      }
    });
    g.putImageData(image, 0, 0);
    canvas.style.height = `${rows.length * 14}px`;
    const at = (e: MouseEvent) => {
      const rect = canvas.getBoundingClientRect();
      const p = from + Math.min(cols - 1, Math.floor(((e.clientX - rect.left) / rect.width) * cols));
      return {frame: this.ctx.frames[p], p, row: rows[Math.min(rows.length - 1, Math.floor(((e.clientY - rect.top) / rect.height) * rows.length))]};
    };
    canvas.addEventListener('mousemove', (e) => {
      const {frame, p, row} = at(e);
      this.ctx.hoverFrame(frame);
      showTooltip(e, h('div', null, h('b', null, `${row.key} · frame ${frame}`), ` · ${row.counts[p]} interactions`));
    });
    canvas.addEventListener('mouseleave', () => { this.ctx.hoverFrame(null); hideTooltip(); });
    canvas.addEventListener('click', (e) => {
      const {frame, row} = at(e);
      this.ctx.selectFeatures(row.fs.map((f) => f.id));
      this.ctx.setFrame(frame);
    });
    this.strip.append(h('div', {class: 'oa-contact-labels'}, ...rows.map((r) => h('span', null, r.key))), canvas);
  }

  private exportCsv(): void {
    downloadCsv([['frame', 'interactions'], ...this.ctx.frames.map((f, p) => [f, this.counts[p]])],
      `${this.ctx.summary.name}_contacts_per_frame`);
  }

  dispose(): void {
    this.disposeChart?.();
  }
}
