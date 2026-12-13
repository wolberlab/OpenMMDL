import {api} from '../../core/api';
import {h, icon} from '../../core/dom';
import {downloadCsv, exportButtons} from '../../core/export';
import {frameLineChart, niceStep} from '../charts/time-axes';
import {Measurement, ResultsContext} from '../context';
import {MEASURES} from '../view3d/measure';

const HEIGHT = 170;

/** Distances, angles and dihedrals of atoms picked with Measure in the 3D view, over every analysed frame. */
export class Measurements {
  readonly el: HTMLElement;
  private list = h('div');
  private values = new Map<number, Float64Array>();
  private disposers: (() => void)[] = [];
  private unsubscribe: () => void;

  constructor(private ctx: ResultsContext) {
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Measurements'),
          h('div', {class: 'oa-small oa-muted'}, 'Measure in the 3D view: pick two atoms for a distance, three for an angle or four for a dihedral; it is followed over the trajectory here.')),
        h('span', {class: 'grow'}), exportButtons({CSV: () => this.exportCsv()})),
      this.list);
    this.unsubscribe = ctx.on('measurements', () => void this.load());
    void this.load();
  }

  private async load(): Promise<void> {
    const ref = this.ctx.trajectory;
    const missing = this.ctx.measurements.filter((m) => !this.values.has(m.id));
    if (ref && missing.length) {
      try {
        const data = await api.measure(ref, missing.map((m) => m.atoms), this.ctx.frames);
        const position = new Map(data.frames.map((f, i) => [f, i]));
        missing.forEach((m, k) => this.values.set(m.id, Float64Array.from(this.ctx.frames, (f) => data.values[k][position.get(f) ?? 0] ?? 0)));
      } catch (e) {
        this.list.replaceChildren(h('div', {class: 'oa-note error'}, (e as Error).message));
        return;
      }
    }
    this.draw();
  }

  draw(): void {
    this.disposers.forEach((d) => d());
    this.disposers = [];
    const shown = this.ctx.measurements.filter((m) => this.values.has(m.id));
    if (!shown.length) {
      this.list.replaceChildren(h('div', {class: 'oa-small oa-muted'}, 'No measurements yet.'));
      return;
    }
    this.list.replaceChildren(...shown.map((m) => this.chart(m)));
  }

  private chart(m: Measurement): HTMLElement {
    const values = this.values.get(m.id)!;
    const unit = MEASURES.find((k) => k.atoms === m.atoms.length)?.unit ?? '';
    const {start, end} = this.ctx.range;
    const inRange = values.subarray(start, end);
    // Dihedrals run from −180° to 180°; distances and angles are never negative.
    const pad = unit === 'Å' ? 0.5 : 5;
    const lo = Math.min(...inRange) - pad;
    const hi = Math.max(...inRange) + pad;
    const yMin = m.atoms.length === 4 ? lo : Math.max(0, lo);
    const step = niceStep(hi - yMin, 4);
    const yTicks: number[] = [];
    for (let v = Math.ceil(yMin / step) * step; v <= hi; v += step) yTicks.push(v);
    const format = (v: number) => `${v.toFixed(unit === 'Å' ? 2 : 1)}${unit === 'Å' ? ' Å' : '°'}`;
    const chart = frameLineChart(this.ctx, values, {height: HEIGHT, yMin, yMax: hi, yTicks, yFormat: (v) => v.toFixed(step < 1 ? 1 : 0),
      color: '#0891b2', meanLabel: (mean) => `mean ${format(mean)}`,
      tip: (frame) => h('div', null, h('b', null, `Frame ${frame}`), ` · ${format(values[this.ctx.position(frame)])}`)});
    this.disposers.push(chart.dispose);
    return h('div', {class: 'oa-prop'},
      h('div', {class: 'oa-prop-title oa-measure-title'}, m.label, h('span', null, ` (${unit})`),
        h('button', {class: 'oa-btn oa-btn-sm oa-btn-icon', title: 'Remove this measurement', onclick: () => {
          this.values.delete(m.id);
          this.ctx.removeMeasurement(m.id);
        }}, icon('x'))),
      chart.svg);
  }

  private exportCsv(): void {
    const shown = this.ctx.measurements.filter((m) => this.values.has(m.id));
    downloadCsv([['frame', ...shown.map((m) => m.label)], ...this.ctx.frames.map((f, p) => [f, ...shown.map((m) => this.values.get(m.id)![p])])],
      `${this.ctx.summary.name}_measurements`);
  }

  dispose(): void {
    this.unsubscribe();
    this.disposers.forEach((d) => d());
  }
}
