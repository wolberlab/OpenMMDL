import {modeColor} from '../../core/colors';
import {BindingMode, lifetimes, Lifetimes} from '../../compute/derive';
import {clear, h, icon, pct} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {ResultsContext} from '../context';
import {depiction} from './ligand2d';
import {survivalChart, survivalText} from '../charts/survival-chart';
import {modeInteractions, modePicture, preloadPictures} from '../charts/time-axes';

const SHOWN = 10;

/** Dwell times in each binding mode from the frame labels, so unlike Markov rates they assume no memorylessness. */
export class ModeDwell {
  readonly el: HTMLElement;
  private chart = h('div');
  private table = h('div', {class: 'oa-life-table oa-dwell-table'});
  private rows: {mode: BindingMode; life: Lifetimes}[] = [];
  private highlighted: string | null = null;
  private expanded = new Set<number>();
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    this.el = h('div', {style: {marginTop: '18px'}},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Dwell times'),
          h('div', {class: 'oa-small oa-muted'}, 'How long the ligand stays in a binding mode once it enters it (Kaplan–Meier; a stay still going at the end of the range is censored). The 10 most frequent modes.')),
        h('span', {class: 'grow'}),
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_dwell_times`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.chart, this.table);
    const render = () => this.render();
    this.disposers.push(ctx.on('modes', render), ctx.on('mode', render));
    this.render();
    preloadPictures(ctx);
    if (ctx.summary.ligand && !ctx.summary.peptide) depiction(ctx.root, ctx.summary.ligand).then(render).catch(() => {});
  }

  private render(): void {
    const {start, end} = this.ctx.range;
    const labels = this.ctx.modes.labels;
    this.rows = this.ctx.modes.modes.slice(0, SHOWN).map((mode) => {
      const flags = new Uint8Array(labels.length);
      for (let p = start; p < end; p++) flags[p] = labels[p] === mode.index ? 1 : 0;
      return {mode, life: lifetimes(flags, start, end)};
    });
    clear(this.chart);
    const curves = this.rows.map(({mode, life}) => ({id: mode.label, color: modeColor(mode), life,
      tip: () => h('div', null, h('b', null, mode.label), h('div', null, this.summary(life)))}));
    this.chart.append(survivalChart(curves, this.ctx.stride, this.highlighted ?? this.ctx.selectedMode?.label ?? null,
      'Frames since the ligand entered the mode', 'Fraction still in the mode', 240));
    clear(this.table);
    this.table.append(h('div', {class: 'oa-life-row head'}, h('span'), h('span', null, 'Binding mode'), h('span', null, 'Frames'),
      h('span', null, 'Visits'), h('span', null, 'Mean dwell'), h('span', null, 'Longest'), h('span', null, 'In it at end')));
    for (const {mode, life} of this.rows) {
      const open = this.expanded.has(mode.index);
      const toggle = h('button', {class: 'oa-expand-btn', type: 'button', 'aria-expanded': String(open),
        title: open ? 'Hide the interactions' : 'Show what interacts with what in this binding mode',
        onclick: (e: MouseEvent) => {
          e.stopPropagation();
          if (open) this.expanded.delete(mode.index);
          else this.expanded.add(mode.index);
          this.render();
        }}, icon(open ? 'down' : 'next'));
      const row = h('div', {class: `oa-life-row ${this.ctx.selectedMode?.index === mode.index ? 'selected' : ''}`},
        h('span', null, toggle, h('span', {class: 'sw', style: {background: modeColor(mode)}})),
        h('span', {class: 'oa-dwell-mode'}, modePicture(this.ctx, mode),
          h('span', null, h('b', null, mode.label), h('small', null, `${mode.features.length} interactions`))),
        h('span', null, pct(mode.percent)),
        h('span', null, String(life.events)),
        h('span', null, `${(life.mean * this.ctx.stride).toFixed(1)} fr`),
        h('span', null, `${life.longest * this.ctx.stride} fr`),
        h('span', null, life.censored ? 'yes' : ''));
      row.addEventListener('mouseenter', () => this.highlight(mode.label));
      row.addEventListener('mouseleave', () => this.highlight(null));
      row.addEventListener('click', () => this.ctx.selectMode(mode));
      this.table.append(row);
      if (open)
        this.table.append(h('div', {class: 'oa-life-expand'}, modeInteractions(this.ctx, mode),
          this.ctx.openTab ? h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => {
            this.ctx.selectMode(mode);
            this.ctx.openTab?.('modes');
          }}, 'Open in Binding modes') : null));
    }
  }

  private summary(life: Lifetimes): string {
    return `${life.events} visits · mean dwell ${(life.mean * this.ctx.stride).toFixed(1)} frames · longest ${life.longest * this.ctx.stride}`;
  }

  private highlight(label: string | null): void {
    this.highlighted = label;
    const svg = this.chart.querySelector('svg');
    if (!svg) return;
    svg.querySelectorAll<SVGPathElement>('path.curve').forEach((path, i) =>
      path.setAttribute('stroke-width', label && this.rows[i]?.mode.label === label ? '3.5' : '2'));
  }

  private exportCsv(): void {
    downloadCsv([['binding_mode', 'percent_of_frames', 'visits', 'mean_dwell_frames', 'longest_frames', 'in_mode_at_end',
      'survival_frames_probability'],
    ...this.rows.map(({mode, life}) => [mode.label, mode.percent.toFixed(2), life.events, (life.mean * this.ctx.stride).toFixed(2),
      life.longest * this.ctx.stride, life.censored, survivalText(life, this.ctx.stride)])],
    `${this.ctx.summary.name}_dwell_times`);
  }

  dispose(): void {
    this.disposers.forEach((d) => d());
  }
}
