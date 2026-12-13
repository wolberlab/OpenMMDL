import {MODE_PALETTE, typeInfo} from '../../core/colors';
import {lifetimes, Lifetimes} from '../../compute/derive';
import {clear, h, pct} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {FeatureView, ResultsContext} from '../context';
import {survivalChart, survivalText} from '../charts/survival-chart';

const DEFAULT_CURVES = 5;

interface Item {
  feature: FeatureView;
  life: Lifetimes;
}

/** How long each interaction lasts once formed (Kaplan–Meier; runs open at the range end are censored). */
export class LifetimesView {
  readonly el: HTMLElement;
  private chart = h('div');
  private table = h('div', {class: 'oa-life-table'});
  private items: Item[] = [];
  private checked: string[] | null = null;
  private highlighted: string | null = null;

  constructor(private ctx: ResultsContext, private features: () => FeatureView[]) {
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'},
        h('span', {class: 'oa-small oa-muted'},
          'Probability that an interaction, once formed, still holds after t frames. Each uninterrupted stretch is one event; stretches still open at the end of the range are censored.'),
        h('span', {class: 'grow'}),
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_lifetimes`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.chart, this.table);
  }

  render(): void {
    const {start, end} = this.ctx.range;
    this.items = this.features().map((feature) => ({feature, life: lifetimes(feature.flags, start, end)}))
      .filter((item) => item.life.events > 0)
      .sort((a, b) => b.life.mean - a.life.mean);
    const ids = new Set(this.items.map((i) => i.feature.id));
    if (this.checked) this.checked = this.checked.filter((id) => ids.has(id));
    if (!this.checked?.length)
      this.checked = [...this.items].sort((a, b) => this.ctx.share(b.feature) - this.ctx.share(a.feature))
        .slice(0, DEFAULT_CURVES).map((i) => i.feature.id);
    this.drawChart();
    this.drawTable();
  }

  private color(id: string): string {
    return MODE_PALETTE[this.checked!.indexOf(id) % MODE_PALETTE.length];
  }

  private drawChart(): void {
    clear(this.chart);
    if (!this.items.length) {
      this.chart.append(h('div', {class: 'oa-empty'}, 'No interactions match the filters.'));
      return;
    }
    const curves = this.items.filter((i) => this.checked!.includes(i.feature.id))
      .map((item) => ({id: item.feature.id, color: this.color(item.feature.id), life: item.life, tip: () => this.tip(item)}));
    this.chart.append(survivalChart(curves, this.ctx.stride, this.highlighted, 'Frames since the interaction formed',
      'Fraction still formed'));
  }

  private tip(item: Item): HTMLElement {
    const life = item.life;
    return h('div', null, h('b', null, `${item.feature.label}`), h('div', {class: 'oa-muted'}, item.feature.sublabel),
      h('div', null, `${life.events} events · mean lifetime ${(life.mean * this.ctx.stride).toFixed(1)} frames`),
      h('div', null, `longest ${life.longest * this.ctx.stride} frames${life.censored ? ' · still formed at the end' : ''}`));
  }

  private drawTable(): void {
    clear(this.table);
    const head = h('div', {class: 'oa-life-row head'}, h('span'), h('span', null, 'Interaction'), h('span', null, 'Occupancy'),
      h('span', null, 'Events'), h('span', null, 'Mean lifetime'), h('span', null, 'Longest'), h('span', null, 'Open at end'));
    this.table.append(head);
    for (const item of this.items) {
      const id = item.feature.id;
      const on = this.checked!.includes(id);
      const box = h('input', {type: 'checkbox', checked: on, title: 'Show the curve', onclick: (e: Event) => e.stopPropagation(),
        onchange: () => {
          this.checked = box.checked ? [...this.checked!, id] : this.checked!.filter((c) => c !== id);
          this.render();
        }});
      const row = h('div', {class: `oa-life-row ${this.ctx.selected.has(id) ? 'selected' : ''}`, title: id},
        h('span', null, box, on ? h('span', {class: 'sw', style: {background: this.color(id)}}) : null),
        h('span', null, h('b', null, item.feature.label), h('small', null, item.feature.sublabel)),
        h('span', {style: {color: typeInfo(item.feature.type).color}}, pct(100 * this.ctx.share(item.feature), 0)),
        h('span', null, String(item.life.events)),
        h('span', null, `${(item.life.mean * this.ctx.stride).toFixed(1)} fr`),
        h('span', null, `${item.life.longest * this.ctx.stride} fr`),
        h('span', null, item.life.censored ? 'yes' : ''));
      row.addEventListener('mouseenter', () => { this.highlight(id); this.ctx.hoverFeatures([id]); });
      row.addEventListener('mouseleave', () => { this.highlight(null); this.ctx.hoverFeatures([]); });
      row.addEventListener('click', () => this.ctx.selectFeatures([id]));
      this.table.append(row);
    }
  }

  private highlight(id: string | null): void {
    this.highlighted = id;
    if (!id || this.checked!.includes(id)) this.drawChart();
  }

  private exportCsv(): void {
    downloadCsv([['interaction', 'label', 'type', 'occupancy_percent', 'events', 'mean_lifetime_frames', 'longest_frames',
      'open_at_end', 'survival_frames_probability'],
    ...this.items.map(({feature: f, life}) => [f.id, f.label, typeInfo(f.type).label, (100 * this.ctx.share(f)).toFixed(2),
      life.events, (life.mean * this.ctx.stride).toFixed(2), life.longest * this.ctx.stride, life.censored,
      survivalText(life, this.ctx.stride)])],
    `${this.ctx.summary.name}_lifetimes`);
  }
}
