import {TYPES, typeInfo} from '../../core/colors';
import {clear, h, hideTooltip, pct, s, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {FeatureView, ResultsContext} from '../context';

type Order = 'fraction' | 'sequence';

interface ResidueRow {
  key: string;
  chain: string;
  resnr: number;
  /** Per interaction type: summed share of frames and the interactions behind it. */
  parts: Map<string, {share: number; features: FeatureView[]}>;
  total: number;
}

const W = 900;
const ROW = 24;
const LABEL = 110;
const TOP = 22;

export function residueOf(f: FeatureView): {key: string; chain: string; resnr: number} {
  const r = f.residues[0];
  if (!r) return {key: f.partner, chain: '~', resnr: Number.MAX_SAFE_INTEGER};
  const chain = r.chain && r.chain !== 'nan' ? r.chain : '';
  return {key: `${r.resname}${r.resnr}${chain ? `.${chain}` : ''}`, chain, resnr: r.resnr};
}

/** Summed share of frames per residue and interaction type (Desmond's contacts histogram), so it can pass 1.0. */
export class ResidueFractions {
  readonly el: HTMLElement;
  private chart = h('div');
  private order: Order = 'fraction';
  private rows: ResidueRow[] = [];

  constructor(private ctx: ResultsContext, private features: () => FeatureView[]) {
    const seg = h('div', {class: 'oa-seg'});
    for (const [id, label] of [['fraction', 'By fraction'], ['sequence', 'By sequence']] as [Order, string][])
      seg.append(h('button', {class: id === this.order ? 'active' : '', onclick: () => {
        this.order = id;
        seg.querySelectorAll('button').forEach((b, i) => b.classList.toggle('active', i === (id === 'fraction' ? 0 : 1)));
        this.render();
      }}, label));
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'},
        h('span', {class: 'oa-small oa-muted'}, 'Share of the frames in range each residue holds each interaction type; click a bar to show it in 3D.'),
        h('span', {class: 'grow'}), seg,
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_residue_fractions`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.chart);
  }

  render(): void {
    const groups = new Map<string, ResidueRow>();
    for (const f of this.features()) {
      const share = this.ctx.share(f);
      if (!share) continue;
      const res = residueOf(f);
      let row = groups.get(res.key);
      if (!row) groups.set(res.key, row = {...res, parts: new Map(), total: 0});
      const part = row.parts.get(f.type) ?? {share: 0, features: []};
      part.share += share;
      part.features.push(f);
      row.parts.set(f.type, part);
      row.total += share;
    }
    this.rows = [...groups.values()].sort(this.order === 'fraction'
      ? (a, b) => b.total - a.total || a.resnr - b.resnr
      : (a, b) => a.chain.localeCompare(b.chain) || a.resnr - b.resnr);
    clear(this.chart);
    if (!this.rows.length) {
      this.chart.append(h('div', {class: 'oa-empty'}, 'No interactions match the filters.'));
      return;
    }
    const max = Math.max(1, ...this.rows.map((r) => r.total));
    const height = TOP + this.rows.length * ROW + 8;
    const xOf = (v: number) => LABEL + (v / max) * (W - LABEL - 60);
    const svg = s('svg', {class: 'oa-chart oa-fractions', viewBox: `0 0 ${W} ${height}`});
    for (let v = 0; v <= max + 1e-9; v += max > 1.5 ? 0.5 : 0.25) {
      svg.append(s('line', {class: v === 1 ? 'axis' : 'grid', x1: xOf(v), x2: xOf(v), y1: TOP - 4, y2: height - 6}),
        s('text', {x: xOf(v), y: 12, 'text-anchor': 'middle'}, v.toFixed(2).replace(/0$/, '')));
    }
    this.rows.forEach((row, i) => {
      const y = TOP + i * ROW;
      svg.append(s('text', {class: 'res', x: LABEL - 8, y: y + 15, 'text-anchor': 'end'}, row.key));
      let x = 0;
      for (const type of TYPES) {
        const part = row.parts.get(type.key);
        if (!part) continue;
        const rect = s('rect', {class: 'seg', x: xOf(x), y: y + 3, width: Math.max(1, xOf(x + part.share) - xOf(x) - 1),
          height: ROW - 7, rx: 3, fill: type.color});
        const ids = part.features.map((f) => f.id);
        rect.addEventListener('mouseenter', () => this.ctx.hoverFeatures(ids));
        rect.addEventListener('mousemove', (e) => showTooltip(e, h('div', null,
          h('b', null, `${row.key} · ${type.label}`), h('div', null, `${part.share.toFixed(2)} (summed over ${ids.length})`),
          ...part.features.map((f) => h('div', {class: 'oa-muted'}, `${f.sublabel}: ${pct(100 * this.ctx.share(f), 0)}`)))));
        rect.addEventListener('mouseleave', () => { this.ctx.hoverFeatures([]); hideTooltip(); });
        rect.addEventListener('click', () => this.ctx.selectFeatures(ids));
        svg.append(rect);
        x += part.share;
      }
      svg.append(s('text', {class: 'val', x: xOf(row.total) + 6, y: y + 15}, row.total.toFixed(2)));
    });
    this.chart.append(svg);
  }

  private exportCsv(): void {
    downloadCsv([['residue', 'interaction_type', 'fraction_of_frames', 'interactions'],
      ...this.rows.flatMap((row) => [...row.parts].map(([type, part]) =>
        [row.key, typeInfo(type).label, part.share.toFixed(4), part.features.map((f) => f.id).join(' ')]))],
    `${this.ctx.summary.name}_residue_fractions`);
  }
}
