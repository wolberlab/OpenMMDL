import {mix, typeInfo, typeRank} from '../../core/colors';
import {clear, h, hideTooltip, pct, s, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {FeatureView, ResultsContext} from '../context';
import {residueOf} from './residue-fractions';

const MAX_PARTNERS = 18;
const FONT = 'Inter, Segoe UI, Arial, sans-serif';

interface Superfeature {
  type: string;
  label: string;
  features: FeatureView[];
  /** Share of the range's frames in which the ligand feature interacts with any partner. */
  share: number;
  /** Per partner column: the share of frames and the interactions behind it. */
  cells: {share: number; ids: string[]}[];
}

function atomsLabel(atoms: number[]): string {
  if (!atoms.length) return 'ligand';
  return atoms.length > 3 ? `atoms ${atoms.slice(0, 3).join(', ')} +${atoms.length - 3}` : `atom${atoms.length > 1 ? 's' : ''} ${atoms.join(', ')}`;
}

const cellColor = (color: string, share: number) => mix('#ffffff', color, 0.15 + 0.85 * share);
const cellText = (share: number) => (share > 0.5 ? '#ffffff' : '#0f172a');

/** Dynophore-style table: ligand features (type on a set of ligand atoms) × protein partners, as share of frames. */
export class SuperfeaturesView {
  readonly el: HTMLElement;
  private table = h('div', {class: 'oa-super'});
  private rows: Superfeature[] = [];
  private partners: string[] = [];

  constructor(private ctx: ResultsContext, private features: () => FeatureView[]) {
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'},
        h('span', {class: 'oa-small oa-muted'},
          'Each row is a ligand feature (an interaction type on the same ligand atoms), as a dynophore superfeature; columns are its protein partners. The first column is how often the feature interacts with any partner.'),
        h('span', {class: 'grow'}),
        svgExportButtons(() => (this.rows.length ? this.svg() : null), () => `${ctx.summary.name}_superfeatures`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.table);
  }

  /** Share of frames in the range where any of the features is present. */
  private anyShare(features: FeatureView[]): number {
    const {start, end} = this.ctx.range;
    let present = 0;
    for (let p = start; p < end; p++) if (features.some((f) => f.flags[p])) present++;
    return present / Math.max(end - start, 1);
  }

  render(): void {
    const groups = new Map<string, FeatureView[]>();
    for (const f of this.features()) {
      const key = `${f.type}|${[...f.ligandAtoms].sort((a, b) => a - b).join(',')}`;
      groups.set(key, [...(groups.get(key) ?? []), f]);
    }
    const rows = [...groups.values()].map((features) => ({type: features[0].type, features, share: this.anyShare(features),
      label: `${typeInfo(features[0].type).label} · ${atomsLabel(features[0].ligandAtoms)}`}))
      .filter((row) => row.share > 0)
      .sort((a, b) => b.share - a.share || typeRank(a.type) - typeRank(b.type));
    const partnerShare = new Map<string, number>();
    for (const row of rows)
      for (const f of row.features) partnerShare.set(residueOf(f).key, (partnerShare.get(residueOf(f).key) ?? 0) + this.ctx.share(f));
    this.partners = [...partnerShare].sort((a, b) => b[1] - a[1]).slice(0, MAX_PARTNERS).map(([key]) => key);
    this.rows = rows.map((row) => ({...row, cells: this.partners.map((partner) => {
      const fs = row.features.filter((f) => residueOf(f).key === partner);
      return {share: fs.length ? this.anyShare(fs) : 0, ids: fs.map((f) => f.id)};
    })}));

    clear(this.table);
    if (!this.rows.length) {
      this.table.append(h('div', {class: 'oa-empty'}, 'No interactions match the filters.'));
      return;
    }
    this.table.style.gridTemplateColumns = `minmax(180px, 260px) 64px repeat(${this.partners.length}, minmax(44px, 1fr))`;
    this.table.append(h('div', {class: 'head'}, 'Ligand feature'), h('div', {class: 'head'}, 'Any'),
      ...this.partners.map((p) => h('div', {class: 'head partner'}, h('span', null, p))));
    for (const row of this.rows) {
      const color = typeInfo(row.type).color;
      const ids = row.features.map((f) => f.id);
      const head = h('div', {class: 'feature', title: ids.join('\n')}, h('span', {class: 'sw', style: {background: color}}), row.label);
      this.hoverable(head, ids);
      this.table.append(head, h('div', {class: 'any'}, pct(100 * row.share, 0)));
      row.cells.forEach(({share, ids: cellIds}, c) => {
        const cell = h('div', {class: `cell ${share ? 'on' : ''}`, style: share ? {background: cellColor(color, share), color: cellText(share)} : {}},
          share >= 0.05 ? String(Math.round(100 * share)) : '');
        if (cellIds.length) {
          this.hoverable(cell, cellIds);
          cell.addEventListener('mousemove', (e) => showTooltip(e, h('div', null, h('b', null, `${row.label} → ${this.partners[c]}`),
            h('div', null, `${pct(100 * share)} of the frames`), h('div', {class: 'oa-muted'}, 'Click to show it in 3D'))));
          cell.addEventListener('mouseleave', hideTooltip);
        }
        this.table.append(cell);
      });
    }
  }

  private hoverable(el: HTMLElement, ids: string[]): void {
    el.addEventListener('mouseenter', () => this.ctx.hoverFeatures(ids));
    el.addEventListener('mouseleave', () => this.ctx.hoverFeatures([]));
    el.addEventListener('click', () => this.ctx.selectFeatures(ids));
  }

  /** The table as a standalone SVG for the SVG and PNG downloads. */
  private svg(): SVGSVGElement {
    const [labelW, anyW, cellW, cellH, top] = [300, 56, 44, 24, 96];
    const width = labelW + anyW + this.partners.length * cellW + 12;
    const height = top + this.rows.length * (cellH + 2) + 12;
    const svg = s('svg', {viewBox: `0 0 ${width} ${height}`, 'font-family': FONT, 'font-size': 12});
    const head = {fill: '#64748b', 'font-weight': 700};
    svg.append(s('text', {x: 8, y: top - 8, ...head}, 'Ligand feature'),
      s('text', {x: labelW + anyW - 8, y: top - 8, 'text-anchor': 'end', ...head}, 'Any'),
      ...this.partners.map((partner, c) => {
        const x = labelW + anyW + c * cellW + cellW / 2 + 4;
        return s('text', {x, y: top - 8, transform: `rotate(-90 ${x} ${top - 8})`, ...head}, partner);
      }));
    this.rows.forEach((row, r) => {
      const y = top + r * (cellH + 2);
      const mid = y + cellH / 2 + 4;
      const color = typeInfo(row.type).color;
      svg.append(s('circle', {cx: 14, cy: y + cellH / 2, r: 5, fill: color}),
        s('text', {x: 26, y: mid, fill: '#0f172a', 'font-weight': 600}, row.label),
        s('text', {x: labelW + anyW - 8, y: mid, fill: '#0f172a', 'font-weight': 700, 'text-anchor': 'end'}, `${Math.round(100 * row.share)}%`));
      row.cells.forEach(({share}, c) => {
        const x = labelW + anyW + c * cellW;
        svg.append(s('rect', {x, y, width: cellW - 2, height: cellH, rx: 4, fill: share ? cellColor(color, share) : '#f1f5f9'}));
        if (share >= 0.05)
          svg.append(s('text', {x: x + (cellW - 2) / 2, y: mid, 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 700,
            fill: cellText(share)}, String(Math.round(100 * share))));
      });
    });
    return svg;
  }

  private exportCsv(): void {
    downloadCsv([['ligand_feature', 'type', 'ligand_atoms', 'any_partner_fraction', ...this.partners],
      ...this.rows.map((row) => [row.label, typeInfo(row.type).label, row.features[0].ligandAtoms.join(' '), row.share.toFixed(4),
        ...row.cells.map(({share}) => (share ? share.toFixed(4) : ''))])],
    `${this.ctx.summary.name}_superfeatures`);
  }
}
