import {Dynamics} from '../../core/api';
import {h, hideTooltip, pct, s, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {niceStep} from '../charts/time-axes';
import {FeatureView, ResultsContext} from '../context';
import {residueOf} from '../interactions/residue-fractions';

const W = 900;
const H = 240;
const M = {left: 48, right: 16, top: 22, bottom: 44};
const CONTACT = '#16a34a';

type Residue = Dynamics['residues'][number];

const keyOf = (r: Residue) => `${r.resname}${r.resnr}${r.chain ? `.${r.chain}` : ''}`;

/** Cα RMSF along the sequence, with the residues that contact the ligand in the frame range marked. */
export class ProteinRmsf {
  readonly el: HTMLElement;
  private chart = h('div');
  private residues: Residue[] = [];

  constructor(private ctx: ResultsContext) {
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Protein flexibility'),
          h('div', {class: 'oa-small oa-muted'}, 'Cα RMSF per residue over the frames in the range; green: residues that interact with the ligand. Click one to show it in 3D.')),
        h('span', {class: 'grow'}),
        svgExportButtons(() => this.chart.querySelector('svg'), () => `${ctx.summary.name}_protein_rmsf`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.chart);
  }

  render(data: Dynamics): void {
    this.residues = data.residues;
    if (!this.residues.length) {
      this.chart.replaceChildren(h('div', {class: 'oa-empty'}, 'No protein Cα atoms in the structure.'));
      return;
    }
    const contacts = new Map<string, {share: number; features: FeatureView[]}>();
    for (const f of this.ctx.features) {
      const share = this.ctx.share(f);
      if (!share) continue;
      const entry = contacts.get(residueOf(f).key) ?? {share: 0, features: []};
      entry.share = Math.max(entry.share, share);
      entry.features.push(f);
      contacts.set(residueOf(f).key, entry);
    }
    const n = this.residues.length;
    const yMax = Math.max(1, ...this.residues.map((r) => r.rmsf)) * 1.05;
    const xOf = (i: number) => M.left + (i / Math.max(n - 1, 1)) * (W - M.left - M.right);
    const yOf = (v: number) => H - M.bottom - (v / yMax) * (H - M.top - M.bottom);
    const svg = s('svg', {class: 'oa-chart', viewBox: `0 0 ${W} ${H}`});
    const yStep = niceStep(yMax, 4);
    for (let v = 0; v <= yMax; v += yStep)
      svg.append(s('line', {class: 'grid', x1: M.left, x2: W - M.right, y1: yOf(v), y2: yOf(v)}),
        s('text', {x: M.left - 6, y: yOf(v) + 4, 'text-anchor': 'end'}, v.toFixed(yStep < 1 ? 1 : 0)));
    const ticks = Math.min(10, n);
    for (let k = 0; k < ticks; k++) {
      const i = Math.round((k / Math.max(ticks - 1, 1)) * (n - 1));
      svg.append(s('text', {x: xOf(i), y: H - M.bottom + 26, 'text-anchor': 'middle'}, String(this.residues[i].resnr)));
    }
    svg.append(s('text', {x: (W + M.left) / 2, y: H - 2, 'text-anchor': 'middle'}, 'Residue'),
      s('text', {x: 12, y: (H - M.bottom) / 2, transform: `rotate(-90 12 ${(H - M.bottom) / 2})`, 'text-anchor': 'middle'}, 'Cα RMSF (Å)'));
    let d = '';
    this.residues.forEach((r, i) => {
      const chainStart = i === 0 || this.residues[i - 1].chain !== r.chain;
      if (chainStart && i > 0)
        svg.append(s('line', {class: 'ref', x1: xOf(i - 0.5), x2: xOf(i - 0.5), y1: M.top, y2: H - M.bottom}));
      if (chainStart && r.chain) svg.append(s('text', {x: xOf(i) + 4, y: M.top - 8}, `chain ${r.chain}`));
      d += `${chainStart ? 'M' : 'L'}${xOf(i).toFixed(1)},${yOf(r.rmsf).toFixed(1)}`;
    });
    svg.append(s('path', {d, fill: 'none', stroke: '#4f46e5', 'stroke-width': 1.4, 'stroke-linejoin': 'round'}));
    this.residues.forEach((r, i) => {
      if (!contacts.has(keyOf(r))) return;
      svg.append(s('rect', {x: xOf(i) - 1.5, y: H - M.bottom + 4, width: 3, height: 8, fill: CONTACT}),
        s('circle', {cx: xOf(i), cy: yOf(r.rmsf), r: 3, fill: CONTACT}));
    });
    const hover = s('line', {class: 'oa-hover-line', y1: M.top, y2: H - M.bottom, visibility: 'hidden'});
    const overlay = s('rect', {x: M.left, y: M.top, width: W - M.left - M.right, height: H - M.top - M.bottom,
      fill: 'transparent', style: 'cursor: crosshair'});
    const at = (e: MouseEvent) => {
      const rect = svg.getBoundingClientRect();
      const t = ((((e.clientX - rect.left) / rect.width) * W) - M.left) / (W - M.left - M.right);
      return Math.min(n - 1, Math.max(0, Math.round(t * (n - 1))));
    };
    overlay.addEventListener('mousemove', (e) => {
      const i = at(e);
      const r = this.residues[i];
      const contact = contacts.get(keyOf(r));
      hover.setAttribute('x1', String(xOf(i)));
      hover.setAttribute('x2', String(xOf(i)));
      hover.setAttribute('visibility', 'visible');
      showTooltip(e, h('div', null, h('b', null, keyOf(r)), ` · ${r.rmsf.toFixed(2)} Å`,
        contact ? h('div', {style: {color: CONTACT}}, `Interacts with the ligand in ${pct(100 * contact.share, 0)} of the frames`) : null));
    });
    overlay.addEventListener('mouseleave', () => { hover.setAttribute('visibility', 'hidden'); hideTooltip(); });
    overlay.addEventListener('click', (e) => {
      const contact = contacts.get(keyOf(this.residues[at(e)]));
      if (contact) this.ctx.selectFeatures(contact.features.map((f) => f.id));
    });
    svg.append(hover, overlay);
    this.chart.replaceChildren(svg);
  }

  private exportCsv(): void {
    downloadCsv([['chain', 'residue', 'resname', 'ca_rmsf'], ...this.residues.map((r) => [r.chain, r.resnr, r.resname, r.rmsf])],
      `${this.ctx.summary.name}_protein_rmsf`);
  }
}
