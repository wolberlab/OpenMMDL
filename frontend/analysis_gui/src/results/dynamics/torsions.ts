import {Dynamics, LigandDepiction} from '../../core/api';
import {heat} from '../../core/colors';
import {torsionSummary} from '../../compute/derive';
import {h, hideTooltip, pct, s, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons} from '../../core/export';
import {ResultsContext} from '../context';
import {depiction, parseDepiction} from '../modes/ligand2d';

const SIZE = 170;
const INNER = 14;
const OUTER = 66;

interface Torsion {atoms: number[]; angles: Float64Array}

/** Every rotatable bond of the ligand as a dial: the dihedral of each chosen frame around the circle,
 * time running outwards from green to red, with the share of frames in each staggered well. */
export class TorsionDials {
  readonly el: HTMLElement;
  private picture = h('div', {class: 'oa-tors-pic'});
  private dials = h('div', {class: 'oa-tors-grid'});
  private torsions: Torsion[] = [];
  private positions: number[] = [];
  private drawing: LigandDepiction | null = null;
  private labels: SVGGElement[] = [];

  constructor(private ctx: ResultsContext) {
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Torsions'),
          h('div', {class: 'oa-small oa-muted'}, 'Each rotatable bond of the ligand: its dihedral in every chosen frame around the dial, ' +
            'time running outwards from green to red; where it mostly is, and how often it jumps by more than 60° between frames.')),
        h('span', {class: 'grow'}), exportButtons({CSV: () => this.exportCsv()})),
      h('div', {class: 'oa-tors'}, this.picture, this.dials));
    const ligand = ctx.summary.peptide ? null : ctx.summary.ligand;
    if (ligand) depiction(ctx.root, ligand).then((d) => { this.drawing = d; this.draw(); }).catch(() => {});
  }

  render(data: Dynamics): void {
    const position = new Map(data.frames.map((f, i) => [f, i]));
    this.torsions = data.torsions.map((t) => ({atoms: t.atoms,
      angles: Float64Array.from(this.ctx.frames, (f) => t.angles[position.get(f) ?? 0] ?? 0)}));
    this.draw();
  }

  setFrames(positions: number[]): void {
    this.positions = positions;
    this.draw();
  }

  private draw(): void {
    if (!this.torsions.length) {
      this.dials.replaceChildren(h('div', {class: 'oa-small oa-muted'}, this.ctx.summary.peptide
        ? 'Torsions are shown for small-molecule ligands.' : 'The ligand has no rotatable bonds.'));
      this.picture.replaceChildren();
      return;
    }
    this.drawPicture();
    this.dials.replaceChildren(...this.torsions.map((t, k) => this.dial(t, k)));
  }

  /** The ligand with each rotatable bond numbered at its midpoint. */
  private drawPicture(): void {
    this.labels = [];
    if (!this.drawing) return;
    const {svg, halos} = parseDepiction(this.drawing);
    const at = new Map(this.drawing.atoms.map((a) => [a.serial, a]));
    this.torsions.forEach((t, k) => {
      const b = at.get(t.atoms[1]);
      const c = at.get(t.atoms[2]);
      if (!b || !c) return;
      const label = s('g', {class: 'oa-tors-label'}, s('circle', {cx: (b.x + c.x) / 2, cy: (b.y + c.y) / 2, r: 10}),
        s('text', {x: (b.x + c.x) / 2, y: (b.y + c.y) / 2 + 4, 'text-anchor': 'middle'}, String(k + 1)));
      halos.append(label);
      this.labels[k] = label;
    });
    this.picture.replaceChildren(svg);
  }

  private dial(t: Torsion, k: number): HTMLElement {
    const c = SIZE / 2;
    const svg = s('svg', {class: 'oa-tors-dial', viewBox: `0 0 ${SIZE} ${SIZE}`});
    svg.append(s('circle', {cx: c, cy: c, r: OUTER + 4, class: 'ring'}), s('circle', {cx: c, cy: c, r: INNER, class: 'ring'}));
    for (const a of [0, 60, 120, 180, -120, -60]) {
      const rad = (a * Math.PI) / 180;
      svg.append(s('line', {class: 'spoke', x1: c + INNER * Math.sin(rad), y1: c - INNER * Math.cos(rad),
        x2: c + (OUTER + 4) * Math.sin(rad), y2: c - (OUTER + 4) * Math.cos(rad)}));
      if (a % 120 !== 0 || a === 0)
        svg.append(s('text', {x: c + (OUTER + 13) * Math.sin(rad), y: c - (OUTER + 13) * Math.cos(rad) + 3.5,
          'text-anchor': 'middle'}, `${a > 0 && a < 180 ? '+' : a < 0 ? '−' : ''}${Math.abs(a)}°`));
    }
    const n = this.positions.length;
    this.positions.forEach((p, i) => {
      const rad = (t.angles[p] * Math.PI) / 180;
      const r = INNER + (n > 1 ? i / (n - 1) : 0) * (OUTER - INNER);
      svg.append(s('circle', {cx: c + r * Math.sin(rad), cy: c - r * Math.cos(rad), r: 2.2, fill: heat(n > 1 ? i / (n - 1) : 0)}));
    });
    const {peak, share, jumps} = torsionSummary(t.angles, this.positions);
    const card = h('div', {class: 'oa-tors-card'},
      h('div', {class: 'oa-tors-title'}, h('b', null, `Torsion ${k + 1}`), h('span', null, t.atoms.join('–'))), svg,
      h('div', {class: 'oa-small'}, `Mostly near ${Math.abs(peak) === 180 ? '' : peak > 0 ? '+' : peak < 0 ? '−' : ''}${Math.abs(peak)}° (${pct(100 * share, 0)} within 30°)`),
      h('div', {class: 'oa-small oa-muted'}, `${jumps} jump${jumps === 1 ? '' : 's'} of more than 60° between consecutive frames`));
    card.addEventListener('mouseenter', () => this.labels[k]?.classList.add('on'));
    card.addEventListener('mouseleave', () => { this.labels[k]?.classList.remove('on'); hideTooltip(); });
    svg.addEventListener('mousemove', (e) => {
      const rect = svg.getBoundingClientRect();
      const x = ((e.clientX - rect.left) / rect.width) * SIZE - c;
      const y = ((e.clientY - rect.top) / rect.height) * SIZE - c;
      const i = Math.round(((Math.hypot(x, y) - INNER) / (OUTER - INNER)) * (n - 1));
      if (i < 0 || i >= n) return hideTooltip();
      const p = this.positions[i];
      showTooltip(e, h('div', null, h('b', null, `Frame ${this.ctx.frames[p]}`), ` · ${t.angles[p].toFixed(0)}°`));
    });
    return card;
  }

  private exportCsv(): void {
    downloadCsv([['frame', ...this.torsions.map((t) => `torsion_${t.atoms.join('-')}`)],
      ...this.ctx.frames.map((f, p) => [f, ...this.torsions.map((t) => t.angles[p])])], `${this.ctx.summary.name}_torsions`);
  }
}
