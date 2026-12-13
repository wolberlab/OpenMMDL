import {Dynamics, LigandDepiction} from '../../core/api';
import {heat} from '../../core/colors';
import {h, hideTooltip, s, showTooltip} from '../../core/dom';
import {downloadCsv, exportButtons, svgExportButtons} from '../../core/export';
import {ResultsContext} from '../context';
import {depiction, nearestAtom, parseDepiction} from '../modes/ligand2d';

type Fit = 'protein' | 'ligand';
type Atom = Dynamics['ligand'][number];

const FITS: [Fit, string, string][] = [
  ['protein', 'Fit on protein', 'Every frame is fitted on the protein backbone, as for the RMSD. The RMSF then includes the whole ' +
    'ligand shifting or turning in the pocket: how much each atom moves where the ligand binds.'],
  ['ligand', 'Fit on ligand', 'Every frame is fitted on the ligand itself (onto its mean structure). The motion of the ligand as a ' +
    'whole drops out and only its own flexibility is left: which parts bend or rotate.'],
];

/** RMSF of every heavy ligand atom over the frame range, on the 2D depiction and optionally in 3D. */
export class LigandRmsf {
  readonly el: HTMLElement;
  private picture = h('div', {class: 'oa-rmsf-pic'});
  private fit: Fit = 'protein';
  private color3d = false;
  private atoms: Atom[] = [];
  private drawing: LigandDepiction | null = null;

  constructor(private ctx: ResultsContext) {
    const seg = h('div', {class: 'oa-seg'}, ...FITS.map(([id, label, text]) => h('button', {class: id === this.fit ? 'active' : '',
      onclick: (e: MouseEvent) => {
        this.fit = id;
        seg.querySelectorAll('button').forEach((b) => b.classList.toggle('active', b === e.currentTarget));
        this.draw();
        this.paint3d();
      },
      onmousemove: (e: MouseEvent) => showTooltip(e, h('div', null, h('b', null, label), h('div', null, text))),
      onmouseleave: hideTooltip}, label)));
    const box = h('input', {type: 'checkbox', onchange: () => { this.color3d = box.checked; this.paint3d(); }});
    this.el = h('div', {class: 'oa-section'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Ligand flexibility'),
          h('div', {class: 'oa-small oa-muted'}, 'RMSF of every heavy atom over the frames in the range.')),
        h('span', {class: 'grow'}), seg,
        h('label', {class: 'oa-check oa-small'}, box, 'Colour the 3D ligand'),
        svgExportButtons(() => this.picture.querySelector('svg'), () => `${ctx.summary.name}_ligand_rmsf_${this.fit}_fit`),
        exportButtons({CSV: () => this.exportCsv()})),
      this.picture);
    const ligand = ctx.summary.peptide ? null : ctx.summary.ligand;
    if (ligand) depiction(ctx.root, ligand).then((d) => { this.drawing = d; this.draw(); }).catch(() => this.draw());
  }

  render(data: Dynamics): void {
    this.atoms = data.ligand;
    this.draw();
    this.paint3d();
  }

  /** Colour of an atom on one scale for both fits, from the lowest to the highest RMSF of either,
   * so switching between them shows the difference. */
  private colorer(): {lo: number; hi: number; color: (a: Atom) => string} {
    const values = this.atoms.flatMap((a) => [a.protein, a.ligand]);
    const lo = Math.min(...values);
    const hi = Math.max(lo + 0.1, ...values);
    return {lo, hi, color: (a) => heat((a[this.fit] - lo) / (hi - lo))};
  }

  private draw(): void {
    if (!this.atoms.length) return;
    const {lo, hi, color} = this.colorer();
    const legend = h('div', {class: 'oa-heat-legend oa-small'}, h('span', null, `${lo.toFixed(2)} Å`), h('span', {class: 'oa-heat-bar'}),
      h('span', null, `${hi.toFixed(2)} Å`));
    if (!this.drawing) {
      this.picture.replaceChildren(h('div', {class: 'oa-small oa-muted'},
        this.ctx.summary.peptide ? 'Peptide ligand: use “Colour the 3D ligand” to see the RMSF per atom.' : 'Drawing the ligand…'), legend);
      return;
    }
    const data = this.drawing;
    const {svg, halos} = parseDepiction(data);
    const bySerial = new Map(this.atoms.map((a) => [a.serial, a]));
    for (const atom of data.atoms) {
      const a = bySerial.get(atom.serial);
      if (a) halos.append(s('circle', {cx: atom.x, cy: atom.y, r: 14, fill: color(a), 'fill-opacity': 0.9}));
    }
    svg.addEventListener('mousemove', (e) => {
      const atom = nearestAtom(data, svg, e);
      const a = atom && bySerial.get(atom.serial);
      if (!a) return hideTooltip();
      showTooltip(e, h('div', null, h('b', null, `${a.element} · atom ${a.serial}`),
        h('div', null, `Fit on protein: ${a.protein.toFixed(2)} Å`), h('div', null, `Fit on ligand: ${a.ligand.toFixed(2)} Å`)));
    });
    svg.addEventListener('mouseleave', hideTooltip);
    this.picture.replaceChildren(svg, legend);
  }

  private paint3d(): void {
    const {color} = this.colorer();
    this.ctx.colorLigand(this.color3d && this.atoms.length ? new Map(this.atoms.map((a) => [a.index, color(a)])) : null);
  }

  private exportCsv(): void {
    downloadCsv([['serial', 'name', 'element', 'rmsf_fit_on_protein', 'rmsf_fit_on_ligand'],
      ...this.atoms.map((a) => [a.serial, a.name, a.element, a.protein, a.ligand])], `${this.ctx.summary.name}_ligand_rmsf`);
  }

  dispose(): void {
    if (this.color3d) this.ctx.colorLigand(null);
  }
}
