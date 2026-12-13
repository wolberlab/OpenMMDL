import * as NGL from 'ngl';
import {clear, h, menuButton, toast} from '../../core/dom';
import {ResultsContext} from '../context';

interface Picked {index: number; label: string}

/** What is measured, by the number of atoms picked. */
export const MEASURES: {atoms: number; label: string; unit: string}[] = [
  {atoms: 2, label: 'Distance', unit: 'Å'},
  {atoms: 3, label: 'Angle', unit: '°'},
  {atoms: 4, label: 'Dihedral', unit: '°'},
];

const ORDINALS = ['first', 'second', 'third', 'fourth'];
const COLOR = '#0891b2';

/** Measure: pick two, three or four atoms in 3D to follow their distance, angle or dihedral over the
 * trajectory (Dynamics tab); every measurement is drawn in the structure. */
export class MeasureTool {
  readonly el: HTMLElement;
  private button: HTMLButtonElement;
  private pop = h('div', {class: 'oa-menu-pop'});
  private need = 0;
  private picked: Picked[] = [];
  private markers: NGL.RepresentationElement[] = [];
  private shapes: NGL.RepresentationElement[] = [];
  private comp: NGL.StructureComponent | null = null;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    this.button = h('button', {class: 'oa-btn oa-btn-sm', title: 'Pick atoms to follow a distance, angle or dihedral over the trajectory (shown in Dynamics)',
      disabled: !ctx.trajectory}, 'Measure');
    const menu = menuButton(this.button, this.pop, () => this.renderMenu());
    this.el = menu.el;
    this.disposers.push(menu.dispose, ctx.on('measurements', () => this.drawMeasurements()));
  }

  attach(stage: NGL.Stage, comp: NGL.StructureComponent): void {
    this.comp = comp;
    stage.signals.clicked.add((picking?: NGL.PickingProxy) => this.pick(picking));
    this.drawMeasurements();
  }

  private renderMenu(): void {
    clear(this.pop);
    this.pop.append(h('div', {class: 'head'}, 'Measure'),
      ...MEASURES.map((m) => h('button', {class: `oa-btn oa-btn-sm ${this.need === m.atoms ? 'oa-btn-primary' : ''}`, type: 'button',
        onclick: () => this.start(m.atoms)}, `${m.label} (${m.atoms} atoms)`)),
      ...(this.need ? [h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => this.start(0)}, 'Stop measuring')] : []),
      h('div', {class: 'oa-pharm-note'}, 'Each measurement is followed over the trajectory in Dynamics › Measurements; add as many as you like.'));
  }

  private start(atoms: number): void {
    this.need = atoms;
    this.clearPicks();
    this.button.classList.toggle('oa-btn-primary', atoms > 0);
    this.pop.style.display = 'none';
    if (atoms) toast(`Click the ${ORDINALS[0]} of ${atoms} atoms`);
  }

  private pick(picking?: NGL.PickingProxy): void {
    // A click on a stick picks the bond; take the bond's atom nearest to the click.
    const atom = picking?.atom ?? picking?.closestBondAtom;
    if (!this.need || !atom || !this.comp) return;
    if (this.picked.some((p) => p.index === atom.index)) return;
    const chain = atom.chainname ? `.${atom.chainname}` : '';
    this.picked.push({index: atom.index, label: `${atom.resname}${atom.resno}${chain}:${atom.atomname} ${atom.serial}`});
    this.markers.push(this.comp.addRepresentation('spacefill', {sele: `@${atom.index}`, color: COLOR, radiusScale: 0.45}));
    if (this.picked.length < this.need) {
      toast(`${this.picked[this.picked.length - 1].label}: now click the ${ORDINALS[this.picked.length]} atom`);
      return;
    }
    const kind = MEASURES.find((m) => m.atoms === this.need)!;
    this.ctx.addMeasurement(this.picked.map((p) => p.index), `${kind.label}: ${this.picked.map((p) => p.label).join(' – ')}`);
    this.clearPicks();
    this.ctx.openTab?.('dynamics');
  }

  private clearPicks(): void {
    if (this.comp) this.markers.forEach((m) => this.comp!.removeRepresentation(m));
    this.markers = [];
    this.picked = [];
  }

  private drawMeasurements(): void {
    if (!this.comp) return;
    this.shapes.forEach((s) => this.comp!.removeRepresentation(s));
    this.shapes = [];
    const of = (n: number) => this.ctx.measurements.filter((m) => m.atoms.length === n).map((m) => m.atoms);
    const style = {color: COLOR, labelColor: '#0e7490', labelSize: 1.4};
    if (of(2).length) this.shapes.push(this.comp.addRepresentation('distance', {atomPair: of(2), labelUnit: 'angstrom', ...style}));
    if (of(3).length) this.shapes.push(this.comp.addRepresentation('angle', {atomTriple: of(3), ...style}));
    if (of(4).length) this.shapes.push(this.comp.addRepresentation('dihedral', {atomQuad: of(4), ...style}));
  }

  dispose(): void {
    this.disposers.forEach((d) => d());
  }
}
