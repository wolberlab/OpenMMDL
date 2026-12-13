import * as NGL from 'ngl';
import {api} from '../../core/api';
import {BindingMode} from '../../compute/derive';
import {clear, h, menuButton, pct, toast} from '../../core/dom';
import {ModePair, ResultsContext} from '../context';

/** Colour of the overlaid binding mode; the shown one keeps the orange ligand of the 3D view. */
export const OVERLAY = '#7c3aed';
export const SHOWN = '#f97316';

type Selection = (residues: {resnr: number; chain: string}[]) => string;

/** Compare: two binding modes at their representative frames at once. The view shows mode A's frame
 * with its interactions as usual; mode B's ligand and interacting residues are overlaid in violet,
 * fitted on the protein backbone of the shown frame so both line up even if the protein moved.
 * The pair is shared with the comparison in the Binding modes tab. */
export class CompareModes {
  readonly el: HTMLElement;
  readonly legend = h('div', {class: 'oa-compare-legend'});
  private button: HTMLButtonElement;
  private pop = h('div', {class: 'oa-menu-pop oa-compare-pop'});
  private ghost: NGL.StructureComponent | null = null;
  private ghostMode = -1;
  private request = 0;
  private timer = 0;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext, private stage: () => NGL.Stage | null, private ligandSele: string,
    private residueSele: Selection) {
    this.button = h('button', {class: 'oa-btn oa-btn-sm', title: 'Overlay the representative frames of two binding modes',
      disabled: !ctx.trajectory}, 'Compare');
    const menu = menuButton(this.button, this.pop, () => this.renderMenu());
    this.el = menu.el;
    this.legend.style.display = 'none';
    this.disposers.push(menu.dispose,
      ctx.on('compare', (pair) => (pair ? void this.start(pair) : this.stop())),
      ctx.on('frame', () => {
        if (!ctx.compare) return;
        clearTimeout(this.timer);
        this.timer = window.setTimeout(() => void this.overlay(), 150);
      }));
  }

  private renderMenu(): void {
    const modes = this.ctx.modes.modes;
    const pair = this.ctx.compare;
    const select = (current: BindingMode | undefined) => h('select', {class: 'oa-select'}, ...modes.map((m) =>
      h('option', {value: m.index, selected: m.index === current?.index}, `${m.label} · ${pct(m.percent, 0)}`)));
    const first = select(pair?.a ?? modes[0]);
    const second = select(pair?.b ?? modes[1]);
    const pick = (el: HTMLSelectElement) => modes.find((m) => m.index === Number(el.value));
    clear(this.pop);
    this.pop.append(h('div', {class: 'head'}, 'Compare binding modes'),
      h('label', {class: 'oa-compare-row'}, h('span', {class: 'sw', style: {background: SHOWN}}), 'Shown', first),
      h('label', {class: 'oa-compare-row'}, h('span', {class: 'sw', style: {background: OVERLAY}}), 'Overlaid', second),
      h('div', {class: 'oa-pharm-note'}, 'Each binding mode at its representative frame; the overlaid one is fitted on the protein ' +
        'backbone of the shown frame. Binding modes lists what differs.'),
      h('div', {style: {display: 'flex', gap: '6px', flexWrap: 'wrap'}},
        h('button', {class: 'oa-btn oa-btn-sm oa-btn-primary', type: 'button', onclick: () => {
          const a = pick(first);
          const b = pick(second);
          if (!a || !b || a.index === b.index) toast('Choose two different binding modes');
          else this.ctx.setCompare({a, b});
        }}, pair ? 'Update' : 'Show'),
        pair ? h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => this.ctx.setCompare(null)}, 'Stop') : null,
        this.ctx.openTab ? h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => this.ctx.openTab?.('modes')},
          'Differences') : null));
  }

  private async start(pair: ModePair): Promise<void> {
    this.button.classList.add('oa-btn-primary');
    this.ctx.selectMode(pair.a);
    this.ctx.setFrame(this.ctx.frames[pair.a.representative]);
    await this.overlay();
    if (this.pop.style.display !== 'none') this.renderMenu();
  }

  /** Mode B's representative frame, fitted onto the frame on screen. */
  private async overlay(): Promise<void> {
    const stage = this.stage();
    const ref = this.ctx.trajectory;
    const b = this.ctx.compare?.b;
    if (!stage || !ref || !b) return;
    const token = ++this.request;
    const shown = this.ctx.frame;
    const frame = this.ctx.frames[b.representative];
    let coords: Float32Array;
    try {
      if (!this.ghost) {
        this.ghost = await stage.loadFile(api.fileUrl(ref.root, ref.pdb), {ext: 'pdb', name: 'compared binding mode',
          defaultRepresentation: false}) as NGL.StructureComponent;
        this.ghostMode = -1;
      }
      coords = await api.coords(ref.root, ref.pdb, ref.traj, frame, shown);
    } catch (e) {
      toast(`Could not overlay ${b.label}: ${(e as Error).message}`, 'error');
      return;
    }
    if (token !== this.request || this.ctx.compare?.b !== b || !this.ghost) return;
    if (this.ghostMode !== b.index) this.drawGhost(this.ghost, b);
    this.ghost.structure.updatePosition(coords);
    this.ghost.updateRepresentations({position: true});
    const mode = this.ctx.modeAt(shown);
    this.legend.replaceChildren(
      h('div', null, h('span', {class: 'sw', style: {background: SHOWN}}), `Frame ${shown}${mode ? ` · ${mode.label}` : ''} (shown)`),
      h('div', null, h('span', {class: 'sw', style: {background: OVERLAY}}), `${b.label} · frame ${frame} (overlaid)`));
    this.legend.style.display = '';
  }

  private drawGhost(ghost: NGL.StructureComponent, mode: BindingMode): void {
    ghost.removeAllRepresentations();
    const residues = mode.features.flatMap((id) => this.ctx.byId.get(id)?.residues ?? []);
    ghost.addRepresentation('licorice', {sele: `${this.ligandSele} and not hydrogen`, color: OVERLAY, radiusSize: 0.22, opacity: 0.9});
    const site = this.residueSele(residues);
    if (site !== 'none') ghost.addRepresentation('licorice', {sele: site, color: OVERLAY, radiusSize: 0.12, opacity: 0.6});
    this.ghostMode = mode.index;
  }

  private stop(): void {
    this.request++;
    this.button.classList.remove('oa-btn-primary');
    if (this.ghost) this.stage()?.removeComponent(this.ghost);
    this.ghost = null;
    this.legend.style.display = 'none';
    if (this.pop.style.display !== 'none') this.renderMenu();
  }

  dispose(): void {
    clearTimeout(this.timer);
    this.disposers.forEach((d) => d());
  }
}
