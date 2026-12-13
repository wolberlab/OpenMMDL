import {api, Dynamics} from '../../core/api';
import {BindingMode} from '../../compute/derive';
import {h, pct} from '../../core/dom';
import {ResultsContext} from '../context';
import {LigandRmsf} from './ligand-rmsf';
import {Measurements} from './measurements';
import {PocketExit} from './pocket-exit';
import {LigandProperties} from './properties';
import {ProteinRmsf} from './protein-rmsf';
import {TorsionDials} from './torsions';

type Source = 'range' | 'mode';

const FEW_FRAMES = 10;

/** How much the ligand and the protein move and how the ligand's surface and shape change, from one
 * server pass over the analysed frames; over the frame range or one binding mode's frames, and a new
 * choice only recomputes the RMSF. */
export class DynamicsPanel {
  readonly el: HTMLElement;
  private status = h('div', {class: 'oa-small oa-muted'});
  private scope = h('span', {class: 'oa-small oa-muted'});
  private seg: HTMLElement;
  private select = h('select', {class: 'oa-select'});
  private ligand: LigandRmsf;
  private protein: ProteinRmsf;
  private properties: LigandProperties;
  private torsions: TorsionDials;
  private pocket: PocketExit;
  private measurements: Measurements;
  private source: Source = 'range';
  private data: Dynamics | null = null;
  private loaded = '';
  private request = 0;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    this.ligand = new LigandRmsf(ctx);
    this.protein = new ProteinRmsf(ctx);
    this.properties = new LigandProperties(ctx, (mode) => this.choose(mode));
    this.torsions = new TorsionDials(ctx);
    this.pocket = new PocketExit(ctx);
    this.measurements = new Measurements(ctx);
    this.seg = h('div', {class: 'oa-seg'}, ...([['range', 'Frame range'], ['mode', 'Binding mode']] as [Source, string][])
      .map(([id, label]) => h('button', {dataset: {source: id}, onclick: () => this.choose(id === 'mode' ? this.mode() : null)}, label)));
    this.select.addEventListener('change', () => this.choose(this.ctx.modes.modes.find((m) => m.index === Number(this.select.value)) ?? null));
    this.el = h('div', null,
      h('div', {class: 'oa-panel-head'},
        h('div', null, h('h3', null, 'Dynamics'),
          h('div', {class: 'oa-small oa-muted'}, 'Every frame is fitted on the protein backbone of the first analysed frame. ' +
            'RMSF, means and distributions cover the frames chosen here; the time charts show every frame.'))),
      h('div', {class: 'oa-dyn-source'}, h('span', {class: 'oa-bar-label'}, 'Frames'), this.seg, this.select, this.scope),
      this.status, this.ligand.el, this.torsions.el, this.pocket.el, this.protein.el, this.properties.el, this.measurements.el);
    if (!ctx.summary.structure?.traj) {
      this.status.textContent = 'Needs the trajectory written by the analysis (Visualization/interacting_waters.dcd).';
      this.el.querySelectorAll('.oa-section, .oa-dyn-source').forEach((el) => el.remove());
      return;
    }
    this.disposers.push(
      ctx.on('filter', () => void this.load()),
      ctx.on('modes', () => void this.load()),
      ctx.on('mode', () => { if (this.source === 'mode') void this.load(); }),
      ctx.on('measurements', (list) => {
        if (list.length) setTimeout(() => this.measurements.el.scrollIntoView({block: 'start', behavior: 'smooth'}), 300);
      }),
    );
    void this.load();
  }

  /** The binding mode in use: the selected one, else the most frequent. */
  private mode(): BindingMode | null {
    return this.ctx.selectedMode ?? this.ctx.modes.modes[0] ?? null;
  }

  private choose(mode: BindingMode | null): void {
    this.source = mode ? 'mode' : 'range';
    if (mode && this.ctx.selectedMode?.index !== mode.index) this.ctx.selectMode(mode);
    void this.load();
  }

  private showSource(mode: BindingMode | null, frames: number): void {
    this.seg.querySelectorAll('button').forEach((b) => b.classList.toggle('active', b.dataset.source === this.source));
    this.select.replaceChildren(...this.ctx.modes.modes.map((m) =>
      h('option', {value: m.index, selected: m.index === mode?.index}, `${m.label} · ${pct(m.percent, 0)}`)));
    this.select.disabled = this.source !== 'mode';
    const {frames: all, range} = this.ctx;
    this.scope.textContent = (mode ? `${frames} frames of ${mode.label} in frames ${all[range.start]}–${all[range.end - 1]}`
      : `${frames} frames: ${all[range.start]}–${all[range.end - 1]}`) +
      (frames < FEW_FRAMES ? ' · few frames, so the RMSF is only rough' : '');
  }

  private async load(): Promise<void> {
    const {frames, range} = this.ctx;
    const mode = this.source === 'mode' ? this.mode() : null;
    const positions = mode ? mode.positions : Array.from({length: range.end - range.start}, (_, k) => range.start + k);
    const rmsfFrames = positions.map((p) => frames[p]);
    this.showSource(mode, rmsfFrames.length);
    this.properties.setFocus(mode ? {mode, positions} : null);
    this.torsions.setFrames(positions);
    this.pocket.draw();
    this.measurements.draw();
    const key = rmsfFrames.join(',');
    if (this.data && key === this.loaded) {
      this.protein.render(this.data);
      return;
    }
    const token = ++this.request;
    this.status.replaceChildren(h('span', {class: 'oa-spinner'}),
      this.data ? ' Updating the RMSF for these frames…' : ` Reading ${this.ctx.nFrames} analysed frames of the trajectory…`);
    let data: Dynamics;
    try {
      data = await api.dynamics({...this.ctx.trajectory!, frames, rmsfFrames});
    } catch (e) {
      if (token === this.request) this.status.replaceChildren(h('div', {class: 'oa-note error'}, (e as Error).message));
      return;
    }
    if (token !== this.request) return;
    const first = !this.data;
    this.data = data;
    this.loaded = key;
    this.status.replaceChildren();
    this.ligand.render(data);
    this.protein.render(data);
    if (first) {
      this.properties.render(data);
      this.torsions.render(data);
      this.pocket.render(data);
    }
  }

  dispose(): void {
    this.request++;
    this.ligand.dispose();
    this.properties.dispose();
    this.pocket.dispose();
    this.measurements.dispose();
    this.disposers.forEach((d) => d());
  }
}
