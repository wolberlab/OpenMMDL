import * as NGL from 'ngl';
import {api, Pharmacophore, PharmFeature, PharmType, Vec3} from '../../core/api';
import {rgb} from '../../core/colors';
import {BindingMode} from '../../compute/derive';
import {clear, h, icon, menuButton, toast} from '../../core/dom';
import {download, safeName} from '../../core/export';
import {PHARM_BY_KEY, PHARM_TYPES, planeAxes, sub, toPml, unit, vectorEnds} from '../../compute/pharm';
import {ResultsContext} from '../context';

type Source = 'off' | 'run' | 'mode';

/** Halos are drawn at this share of the PML tolerance, so that neighbouring features stay apart. */
const HALO_SCALE = 0.75;

const SOURCES: [Source, string][] = [['off', 'Off'], ['run', 'Whole run'], ['mode', 'Binding mode']];

function towards(a: Vec3, b: Vec3, t: number): Vec3 {
  return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
}

function scale(v: Vec3, s: number): Vec3 {
  return [v[0] * s, v[1] * s, v[2] * s];
}

/** LigandScout-style pharmacophore of the whole run or of a binding mode, drawn in the 3D view:
 * tolerance spheres, H-bond vectors and aromatic rings, following the interaction toggles. */
export class PharmacophoreLayer {
  readonly el: HTMLElement;
  private source: Source = 'off';
  private types = new Set<PharmType>(PHARM_TYPES.map((t) => t.key));
  private cache = new Map<string, Promise<Pharmacophore>>();
  private comps: NGL.Component[] = [];
  private shown: PharmFeature[] = [];
  private shownName = '';
  private note = '';
  private drawnMode = -1;
  private hovered: string[] = [];
  private drawToken = 0;
  private button: HTMLButtonElement;
  private pop = h('div', {class: 'oa-menu-pop oa-pharm-pop'});
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext, private stage: () => NGL.Stage | null) {
    this.button = h('button', {class: 'oa-btn oa-btn-sm', title: 'Pharmacophore of the whole run or of a binding mode'},
      icon('pharm'), 'Pharmacophore');
    const menu = menuButton(this.button, this.pop, () => this.renderMenu());
    this.el = menu.el;
    const redraw = () => void this.draw();
    this.disposers.push(
      menu.dispose,
      ctx.on('modes', redraw),
      ctx.on('filter', redraw),
      ctx.on('mode', redraw),
      ctx.on('hidden', redraw),
      ctx.on('features', redraw),
      ctx.on('frame', () => {
        if (this.source === 'mode' && (this.mode()?.index ?? -1) !== this.drawnMode) void this.draw();
      }),
      ctx.on('hoverFeatures', (ids) => { this.hovered = ids; void this.draw(); }),
    );
  }

  setSource(source: Source): void {
    this.source = source;
    this.button.classList.toggle('oa-btn-primary', source !== 'off');
    void this.draw();
  }

  /** The binding mode shown in "Binding mode": the selected one, else the one of the shown frame. */
  private mode(): BindingMode | null {
    return this.ctx.selectedMode ?? this.ctx.modeAt(this.ctx.frame);
  }

  private load(mode: BindingMode | null): Promise<Pharmacophore> {
    const {start, end} = this.ctx.range;
    const key = `${start}-${end}:${mode ? `${this.ctx.threshold}:${mode.index}` : 'run'}`;
    let promise = this.cache.get(key);
    if (!promise) {
      const whole = start === 0 && end === this.ctx.nFrames;
      const frames = mode ? mode.positions.map((p) => this.ctx.frames[p]) : whole ? null : this.ctx.frames.slice(start, end);
      promise = api.pharmacophore(this.ctx.root, this.ctx.schemaDir, frames);
      promise.catch(() => this.cache.delete(key));
      this.cache.set(key, promise);
    }
    return promise;
  }

  /** Features of the current source that are above the threshold (or in the mode) and switched on. */
  private async features(): Promise<{features: PharmFeature[]; name: string; note: string}> {
    if (this.source === 'off') return {features: [], name: '', note: ''};
    const mode = this.source === 'mode' ? this.mode() : null;
    if (this.source === 'mode' && !mode) return {features: [], name: '', note: 'The shown frame belongs to no binding mode.'};
    const data = await this.load(mode);
    const wanted = mode ? new Set(mode.features) : this.ctx.passing();
    const features = data.features.filter((f) => wanted.has(f.id) && !this.ctx.hidden.has(f.id));
    const name = mode ? mode.label : `${this.ctx.summary.ligand ?? 'ligand'}_complex`;
    const note = mode ? `${mode.label}: mean positions over its ${data.frames} frame${data.frames === 1 ? '' : 's'}`
      : `Whole run: interactions in at least ${this.ctx.threshold}% of the frames`;
    return {features, name, note};
  }

  private async draw(): Promise<void> {
    const token = ++this.drawToken;
    this.drawnMode = this.source === 'mode' ? this.mode()?.index ?? -1 : -1;
    let result: Awaited<ReturnType<PharmacophoreLayer['features']>>;
    try {
      result = await this.features();
    } catch (e) {
      toast(`Could not compute the pharmacophore: ${(e as Error).message}`, 'error');
      return;
    }
    const stage = this.stage();
    if (token !== this.drawToken || !stage) return;
    this.comps.forEach((c) => stage.removeComponent(c));
    this.comps = [];
    this.shown = result.features;
    this.shownName = result.name;
    this.note = result.note;
    if (this.pop.style.display !== 'none') this.renderMenu();
    const features = result.features.filter((f) => this.types.has(f.type));
    if (!features.length) return;

    const emphasis = new Set(this.hovered.length ? this.hovered : this.source === 'run' ? this.ctx.selected : []);
    const core = new NGL.Shape('pharmacophore');
    const halo = new NGL.Shape('pharmacophore tolerance');
    const faint = new NGL.Shape('pharmacophore (dimmed)');
    const used = new Map<NGL.Shape, number>();
    for (const f of features) {
      const info = PHARM_BY_KEY.get(f.type)!;
      const color = rgb(info.color, 1);
      const dimmed = emphasis.size > 0 && !emphasis.has(f.id);
      const solid = dimmed ? faint : core;
      used.set(solid, (used.get(solid) ?? 0) + 1);
      if (!dimmed) used.set(halo, (used.get(halo) ?? 0) + 1);
      const feature = this.ctx.byId.get(f.id);
      const name = `${info.label} · ${feature?.label ?? f.id}`;
      if (f.type === 'AR') {
        const n = unit(sub(f.ligand, f.partner!));
        const [u, v] = planeAxes(n);
        solid.addTorus(f.ligand, color, 0.08, scale(u, 1.25), scale(v, 1.25), name);
        solid.addArrow(f.ligand, towards(f.ligand, f.partner!, 1.6 / Math.hypot(...sub(f.partner!, f.ligand))),
          color, 0.07, `${name} (ring normal)`);
        if (!dimmed) halo.addEllipsoid(f.ligand, color, 0.05, scale(u, info.tolerance + 0.35), scale(v, info.tolerance + 0.35), name);
      } else if (f.type === 'HBA' || f.type === 'HBD') {
        const [from, to] = vectorEnds(f);
        solid.addSphere(f.ligand, color, 0.38, name);
        solid.addArrow(towards(from, to, 0.12), towards(from, to, 0.9), color, 0.13, name);
        if (!dimmed) halo.addSphere(f.ligand, color, info.tolerance * HALO_SCALE, name);
      } else {
        solid.addSphere(f.ligand, color, 0.48, name);
        if (!dimmed) halo.addSphere(f.ligand, color, info.tolerance * HALO_SCALE, name);
      }
    }
    const add = (shape: NGL.Shape, params: Record<string, unknown>) => {
      if (!(used.get(shape) ?? 0)) return;
      const comp = stage.addComponentFromObject(shape) as NGL.Component;
      comp.addRepresentation('buffer', params);
      this.comps.push(comp);
    };
    add(core, {opacity: 0.95});
    add(halo, {opacity: 0.38, depthWrite: false});
    add(faint, {opacity: 0.18, depthWrite: false});
  }

  private renderMenu(): void {
    clear(this.pop);
    const seg = h('div', {class: 'oa-seg'},
      ...SOURCES.map(([id, label]) => h('button', {class: id === this.source ? 'active' : '',
        onclick: () => this.setSource(id)}, label)));
    this.pop.append(h('div', {class: 'head'}, 'Pharmacophore'), seg);
    if (this.source === 'off') {
      this.pop.append(h('div', {class: 'oa-pharm-note'},
        'LigandScout features from the mean interaction geometry: of the whole run, or of the selected binding mode ' +
        '(else the one of the shown frame).'));
      return;
    }
    if (this.note) this.pop.append(h('div', {class: 'oa-pharm-note'}, this.note));
    const counts = new Map<string, number>();
    for (const f of this.shown) counts.set(f.type, (counts.get(f.type) ?? 0) + 1);
    for (const t of PHARM_TYPES) {
      const box = h('input', {type: 'checkbox', checked: this.types.has(t.key), onchange: () => {
        if (box.checked) this.types.add(t.key);
        else this.types.delete(t.key);
        void this.draw();
      }});
      this.pop.append(h('label', {class: counts.get(t.key) ? '' : 'oa-faint'}, box,
        h('span', {class: 'sw', style: {background: t.color}}), t.label,
        h('span', {class: 'oa-muted'}, ` ${counts.get(t.key) ?? 0}`)));
    }
    this.pop.append(h('button', {class: 'oa-btn oa-btn-sm', disabled: !this.shown.length,
      title: 'Download the shown features as a LigandScout .pml file', onclick: () => this.downloadPml()},
    icon('download'), 'Download .pml'));
  }

  private downloadPml(): void {
    const features = this.shown.filter((f) => this.types.has(f.type));
    const blob = new Blob([toPml(features, this.shownName)], {type: 'application/xml'});
    download(blob, `${safeName(`${this.ctx.summary.name}_${this.shownName}`)}.pml`);
  }

  dispose(): void {
    this.disposers.forEach((d) => d());
  }
}
