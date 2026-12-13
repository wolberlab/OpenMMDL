import * as NGL from 'ngl';
import {api, FrameInteraction} from '../../core/api';
import {rgb, typeInfo} from '../../core/colors';
import {nextChange} from '../../compute/derive';
import {clear, h, icon, toast} from '../../core/dom';
import {download, safeName} from '../../core/export';
import {CloudLayer} from './clouds';
import {ResultsContext} from '../context';
import {CompareModes} from './compare';
import {MeasureTool} from './measure';
import {PharmacophoreLayer} from './pharmacophore';

type Rgb = [number, number, number];

function residueSele(residues: {resnr: number; chain: string}[]): string {
  const parts = residues.map((r) => (r.chain && r.chain !== 'nan' ? `${r.resnr}:${r.chain}` : `${r.resnr}`));
  return parts.length ? `(${[...new Set(parts)].join(' or ')}) and not hydrogen` : 'none';
}

const FRAME_CACHE = 64;
/** Translucent enough that the ligand and pharmacophore inside the pocket show through. */
const CARTOON_OPACITY = 0.6;
/** Frames fetched ahead of the playhead while playing. */
const PREFETCH = 6;
/** Consecutive frames fetched in one request once the streamed atoms are known. */
const BATCH = 16;

/** Docked NGL view of the analysed complex, following the results context. */
export class View3D {
  readonly el: HTMLElement;
  private stage: NGL.Stage | null = null;
  private comp: NGL.StructureComponent | null = null;
  private cartoonRep: NGL.RepresentationElement | null = null;
  private ligandRep: NGL.RepresentationElement | null = null;
  private ligandColors: Map<number, string> | null = null;
  private ligandScheme: string | null = null;
  private siteRep: NGL.RepresentationElement | null = null;
  private focusRep: NGL.RepresentationElement | null = null;
  private labelRep: NGL.RepresentationElement | null = null;
  private waterRep: NGL.RepresentationElement | null = null;
  private lineComp: NGL.Component | null = null;
  private extraComp: NGL.Component | null = null;
  private frameCache = new Map<number, Promise<Float32Array>>();
  private batches = new Map<number, Promise<Float32Array>>();
  /** Atoms whose coordinates are fetched per frame, and the topology coordinates the others keep. */
  private stream: {atoms: number[]; base: Float32Array} | null = null;
  private interactionCache = new Map<number, Promise<FrameInteraction[]>>();
  private pharmacophore: PharmacophoreLayer;
  private clouds: CloudLayer | null;
  private measure: MeasureTool;
  private compare: CompareModes;
  private wanted = -1;
  private shown = -1;
  private playing = false;
  private prefetching = false;
  private fps = 5;
  private disposers: (() => void)[] = [];
  private stageHost = h('div');
  private caption = h('div', {class: 'oa-3d-caption'});
  private message = h('div', {class: 'oa-3d-msg'});
  private slider = h('input', {type: 'range', min: 0, max: 0, step: 1, value: 0});
  private frameLabel = h('span', {class: 'frame'});
  private playBtn = h('button', {class: 'oa-btn oa-btn-sm oa-btn-icon', title: 'Play / pause'}, icon('play'));
  private showWaters = true;
  private showLines = true;
  private resizeObserver: ResizeObserver;
  private ligandSele: string;

  constructor(private ctx: ResultsContext) {
    this.ligandSele = ctx.summary.peptide ? `:${ctx.summary.peptide}` : `[${ctx.summary.ligand ?? 'UNK'}]`;
    const nFrames = ctx.summary.structure?.frames ?? 0;
    this.slider.max = String(Math.max(0, nFrames - 1));
    this.slider.addEventListener('input', () => ctx.setFrame(Number(this.slider.value)));
    this.playBtn.addEventListener('click', () => this.togglePlay());
    const speed = h('select', {class: 'oa-select', style: {width: 'auto', padding: '3px 6px'}, title: 'Playback speed',
      onchange: () => (this.fps = Number(speed.value))},
    ...[2, 5, 10, 20].map((fps) => h('option', {value: fps, selected: fps === this.fps}, `${fps} fps`)));
    const step = (delta: number) => () => ctx.setFrame(Math.min(Math.max(ctx.frame + delta, 0), nFrames - 1));
    this.pharmacophore = new PharmacophoreLayer(ctx, () => this.stage);
    this.clouds = ctx.summary.clouds ? new CloudLayer(ctx, () => this.stage) : null;
    this.measure = new MeasureTool(ctx);
    this.compare = new CompareModes(ctx, () => this.stage, this.ligandSele, residueSele);

    this.el = h('div', {class: 'oa-card oa-dock'},
      h('div', {class: 'oa-3d-toolbar'},
        h('span', {class: 'oa-3d-title'}, '3D view'), h('span', {class: 'grow'}),
        this.toggleButton('Waters', () => this.showWaters, (v) => { this.showWaters = v; this.waterRep?.setVisibility(v); this.drawInteractions(); }),
        this.toggleButton('Contacts', () => this.showLines, (v) => { this.showLines = v; this.drawInteractions(); }),
        this.pharmacophore.el,
        this.clouds?.el ?? null,
        this.compare.el, this.measure.el,
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Center on ligand', onclick: () => this.center()}, icon('reset'), 'Center'),
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Save the 3D view as a PNG image', onclick: () => this.snapshot()},
          icon('download'), 'PNG'),
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Save the structure of the shown frame (protein, ligand and bridging waters) as a PDB file',
          onclick: () => void this.savePdb()}, icon('download'), 'PDB')),
      h('div', {class: 'oa-3d-stage'}, this.stageHost, this.caption, this.compare.legend, this.message),
      nFrames > 1 ? h('div', {class: 'oa-3d-player'},
        h('button', {class: 'oa-btn oa-btn-sm oa-btn-icon', title: 'Previous frame', onclick: step(-1)}, icon('prev')),
        this.playBtn,
        h('button', {class: 'oa-btn oa-btn-sm oa-btn-icon', title: 'Next frame', onclick: step(1)}, icon('next')),
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Previous binding-mode change (Shift+←)', onclick: () => this.jumpMode(-1)}, '‹ mode'),
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Next binding-mode change (Shift+→)', onclick: () => this.jumpMode(1)}, 'mode ›'),
        this.slider, this.frameLabel, speed) : null);

    this.resizeObserver = new ResizeObserver(() => this.stage?.handleResize());
    this.resizeObserver.observe(this.stageHost);
    const onKey = (e: KeyboardEvent) => {
      const target = e.target as HTMLElement;
      if (e.ctrlKey || e.metaKey || e.altKey || target.closest('input, textarea, select, button, [contenteditable]')) return;
      if (e.key === ' ' && nFrames > 1) {
        e.preventDefault();
        this.togglePlay();
      } else if (e.key === 'ArrowRight' || e.key === 'ArrowLeft') {
        e.preventDefault();
        const dir = e.key === 'ArrowRight' ? 1 : -1;
        if (e.shiftKey) this.jumpMode(dir);
        else step(dir)();
      }
    };
    document.addEventListener('keydown', onKey);
    this.disposers.push(
      () => document.removeEventListener('keydown', onKey),
      () => this.pharmacophore.dispose(),
      () => this.clouds?.dispose(),
      () => this.measure.dispose(),
      () => this.compare.dispose(),
      ctx.on('frame', (f) => this.showFrame(f)),
      ctx.on('features', () => { this.updateResidues(true); this.drawInteractions(); }),
      ctx.on('modes', () => { this.updateResidues(false); this.drawInteractions(); }),
      ctx.on('hidden', () => { this.updateResidues(false); this.drawInteractions(); }),
      ctx.on('ligandColors', (colors) => { this.ligandColors = colors; this.colorLigand(); }),
      ctx.on('hoverFeatures', (ids) => this.drawInteractions(ids)),
    );
  }

  private toggleButton(label: string, get: () => boolean, set: (v: boolean) => void): HTMLElement {
    const btn = h('button', {class: 'oa-btn oa-btn-sm'}, label);
    const sync = () => btn.classList.toggle('oa-btn-primary', get());
    btn.addEventListener('click', () => { set(!get()); sync(); });
    sync();
    return btn;
  }

  /** Create the NGL stage once the element is in the document. */
  async mount(): Promise<void> {
    const structure = this.ctx.summary.structure;
    if (!structure) {
      this.message.textContent = 'No structure in this results folder (Visualization/interacting_waters.pdb or complex.pdb).';
      return;
    }
    this.message.append(h('div', null, h('div', {class: 'oa-spinner'}), 'Loading structure…'));
    this.stage = new NGL.Stage(this.stageHost, {backgroundColor: 'white', tooltip: true, fogNear: 45, fogFar: 85});
    try {
      const comp = await this.stage.loadFile(api.fileUrl(this.ctx.root, structure.pdb),
        {ext: 'pdb', name: structure.pdb, defaultRepresentation: false}) as NGL.StructureComponent;
      this.comp = comp;
      this.cartoonRep = comp.addRepresentation('cartoon', {sele: 'protein or nucleic', color: '#b4bdf5',
        opacity: CARTOON_OPACITY});
      this.ligandRep = comp.addRepresentation('licorice', {sele: `${this.ligandSele} and not hydrogen`, colorScheme: 'element',
        colorValue: '#f97316', multipleBond: 'symmetric', radiusSize: 0.22});
      this.colorLigand();
      this.siteRep = comp.addRepresentation('licorice', {sele: 'none', colorScheme: 'element',
        colorValue: '#cbd5e1', radiusSize: 0.12, opacity: 0.85});
      this.focusRep = comp.addRepresentation('licorice', {sele: 'none', colorScheme: 'element',
        colorValue: '#4f46e5', radiusSize: 0.2});
      this.labelRep = comp.addRepresentation('label', {sele: 'none', labelType: 'res', color: '#1e1b4b',
        showBackground: true, backgroundColor: '#ffffff', backgroundOpacity: 0.75, zOffset: 2, radiusSize: 1.1});
      this.waterRep = comp.addRepresentation('ball+stick', {sele: 'water and not hydrogen', color: '#38bdf8',
        radiusSize: 0.18, visible: this.showWaters});
      this.measure.attach(this.stage, comp);
      void this.setupStream(comp);
      this.message.remove();
      this.updateResidues(false);
      this.center(0);
      await this.showFrame(this.ctx.frame);
    } catch (e) {
      clear(this.message);
      this.message.textContent = `Could not load the structure: ${(e as Error).message}`;
    }
  }

  async snapshot(): Promise<void> {
    if (!this.stage) return;
    try {
      // The stage may have been created while its tab was hidden; size it to what is on screen now.
      this.stage.handleResize();
      const blob = await this.stage.makeImage({factor: 2, antialias: true, trim: false, transparent: false}) as Blob;
      download(blob, `${safeName(`${this.ctx.summary.name}_frame${this.ctx.frame}`)}.png`);
    } catch (e) {
      toast(`Could not save the image: ${(e as Error).message}`, 'error');
    }
  }

  /** The loaded structure with the coordinates of the frame on screen, as a PDB file. */
  async savePdb(): Promise<void> {
    if (!this.comp) return;
    const frame = this.shown >= 0 ? this.shown : this.ctx.frame;
    const structure = this.ctx.summary.structure!;
    if (structure.traj && this.stream) {
      try {
        // Streamed frames update only the drawn atoms; the file gets every atom of the frame.
        this.comp.structure.updatePosition(await api.coords(this.ctx.root, structure.pdb, structure.traj, frame));
        this.comp.updateRepresentations({position: true});
      } catch (e) {
        toast((e as Error).message, 'error');
        return;
      }
    }
    const source = structure.traj ? `${structure.pdb}, frame ${frame} of ${structure.traj}` : structure.pdb;
    const text = new NGL.PdbWriter(this.comp.structure, {renumberSerial: false,
      remarks: [`${this.ctx.summary.name}: ${source}`, 'Written by openmmdl analysis-gui']}).getData();
    const name = structure.traj ? `${this.ctx.summary.name}_frame${frame}` : this.ctx.summary.name;
    download(new Blob([text], {type: 'chemical/x-pdb'}), `${safeName(name)}.pdb`);
  }

  center(duration = 600): void {
    if (!this.comp) return;
    const site = this.siteSelection();
    this.comp.autoView(site === 'none' ? this.ligandSele : `${this.ligandSele} or ${site}`, duration);
  }

  private siteSelection(): string {
    const residues = [...this.ctx.visible()].flatMap((id) => this.ctx.byId.get(id)?.residues ?? []);
    return residueSele(residues);
  }

  private updateResidues(focus: boolean): void {
    if (!this.comp) return;
    const shown = (ids: Iterable<string>) => [...ids].filter((id) => !this.ctx.hidden.has(id))
      .flatMap((id) => this.ctx.byId.get(id)?.residues ?? []);
    this.siteRep?.setSelection(residueSele(shown(this.ctx.passing())));
    const selected = shown(this.ctx.selected);
    const focusSele = residueSele(selected);
    this.focusRep?.setSelection(focusSele);
    this.labelRep?.setSelection(selected.length ? `(${focusSele}) and .CA` : 'none');
    this.cartoonRep?.setParameters({opacity: selected.length ? 0.35 : CARTOON_OPACITY});
    if (focus && selected.length) this.comp.autoView(`${this.ligandSele} or ${focusSele}`, 600);
  }

  async showFrame(frame: number): Promise<void> {
    const structure = this.ctx.summary.structure;
    this.slider.value = String(frame);
    this.updateCaption(frame);
    if (!this.comp || !structure?.traj) return;
    this.wanted = frame;
    let coords: Float32Array;
    try {
      coords = await this.coords(frame);
    } catch (e) {
      toast((e as Error).message, 'error');
      return;
    }
    if (this.wanted !== frame) return;
    if (coords.length !== this.comp.structure.atomCount * 3) {
      this.caption.textContent = 'Trajectory and structure atom counts differ; showing the static structure.';
      return;
    }
    this.comp.structure.updatePosition(coords);
    this.comp.updateRepresentations({position: true});
    this.shown = frame;
    await this.drawInteractions();
  }

  private updateCaption(frame: number): void {
    const n = this.ctx.summary.structure?.frames ?? 0;
    this.frameLabel.textContent = `Frame ${frame} / ${Math.max(n - 1, 0)}`;
    const mode = this.ctx.modeAt(frame);
    const parts = [`Frame ${frame}`];
    if (mode) parts.push(`${mode.label} (${mode.percent.toFixed(1)}%)`);
    else if (this.ctx.position(frame) < 0) parts.push('not analysed');
    const total = this.ctx.selected.size;
    if (total) {
      const shown = [...this.ctx.selected].filter((id) => !this.ctx.hidden.has(id)).length;
      parts.push(shown === total ? `${total} interaction${total > 1 ? 's' : ''}` : `${shown} of ${total} interactions on`);
    }
    this.caption.textContent = parts.join(' · ');
  }

  /** Switch to fetching only the atoms the view draws, in batches of consecutive frames. Side chains
   * far from the ligand are drawn nowhere, so they can keep their topology coordinates. */
  private async setupStream(comp: NGL.StructureComponent): Promise<void> {
    const ref = this.ctx.trajectory;
    if (!ref) return;
    try {
      const atoms = await api.streamAtoms(ref);
      const base = new Float32Array(comp.structure.atomCount * 3);
      comp.structure.eachAtom((a) => base.set([a.x, a.y, a.z], 3 * a.index));
      this.stream = {atoms, base};
    } catch {
      // Whole frames keep working.
    }
  }

  private coords(frame: number): Promise<Float32Array> {
    const structure = this.ctx.summary.structure!;
    const full = () => api.coords(this.ctx.root, structure.pdb, structure.traj!, frame);
    const stream = this.stream;
    if (!stream) return cached(this.frameCache, frame, full);
    return cached(this.frameCache, frame, async () => {
      const first = Math.floor(frame / BATCH) * BATCH;
      const batch = await cached(this.batches, first, () => api.coordsBatch(this.ctx.trajectory!, first, BATCH));
      const offset = (frame - first) * stream.atoms.length * 3;
      if (offset + stream.atoms.length * 3 > batch.length) return full();
      const coords = stream.base.slice();
      stream.atoms.forEach((atom, k) => coords.set(batch.subarray(offset + 3 * k, offset + 3 * k + 3), 3 * atom));
      return coords;
    });
  }

  private frameRows(frame: number): Promise<FrameInteraction[]> {
    return cached(this.interactionCache, frame, () => api.frameInteractions(this.ctx.root, this.ctx.schemaDir, frame));
  }

  /** Everything the frame needs, so showing it does not wait on the server. */
  private preload(frame: number): Promise<unknown> {
    const rows = this.showLines && this.ctx.position(frame) >= 0 ? this.frameRows(frame) : null;
    return Promise.all([this.coords(frame), rows]);
  }

  /** Dashed contact lines of the shown frame, limited to selected (or hovered, or passing) features. */
  async drawInteractions(hovered: string[] = []): Promise<void> {
    if (!this.stage) return;
    const frame = this.shown >= 0 ? this.shown : this.ctx.frame;
    this.updateCaption(this.ctx.frame);
    let rows: FrameInteraction[] = [];
    if (this.showLines && this.ctx.position(frame) >= 0) {
      try {
        rows = await this.frameRows(frame);
      } catch {
        rows = [];
      }
    }
    const visible = hovered.length ? new Set(hovered) : this.ctx.visible();
    const shape = new NGL.Shape('contacts');
    let count = 0;
    for (const row of rows) {
      const id = row.features.find((f) => visible.has(f));
      if (!id) continue;
      const feature = this.ctx.byId.get(id);
      const type = typeInfo(feature?.type ?? '');
      const color = rgb(type.color, 1);
      const name = feature ? `${feature.label} · ${feature.sublabel}` : id;
      if (row.water && this.showWaters) {
        dashed(shape, row.ligand, row.water, color, name);
        dashed(shape, row.water, row.partner, color, name);
        shape.addSphere(row.water, [0.22, 0.74, 0.97], 0.35, 'bridging water');
      } else {
        dashed(shape, row.ligand, row.partner, color, name);
      }
      count++;
    }
    if (this.lineComp) this.stage.removeComponent(this.lineComp);
    this.lineComp = null;
    if (count) {
      this.lineComp = this.stage.addComponentFromObject(shape) as NGL.Component;
      this.lineComp.addRepresentation('buffer', {});
    }
  }

  /** One request at a time: concurrent ones slow the server down more than they gain. */
  private async prefetchAhead(from: number, n: number): Promise<void> {
    if (this.prefetching) return;
    this.prefetching = true;
    try {
      for (let i = 1; i <= PREFETCH && this.playing; i++) await this.preload((from + i) % n).catch(() => {});
    } finally {
      this.prefetching = false;
    }
  }

  /** Show the next (or previous) frame whose binding mode differs from the shown frame's, inside the range. */
  jumpMode(dir: 1 | -1): void {
    const {frames, range} = this.ctx;
    let p = this.ctx.position(this.ctx.frame);
    if (p < 0) p = Math.max(0, frames.findIndex((f) => f > this.ctx.frame) - (dir > 0 ? 1 : 0));
    if (p < range.start || p >= range.end) {
      this.ctx.setFrame(frames[p < range.start ? range.start : range.end - 1]);
      return;
    }
    const q = nextChange(this.ctx.modes.labels, p, dir, range.start, range.end);
    if (q >= 0) this.ctx.setFrame(frames[q]);
    else toast(dir > 0 ? 'No later binding-mode change in the frame range' : 'No earlier binding-mode change in the frame range');
  }

  /** Ligand atoms in the colours another panel asked for (keyed by structure atom index), else by element. */
  private colorLigand(): void {
    if (!this.ligandRep) return;
    if (this.ligandScheme) NGL.ColormakerRegistry.removeScheme(this.ligandScheme);
    this.ligandScheme = null;
    if (this.ligandColors) {
      const colors = new Map([...this.ligandColors].map(([i, c]) => [i, parseInt(c.slice(1), 16)]));
      this.ligandScheme = NGL.ColormakerRegistry.addScheme(function (this: unknown) {
        (this as {atomColor: (atom: {index: number}) => number}).atomColor = (atom) => colors.get(atom.index) ?? 0x94a3b8;
      });
    }
    this.ligandRep.setParameters({colorScheme: this.ligandScheme ?? 'element'});
  }

  togglePlay(): void {
    this.playing = !this.playing;
    clear(this.playBtn);
    this.playBtn.append(icon(this.playing ? 'pause' : 'play'));
    if (this.playing) void this.tick();
  }

  private async tick(): Promise<void> {
    if (!this.playing) return;
    const n = Math.max(this.ctx.summary.structure?.frames ?? 0, 1);
    const started = performance.now();
    const next = (this.ctx.frame + 1) % n;
    try {
      await this.preload(next);
    } catch {
      // showFrame reports the failure.
    }
    if (!this.playing) return;
    this.ctx.setFrame(next);
    void this.prefetchAhead(next, n);
    const wait = Math.max(0, 1000 / this.fps - (performance.now() - started));
    setTimeout(() => void this.tick(), wait);
  }

  /** Show an extra PDB (e.g. stable-water clusters) as spheres; null removes it. */
  async showExtra(path: string | null, color = '#ef4444'): Promise<void> {
    if (!this.stage) return;
    if (this.extraComp) this.stage.removeComponent(this.extraComp);
    this.extraComp = null;
    if (!path) return;
    const comp = await this.stage.loadFile(api.fileUrl(this.ctx.root, path), {ext: 'pdb', defaultRepresentation: false});
    if (!comp) return;
    this.extraComp = comp as NGL.Component;
    (comp as NGL.StructureComponent).addRepresentation('spacefill', {color, radiusScale: 0.45, opacity: 0.8});
    (comp as NGL.StructureComponent).autoView(800);
  }

  dispose(): void {
    this.playing = false;
    this.disposers.forEach((d) => d());
    this.resizeObserver.disconnect();
    this.stage?.dispose();
    this.stage = null;
  }
}

/** A request shared by every caller, kept for the last FRAME_CACHE frames; failures are not kept. */
function cached<T>(cache: Map<number, Promise<T>>, frame: number, load: () => Promise<T>): Promise<T> {
  let promise = cache.get(frame);
  if (!promise) {
    promise = load();
    promise.catch(() => cache.delete(frame));
    cache.set(frame, promise);
    if (cache.size > FRAME_CACHE) cache.delete(cache.keys().next().value!);
  }
  return promise;
}

function dashed(shape: NGL.Shape, a: Rgb, b: Rgb, color: Rgb, name: string): void {
  const length = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
  const dashes = Math.max(2, Math.round(length / 0.45));
  for (let i = 0; i < dashes; i += 2) {
    const t0 = i / dashes;
    const t1 = Math.min((i + 1) / dashes, 1);
    const p0: Rgb = [a[0] + (b[0] - a[0]) * t0, a[1] + (b[1] - a[1]) * t0, a[2] + (b[2] - a[2]) * t0];
    const p1: Rgb = [a[0] + (b[0] - a[0]) * t1, a[1] + (b[1] - a[1]) * t1, a[2] + (b[2] - a[2]) * t1];
    shape.addCylinder(p0, p1, color, 0.07, name);
  }
}
