import {Feature, SchemaData, Summary, TrajectoryRef} from '../core/api';
import {typeInfo} from '../core/colors';
import {BindingMode, decodeRuns, deriveModes, markov, MarkovResult, ModeInput, ModeResult} from '../compute/derive';

export interface FeatureView extends Feature {
  flags: Uint8Array;
  label: string;
  sublabel: string;
}

/** Two atoms give a distance, three an angle, four a dihedral. */
export interface Measurement {id: number; atoms: number[]; label: string}

export interface ModePair {a: BindingMode; b: BindingMode}

type Events = {
  frame: number;
  features: Set<string>;
  hidden: Set<string>;
  mode: BindingMode | null;
  modes: ModeResult;
  markov: MarkovResult;
  hoverFeatures: string[];
  /** Colour per structure atom index for the 3D ligand, or null for element colours. */
  ligandColors: Map<number, string> | null;
  measurements: Measurement[];
  compare: ModePair | null;
  /** The frame range or the minimal occupancy changed. */
  filter: null;
  /** Frame under the mouse in any time chart, or null. */
  hoverFrame: number | null;
};

type Listener<T> = (value: T) => void;

function residueLabel(f: Feature): string {
  if (!f.residues.length) return f.partner;
  const names = f.residues.map((r) => `${r.resname}${r.resnr}${r.chain && r.chain !== 'nan' ? `.${r.chain}` : ''}`);
  return names.length > 3 ? `${names.slice(0, 3).join(', ')} +${names.length - 3}` : names.join(', ');
}

function atomLabel(f: Feature): string {
  if (!f.ligandAtoms.length) return f.partner === 'ligand' ? 'ligand' : '';
  const atoms = f.ligandAtoms.length > 3 ? `${f.ligandAtoms.slice(0, 3).join(',')}…` : f.ligandAtoms.join(',');
  return `atom${f.ligandAtoms.length > 1 ? 's' : ''} ${atoms}`;
}

/** Shared state of one opened results folder and schema. Panels read it and listen to changes. */
export class ResultsContext {
  readonly features: FeatureView[];
  readonly byId: Map<string, FeatureView>;
  readonly frames: number[];
  readonly nFrames: number;
  modes: ModeResult;
  markov: MarkovResult;
  threshold: number;
  minTransition: number;
  frame: number;
  selected = new Set<string>();
  /** Interactions switched off by the user; hidden in 2D, network and 3D. */
  hidden = new Set<string>();
  selectedMode: BindingMode | null = null;
  /** Analysed-frame positions every statistic is computed over: [start, end). */
  range: {start: number; end: number};
  /** Interactions present in fewer frames of the range (%) are hidden in the statistics views. */
  minOccupancy = 0;
  /** Time charts show only the frames of the range. */
  zoomCharts = false;
  /** Switches the results viewer to a tab, set by the viewer. */
  openTab: ((tab: string) => void) | null = null;
  /** Trajectory frames between consecutive analysed frames (the median step). */
  readonly stride: number;
  /** Atom pairs picked in 3D whose distance is followed over the trajectory. */
  measurements: Measurement[] = [];
  compare: ModePair | null = null;
  private measured = 0;
  private counts = new Map<string, number>();
  private listeners = new Map<keyof Events, Set<Listener<unknown>>>();

  constructor(readonly summary: Summary, readonly schemaId: string, readonly schemaDir: string,
    readonly data: SchemaData) {
    this.frames = data.frames;
    this.nFrames = data.frames.length;
    const byResidue = schemaId !== 'ligand';
    this.features = data.features.map((f) => {
      const type = typeInfo(f.type).label + (f.group ? ` · ${f.group}` : '');
      const label = byResidue ? residueLabel(f) : `Ligand ${atomLabel(f)}`;
      const sublabel = byResidue ? `${type} · ${atomLabel(f)}` : `${type} · ${residueLabel(f)}`;
      return {...f, flags: decodeRuns(f.runs, this.nFrames), label, sublabel};
    });
    this.byId = new Map(this.features.map((f) => [f.id, f]));
    this.threshold = summary.threshold;
    this.minTransition = summary.minTransition;
    this.range = {start: 0, end: this.nFrames};
    const steps = this.frames.slice(1).map((f, i) => f - this.frames[i]).sort((a, b) => a - b);
    this.stride = steps[Math.floor(steps.length / 2)] ?? 1;
    [this.modes, this.markov] = this.derive();
    this.frame = this.frames[0] ?? 0;
  }

  /** Modes and Markov chain over the range; positions stay whole-trajectory, frames outside get label -1. */
  private derive(): [ModeResult, MarkovResult] {
    const {start, end} = this.range;
    const sliced: ModeInput[] = this.features.map((f) => {
      const flags = f.flags.subarray(start, end);
      let count = 0;
      for (const flag of flags) count += flag;
      return {id: f.id, flags, count};
    });
    this.counts = new Map(sliced.map((f) => [f.id, f.count]));
    const local = deriveModes(sliced, end - start, this.threshold);
    for (const mode of local.modes) {
      mode.positions = mode.positions.map((p) => p + start);
      mode.first += start;
      mode.representative += start;
    }
    const labels = new Int32Array(this.nFrames).fill(-1);
    labels.set(local.labels, start);
    return [{...local, labels}, markov(local.labels, this.minTransition)];
  }

  get rangeLength(): number {
    return this.range.end - this.range.start;
  }

  /** Share of the range's frames in which the interaction is present (0–1). */
  share(f: FeatureView): number {
    return (this.counts.get(f.id) ?? 0) / Math.max(this.rangeLength, 1);
  }

  /** Whether an interaction passes the minimal occupancy. */
  shown(f: FeatureView): boolean {
    return 100 * this.share(f) >= this.minOccupancy - 1e-9;
  }

  setRange(start: number, end: number): void {
    start = Math.max(0, Math.min(start, this.nFrames - 2));
    end = Math.min(this.nFrames, Math.max(end, start + 2));
    if (start === this.range.start && end === this.range.end) return;
    this.range = {start, end};
    this.rederive();
    this.emit('filter', null);
  }

  setMinOccupancy(pct: number): void {
    this.minOccupancy = pct;
    this.emit('filter', null);
  }

  setZoomCharts(zoom: boolean): void {
    this.zoomCharts = zoom;
    this.emit('filter', null);
  }

  private rederive(): void {
    const previous = this.selectedMode;
    [this.modes, this.markov] = this.derive();
    // Mode numbers change with the derivation, so a compared pair no longer exists.
    if (this.compare) this.setCompare(null);
    this.emit('modes', this.modes);
    this.emit('markov', this.markov);
    if (previous) this.selectMode(this.modeAt(this.frames[previous.representative]), false);
  }

  /** The trajectory the 3D view plays, for requests that read it; null without one. */
  get trajectory(): TrajectoryRef | null {
    const structure = this.summary.structure;
    if (!structure?.traj) return null;
    return {root: this.root, pdb: structure.pdb, traj: structure.traj, ligand: this.summary.ligand, peptide: this.summary.peptide};
  }

  /** Two binding modes shown together (3D overlay, comparison in Binding modes), or null. */
  setCompare(pair: ModePair | null): void {
    this.compare = pair;
    this.emit('compare', pair);
  }

  addMeasurement(atoms: number[], label: string): void {
    this.measurements = [...this.measurements, {id: ++this.measured, atoms, label}];
    this.emit('measurements', this.measurements);
  }

  removeMeasurement(id: number): void {
    this.measurements = this.measurements.filter((m) => m.id !== id);
    this.emit('measurements', this.measurements);
  }

  get root(): string {
    return this.summary.root;
  }

  on<K extends keyof Events>(event: K, listener: Listener<Events[K]>): () => void {
    if (!this.listeners.has(event)) this.listeners.set(event, new Set());
    this.listeners.get(event)!.add(listener as Listener<unknown>);
    return () => this.listeners.get(event)?.delete(listener as Listener<unknown>);
  }

  private emit<K extends keyof Events>(event: K, value: Events[K]): void {
    this.listeners.get(event)?.forEach((listener) => listener(value));
  }

  /** Index of a trajectory frame in the analysed frame list, or -1. */
  position(frame: number): number {
    let lo = 0;
    let hi = this.frames.length - 1;
    while (lo <= hi) {
      const mid = (lo + hi) >> 1;
      if (this.frames[mid] === frame) return mid;
      if (this.frames[mid] < frame) lo = mid + 1;
      else hi = mid - 1;
    }
    return -1;
  }

  /** Binding mode of a trajectory frame, if it was analysed. */
  modeAt(frame: number): BindingMode | null {
    const p = this.position(frame);
    if (p < 0) return null;
    const index = this.modes.labels[p];
    return this.modes.modes.find((m) => m.index === index) ?? null;
  }

  setFrame(frame: number): void {
    if (frame === this.frame) return;
    this.frame = frame;
    this.emit('frame', frame);
  }

  selectFeatures(ids: string[], additive = false): void {
    if (!additive) this.selected.clear();
    for (const id of ids) {
      if (additive && this.selected.has(id)) this.selected.delete(id);
      else this.selected.add(id);
    }
    this.emit('features', this.selected);
  }

  hoverFrame(frame: number | null): void {
    this.emit('hoverFrame', frame);
  }

  colorLigand(colors: Map<number, string> | null): void {
    this.emit('ligandColors', colors);
  }

  hoverFeatures(ids: string[]): void {
    this.emit('hoverFeatures', ids);
  }

  /** Switch interactions off (or back on); with no explicit state, flips them as a group. */
  toggleHidden(ids: string[], hide?: boolean): void {
    const target = hide ?? !ids.every((id) => this.hidden.has(id));
    for (const id of ids) {
      if (target) this.hidden.add(id);
      else this.hidden.delete(id);
    }
    this.emit('hidden', this.hidden);
  }

  selectMode(mode: BindingMode | null, showFrame = true): void {
    this.selectedMode = mode;
    this.emit('mode', mode);
    if (mode) {
      this.selected = new Set(mode.features);
      this.emit('features', this.selected);
      if (showFrame) this.setFrame(this.frames[mode.representative]);
    }
  }

  setThreshold(threshold: number): void {
    this.threshold = threshold;
    this.rederive();
  }

  setMinTransition(value: number): void {
    this.minTransition = value;
    this.markov = markov(this.modes.labels.subarray(this.range.start, this.range.end), value);
    this.emit('markov', this.markov);
  }

  /** Features above the binding-mode threshold. */
  passing(): Set<string> {
    return new Set(this.modes.passing);
  }

  /** What the 3D view shows: the active selection, or else every passing interaction left on. */
  visible(): Set<string> {
    const base = this.selected.size ? this.selected : this.passing();
    return new Set([...base].filter((id) => !this.hidden.has(id)));
  }
}
