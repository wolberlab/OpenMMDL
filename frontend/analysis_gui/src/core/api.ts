export interface OptionField {
  dest: string;
  flag: string;
  default: unknown;
  help: string;
  required: boolean;
  choices: string[] | null;
  label: string;
  group: string;
  kind: 'file' | 'text' | 'bool' | 'int' | 'float' | 'choice';
  ext?: string[];
  min?: number;
  max?: number;
}

export interface OptionSchema {
  fields: OptionField[];
  groups: {id: string; label: string}[];
}

export interface CommandPreview {
  argv: string[];
  command: string;
  errors: Record<string, string>;
  warnings: string[];
}

export interface DirEntry {name: string; path: string; dir: boolean; size: number | null}
export interface DirListing {path: string; parent: string | null; entries: DirEntry[]; isResults: boolean}
export interface Place {label: string; path: string}

export interface TopologyInfo {
  supported: boolean;
  atoms?: number;
  waters?: number;
  ions?: number;
  ligands: {name: string; copies: number; heavyAtoms: number; chains: string[]}[];
  suggestedLigand?: string | null;
  chains: {id: string; residues: number; nucleic: boolean}[];
  sdfNearby?: string[];
}

export interface SimulationCandidate {label: string; topology: string; trajectory: string; ligands: string[]}

export interface RunSnapshot {
  id: string;
  status: 'running' | 'finished' | 'failed' | 'cancelled';
  returncode: number | null;
  command: string;
  outputDir: string;
  elapsed: number;
  /** Form values of the run (older servers do not send them). */
  values?: Record<string, unknown>;
  lines: string[];
  /** Seconds since the start at which each line arrived. */
  times?: number[];
  next: number;
  progress: string;
}

export interface FileEntry {
  path: string;
  size: number;
  ext: string;
  image?: boolean;
  inline?: boolean;
  width?: number;
  height?: number;
}

export interface StableWaterLevel {
  name: string;
  minFrames: number;
  clusters: number;
  representative: string | null;
  residues: string | null;
}

export interface Summary {
  root: string;
  name: string;
  run: {command: string; values: Record<string, unknown>; status?: string; started?: number; ended?: number | null} | null;
  ligand: string | null;
  peptide: string | null;
  threshold: number;
  minTransition: number;
  schemas: {id: string; dir: string}[];
  rmsd: {frames: number[]; series: {name: string; values: (number | null)[]}[]} | null;
  rmsdMatrix: string | null;
  structure: {pdb: string; traj: string | null; frames?: number} | null;
  clouds: string | null;
  interactingWaters: number[];
  stableWaters: {dir: string; eps: string; levels: StableWaterLevel[]; csv: string | null}[];
  log: {path: string; messages: {level: string; text: string}[]} | null;
  files: FileEntry[];
}

export interface Residue {resnr: number; resname: string; chain: string}

export interface Feature {
  id: string;
  type: string;
  partner: string;
  ligandAtoms: number[];
  group: string | null;
  residues: Residue[];
  count: number;
  runs: number[];
}

export interface TopMode {
  mode: string;
  firstFrame: number | null;
  frames: number[];
  representativeFrame: number | null;
  percent: number;
}

export interface SchemaData {
  frames: number[];
  features: Feature[];
  /** Per water-bridge interaction: [frame, water index] of every frame where it is present. */
  bridgingWaters: Record<string, [number, number][]>;
  topModes: TopMode[] | null;
  figures: {
    arranged: string | null;
    individual: Record<string, string>;
    markov: {threshold: number; path: string}[];
    ligandNumbering: string | null;
    modePdbs: Record<string, string>;
  };
}

export interface FrameInteraction {
  features: string[];
  ligand: [number, number, number];
  partner: [number, number, number];
  water: [number, number, number] | null;
}

export type Vec3 = [number, number, number];
export type PharmType = 'H' | 'HBA' | 'HBD' | 'AR' | 'PI' | 'NI';

export interface PharmFeature {
  id: string;
  type: PharmType;
  ligand: Vec3;
  /** Protein end of a vector (HBA, HBD) or plane normal (AR) feature. */
  partner: Vec3 | null;
  frames: number;
}

export interface Pharmacophore {frames: number; features: PharmFeature[]}

export interface MethodsInfo {
  versions: Record<string, string>;
  engine: string;
  cutoffs: {name: string; description: string; relation: '≤' | '≥'; value: number; unit: string}[];
}

export interface DynamicsRequest {
  root: string;
  pdb: string;
  traj: string;
  ligand: string | null;
  peptide: string | null;
  /** Every analysed frame; properties come back for all of them. */
  frames: number[];
  /** Frames the RMSF covers: a frame range or a binding mode's frames. */
  rmsfFrames: number[];
}

export type LigandProperty = 'sasa' | 'buried' | 'psa' | 'rgyr' | 'hbonds';

export interface Dynamics {
  frames: number[];
  properties: Record<LigandProperty, number[]>;
  /** Ligand centre per frame, fitted on the protein backbone, in the first analysed frame's coordinates. */
  path: Vec3[];
  /** Rotatable bonds as four heavy-atom serials, with the dihedral (degrees) in every frame. */
  torsions: {atoms: number[]; angles: number[]}[];
  /** Heavy ligand atoms: RMSF (Å) after fitting on the protein backbone and on the ligand itself. */
  ligand: {index: number; serial: number; name: string; element: string; protein: number; ligand: number}[];
  /** Cα RMSF (Å) after fitting on the protein backbone. */
  residues: {chain: string; resnr: number; resname: string; rmsf: number}[];
}

/** The structure files and ligand a trajectory request reads. */
export interface TrajectoryRef {
  root: string;
  pdb: string;
  traj: string;
  ligand: string | null;
  peptide: string | null;
}

export interface InteractionDistances {
  frames: number[];
  /** Per interaction: the ligand–protein distance (Å) in every frame and PLIP's cutoff, if PLIP ran. */
  distances: Record<string, {values: number[]; cutoff: number | null}>;
}

export interface LigandDepiction {
  svg: string;
  width: number;
  height: number;
  atoms: {serial: number; symbol: string; x: number; y: number}[];
}

async function request<T>(url: string, init?: RequestInit): Promise<T> {
  const response = await fetch(url, init);
  const text = await response.text();
  let body: unknown = null;
  try {
    body = text ? JSON.parse(text) : null;
  } catch {
    throw new Error(`${response.status} ${response.statusText}: ${text.slice(0, 200)}`);
  }
  if (!response.ok) {
    const error = new Error((body as {error?: string})?.error ?? `${response.status} ${response.statusText}`);
    (error as Error & {body?: unknown}).body = body;
    throw error;
  }
  return body as T;
}

function query(params: Record<string, string | number>): string {
  return Object.entries(params).map(([k, v]) => `${k}=${encodeURIComponent(String(v))}`).join('&');
}

const post = (body: unknown): RequestInit => ({
  method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body),
});

export interface UploadResult {path: string; size: number; outputDir: string}

export const api = {
  /** Stream a dropped file to <outputDir>/inputs on the server (a default folder when empty). */
  upload(file: File, outputDir: string, onProgress: (fraction: number) => void): Promise<UploadResult> {
    return new Promise((resolve, reject) => {
      const xhr = new XMLHttpRequest();
      xhr.open('POST', `/api/upload?${query({name: file.name, outputDir})}`);
      xhr.upload.onprogress = (e) => e.lengthComputable && onProgress(e.loaded / e.total);
      xhr.onload = () => {
        let body: {error?: string} & Partial<UploadResult> = {};
        try {
          body = JSON.parse(xhr.responseText);
        } catch {
          // Non-JSON error page.
        }
        if (xhr.status === 200) resolve(body as UploadResult);
        else reject(new Error(body.error ?? `Upload of ${file.name} failed (${xhr.status})`));
      };
      xhr.onerror = () => reject(new Error(`Upload of ${file.name} failed`));
      xhr.send(file);
    });
  },
  options: () => request<OptionSchema>('/api/options'),
  command: (values: Record<string, unknown>, outputDir: string) =>
    request<CommandPreview>('/api/command', post({values, outputDir})),
  places: () => request<Place[]>('/api/fs/places'),
  list: (path: string) => request<DirListing>(`/api/fs/list?${query({path})}`),
  inspectTopology: (path: string) => request<TopologyInfo>(`/api/inspect/topology?${query({path})}`),
  inspectSimulation: (path: string) => request<SimulationCandidate[]>(`/api/inspect/simulation?${query({path})}`),
  startRun: (values: Record<string, unknown>, outputDir: string, copyTopology: boolean) =>
    request<RunSnapshot>('/api/runs', post({values, outputDir, copyTopology})),
  run: (id: string, since: number) => request<RunSnapshot>(`/api/runs/${id}?since=${since}`),
  cancelRun: (id: string) => request<RunSnapshot>(`/api/runs/${id}/cancel`, {method: 'POST'}),
  summary: (root: string) => request<Summary>(`/api/results/summary?${query({root})}`),
  schema: (root: string, dir: string) => request<SchemaData>(`/api/results/schema?${query({root, dir})}`),
  frameInteractions: (root: string, dir: string, frame: number) =>
    request<FrameInteraction[]>(`/api/results/frame-interactions?${query({root, dir, frame})}`),
  pharmacophore: (root: string, dir: string, frames: number[] | null) =>
    request<Pharmacophore>('/api/results/pharmacophore', post({root, dir, frames})),
  methods: (root: string) => request<MethodsInfo>(`/api/results/methods?${query({root})}`),
  dynamics: (body: DynamicsRequest) => request<Dynamics>('/api/results/dynamics', post(body)),
  distances: (ref: TrajectoryRef, dir: string, features: string[], frames: number[]) =>
    request<InteractionDistances>('/api/results/distances', post({...ref, dir, features, frames})),
  /** Per atom set: distance (2 atoms, Å), angle (3) or dihedral (4, degrees) in every frame. */
  measure: (ref: TrajectoryRef, sets: number[][], frames: number[]) =>
    request<{frames: number[]; values: number[][]}>('/api/results/measure', post({...ref, sets, frames})),
  poseRmsd: (ref: TrajectoryRef, frameA: number, frameB: number) =>
    request<{pocket: number; shape: number}>('/api/results/pose-rmsd', post({...ref, frameA, frameB})),
  streamAtoms: (ref: TrajectoryRef) =>
    request<number[]>(`/api/results/stream-atoms?${query({root: ref.root, pdb: ref.pdb, traj: ref.traj,
      ligand: ref.ligand ?? '', peptide: ref.peptide ?? ''})}`),
  async coordsBatch(ref: TrajectoryRef, start: number, count: number): Promise<Float32Array> {
    const response = await fetch(`/api/results/coords-batch?${query({root: ref.root, pdb: ref.pdb, traj: ref.traj, start, count,
      ligand: ref.ligand ?? '', peptide: ref.peptide ?? ''})}`);
    if (!response.ok) throw new Error(`Could not load frames ${start}–${start + count - 1}`);
    return new Float32Array(await response.arrayBuffer());
  },
  ligand2d: (root: string, ligand: string) =>
    request<LigandDepiction>(`/api/results/ligand2d?${query({root, ligand})}`),
  async lignetwork(root: string, dir: string, ligand: string, features: string[]): Promise<string> {
    const response = await fetch('/api/results/lignetwork', post({root, dir, ligand, features}));
    const text = await response.text();
    if (!response.ok) {
      let message = text;
      try {
        message = JSON.parse(text).error ?? text;
      } catch {
        // Plain-text error body.
      }
      throw new Error(message);
    }
    return text;
  },
  /** One frame's coordinates; with fitTo, moved so its protein backbone fits onto that frame's. */
  async coords(root: string, pdb: string, traj: string, frame: number, fitTo?: number): Promise<Float32Array> {
    const response = await fetch(`/api/results/coords?${query({root, pdb, traj, frame, ...(fitTo === undefined ? {} : {fitTo})})}`);
    if (!response.ok) throw new Error(`Could not load frame ${frame}`);
    return new Float32Array(await response.arrayBuffer());
  },
  fileUrl: (root: string, path: string) => `/api/results/file?${query({root, path})}`,
  zipUrl: (root: string, path = '', figuresOnly = false) =>
    `/api/results/zip?${query({root, path, kind: figuresOnly ? 'figures' : 'all'})}`,
};
