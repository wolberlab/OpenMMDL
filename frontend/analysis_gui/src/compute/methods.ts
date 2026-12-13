import type {MethodsInfo} from '../core/api';

export interface MethodsInput {
  info: MethodsInfo;
  ligand: string | null;
  peptide: string | null;
  /** Analysed frames used: first and last trajectory frame, how many, and of how many analysed. */
  firstFrame: number;
  lastFrame: number;
  frames: number;
  analysedFrames: number;
  stride: number;
  threshold: number;
  minTransition: number;
  minOccupancy: number;
  partners: string;
  modes: number;
}

const ENGINES: Record<string, string> = {plip: 'PLIP', prolif: 'ProLIF'};

function version(info: MethodsInfo, name: string): string {
  const v = info.versions[name];
  return v ? ` ${v}` : '';
}

/** A methods paragraph describing how the shown results were obtained. */
export function methodsText(m: MethodsInput): string {
  const engine = ENGINES[m.info.engine] ?? m.info.engine;
  const subject = m.peptide ? `the peptide (chain ${m.peptide})` : `the ligand${m.ligand ? ` (${m.ligand})` : ''}`;
  const frames = m.frames === m.analysedFrames
    ? `all ${m.frames} analysed frames (frames ${m.firstFrame}–${m.lastFrame}${m.stride > 1 ? `, every ${m.stride}th frame` : ''})`
    : `${m.frames} of ${m.analysedFrames} analysed frames (frames ${m.firstFrame}–${m.lastFrame}${m.stride > 1 ? `, every ${m.stride}th frame` : ''})`;
  const parts = [
    `Protein–${m.peptide ? 'peptide' : 'ligand'} interactions of ${subject} were analysed with OpenMMDL Analysis${version(m.info, 'openmmdl')} ` +
    `using ${engine}${version(m.info, m.info.engine)} for interaction detection and MDAnalysis${version(m.info, 'MDAnalysis')} ` +
    `for trajectory handling, on ${frames}.`,
  ];
  if (m.info.cutoffs.length) {
    const list = m.info.cutoffs.map((c) => `${c.description} ${c.relation} ${c.value}${c.unit === '°' ? '°' : ` ${c.unit}`}`);
    parts.push(`${engine} default geometric criteria were used (${list.join('; ')}).`);
  } else {
    parts.push(`${engine} default interaction definitions were used.`);
  }
  parts.push(`Interactions were assigned by ${m.partners}. Binding modes were defined as groups of frames sharing the same set of ` +
    `interactions present in at least ${m.threshold}% of the frames, giving ${m.modes} binding modes; transitions between binding ` +
    `modes were drawn when they accounted for at least ${m.minTransition}% of the frames.`);
  if (m.minOccupancy > 0) parts.push(`Interactions present in fewer than ${m.minOccupancy}% of the frames are not shown.`);
  return parts.join(' ');
}
