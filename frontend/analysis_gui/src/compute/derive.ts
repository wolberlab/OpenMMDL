/** Binding modes and Markov transitions recomputed from df_all.csv presence data.
 * Rules follow openmmdl_analysis (BindingModeProcesser threshold, first-appearance labels,
 * MarkovChainAnalysis edge filter and node colouring). */

export function decodeRuns(runs: number[], n: number): Uint8Array {
  const flags = new Uint8Array(n);
  for (let i = 0; i < runs.length; i += 2) flags.fill(1, runs[i], runs[i] + runs[i + 1]);
  return flags;
}

export interface ModeInput {
  id: string;
  flags: Uint8Array;
  count: number;
}

export interface BindingMode {
  /** Order of first appearance, 0-based; the label is Binding_Mode_{index + 1}. */
  index: number;
  label: string;
  /** Rank by frame count, 0 = most frequent. */
  rank: number;
  features: string[];
  positions: number[];
  count: number;
  percent: number;
  first: number;
  /** Frame position whose full contact vector is closest to the mode's mean. */
  representative: number;
}

export interface ModeResult {
  passing: string[];
  /** Sorted by rank. */
  modes: BindingMode[];
  /** Mode index per frame position. */
  labels: Int32Array;
}

/** Same filter as the CLI: a feature counts when present in >= threshold% of the analysed frames. */
export function passingFeatures<T extends ModeInput>(features: T[], nFrames: number, thresholdPct: number): T[] {
  const limit = (thresholdPct / 100) * nFrames;
  return features.filter((f) => f.count >= limit);
}

export function deriveModes(features: ModeInput[], nFrames: number, thresholdPct: number): ModeResult {
  const passing = passingFeatures(features, nFrames, thresholdPct);
  const byKey = new Map<string, number>();
  const labels = new Int32Array(nFrames);
  const modes: BindingMode[] = [];
  for (let i = 0; i < nFrames; i++) {
    let key = '';
    for (const f of passing) key += f.flags[i] ? '1' : '0';
    let m = byKey.get(key);
    if (m === undefined) {
      m = modes.length;
      byKey.set(key, m);
      modes.push({
        index: m, label: `Binding_Mode_${m + 1}`, rank: 0,
        features: passing.filter((f) => f.flags[i]).map((f) => f.id),
        positions: [], count: 0, percent: 0, first: i, representative: i,
      });
    }
    labels[i] = m;
    modes[m].positions.push(i);
  }
  for (const mode of modes) {
    mode.count = mode.positions.length;
    mode.percent = (100 * mode.count) / nFrames;
    mode.representative = representative(mode.positions, features);
  }
  const ranked = [...modes].sort((a, b) => b.count - a.count || a.index - b.index);
  ranked.forEach((mode, rank) => (mode.rank = rank));
  return {passing: passing.map((f) => f.id), modes: ranked, labels};
}

/** Position minimising the L1 distance to the mean contact vector over all features. */
export function representative(positions: number[], features: ModeInput[]): number {
  if (positions.length <= 2) return positions[0];
  const mean = features.map((f) => {
    let sum = 0;
    for (const p of positions) sum += f.flags[p];
    return sum / positions.length;
  });
  let best = positions[0];
  let bestDist = Infinity;
  for (const p of positions) {
    let dist = 0;
    for (let j = 0; j < features.length; j++) dist += Math.abs(features[j].flags[p] - mean[j]);
    if (dist < bestDist - 1e-9) {
      bestDist = dist;
      best = p;
    }
  }
  return best;
}

export type ThirdColor = 'first' | 'second' | 'third' | 'even' | 'notTop10';

export interface MarkovNode {
  mode: number;
  occurrences: number;
  framesPct: number;
  selfCount: number;
  selfProbability: number;
  selfFramesPct: number;
  color: ThirdColor;
  top10: boolean;
  /** Has a kept self-loop. */
  selfLoop: boolean;
}

export interface MarkovEdge {
  from: number;
  to: number;
  count: number;
  /** Share of all frames, the quantity the min-transition threshold applies to. */
  framesPct: number;
  /** count / occurrences(from). */
  probability: number;
}

export interface MarkovResult {
  nodes: MarkovNode[];
  edges: MarkovEdge[];
  hiddenModes: number;
}

export function markov(labels: Int32Array, minTransitionPct: number): MarkovResult {
  const n = labels.length;
  const occurrences = new Map<number, number>();
  for (const label of labels) occurrences.set(label, (occurrences.get(label) ?? 0) + 1);

  const transitions = new Map<string, number>();
  const selfLoops = new Map<number, number>();
  for (let i = 0; i < n - 1; i++) {
    const a = labels[i];
    const b = labels[i + 1];
    if (a === b) selfLoops.set(a, (selfLoops.get(a) ?? 0) + 1);
    else transitions.set(`${a}>${b}`, (transitions.get(`${a}>${b}`) ?? 0) + 1);
  }

  const edgeMap = new Map<string, MarkovEdge>();
  const addEdge = (from: number, to: number) => {
    const key = `${from}>${to}`;
    if (edgeMap.has(key)) return;
    const count = transitions.get(key) ?? 0;
    edgeMap.set(key, {from, to, count, framesPct: (100 * count) / n,
      probability: (100 * count) / (occurrences.get(from) ?? 1)});
  };
  for (const [key, count] of transitions) {
    if ((100 * count) / n < minTransitionPct) continue;
    const [a, b] = key.split('>').map(Number);
    addEdge(a, b);
    addEdge(b, a);
  }
  const edges = [...edgeMap.values()].filter((e) => e.count > 0);

  const top10 = new Set(
    [...occurrences.entries()].sort((x, y) => y[1] - x[1] || x[0] - y[0]).slice(0, 10).map(([m]) => m));
  const part = Math.floor(n / 3);
  const end1 = part + (n % 3);
  const end2 = end1 + part;
  const thirds = new Map<number, [number, number, number]>();
  labels.forEach((label, i) => {
    const t = thirds.get(label) ?? [0, 0, 0];
    t[i < end1 ? 0 : i < end2 ? 1 : 2]++;
    thirds.set(label, t);
  });

  const inGraph = new Set<number>();
  for (const e of edges) {
    inGraph.add(e.from);
    inGraph.add(e.to);
  }
  const keptSelf = new Set<number>();
  for (const [mode, count] of selfLoops) {
    if ((100 * count) / n >= minTransitionPct) {
      keptSelf.add(mode);
      inGraph.add(mode);
    }
  }

  const nodes: MarkovNode[] = [...inGraph].map((mode) => {
    const occ = occurrences.get(mode) ?? 0;
    const selfCount = selfLoops.get(mode) ?? 0;
    const [p1, p2, p3] = (thirds.get(mode) ?? [0, 0, 0]).map((c) => c / Math.max(occ, 1));
    const color: ThirdColor = !top10.has(mode) ? 'notTop10' :
      p1 > 0.5 ? 'first' : p2 > 0.5 ? 'second' : p3 > 0.5 ? 'third' : 'even';
    return {
      mode, occurrences: occ, framesPct: (100 * occ) / n, selfCount,
      selfProbability: (100 * selfCount) / Math.max(occ, 1), selfFramesPct: (100 * selfCount) / n,
      color, top10: top10.has(mode), selfLoop: keptSelf.has(mode),
    };
  }).sort((a, b) => b.occurrences - a.occurrences);
  return {nodes, edges, hiddenModes: occurrences.size - nodes.length};
}

export interface WaterSlice {
  /** Water index, or null for the merged small waters. */
  water: number | null;
  frames: number;
}

/** Frames per bridging water, most frequent first. As in OpenMMDL's water-bridge pie charts,
 * waters under minPct of the bridged frames are merged into one slice. */
export function waterSlices(pairs: [number, number][], minPct = 7): WaterSlice[] {
  const counts = new Map<number, number>();
  for (const [, water] of pairs) counts.set(water, (counts.get(water) ?? 0) + 1);
  const limit = (minPct / 100) * pairs.length;
  const slices: WaterSlice[] = [];
  let small = 0;
  for (const [water, frames] of [...counts].sort((a, b) => b[1] - a[1] || a[0] - b[0])) {
    if (frames < limit) small += frames;
    else slices.push({water, frames});
  }
  if (small) slices.push({water: null, frames: small});
  return slices;
}

export interface Lifetimes {
  /** Times the interaction formed inside the range. */
  events: number;
  /** Of those, still formed at the end of the range (right-censored). */
  censored: number;
  /** Kaplan–Meier survival: [frames since formed, probability still formed]. */
  survival: [number, number][];
  /** Restricted mean lifetime (area under the survival curve), in frames. */
  mean: number;
  longest: number;
}

/** Each uninterrupted run of frames in [start, end) is one event; a run still going at the end is censored. */
export function lifetimes(flags: ArrayLike<number>, start = 0, end = flags.length): Lifetimes {
  const runs: {length: number; censored: boolean}[] = [];
  let open = -1;
  for (let i = start; i < end; i++) {
    if (flags[i] && open < 0) open = i;
    if (!flags[i] && open >= 0) {
      runs.push({length: i - open, censored: false});
      open = -1;
    }
  }
  if (open >= 0) runs.push({length: end - open, censored: true});
  const survival: [number, number][] = [[0, 1]];
  let s = 1;
  let mean = 0;
  let previous = 0;
  for (const length of [...new Set(runs.map((r) => r.length))].sort((a, b) => a - b)) {
    mean += s * (length - previous);
    previous = length;
    const atRisk = runs.filter((r) => r.length >= length).length;
    const ended = runs.filter((r) => r.length === length && !r.censored).length;
    if (ended) {
      s *= 1 - ended / atRisk;
      survival.push([length, s]);
    }
  }
  return {events: runs.length, censored: runs.filter((r) => r.censored).length, survival, mean: runs.length ? mean : 0,
    longest: Math.max(0, ...runs.map((r) => r.length))};
}

/** Tanimoto similarity of two frames' fingerprints (two empty fingerprints count as identical). */
export function tanimoto(features: {flags: ArrayLike<number>}[], a: number, b: number): number {
  let both = 0;
  let either = 0;
  for (const f of features) {
    const x = f.flags[a];
    const y = f.flags[b];
    if (x && y) both++;
    if (x || y) either++;
  }
  return either ? both / either : 1;
}

/** Next (dir 1) or previous (dir −1) position in [start, end) whose label differs from the one at from, else −1. */
export function nextChange(labels: ArrayLike<number>, from: number, dir: 1 | -1, start = 0, end = labels.length): number {
  for (let p = from + dir; p >= start && p < end; p += dir) if (labels[p] !== labels[from]) return p;
  return -1;
}

/** Per frame, the share of the reference frame's interactions present; null when it has none. */
export function contactRecall(features: {flags: ArrayLike<number>}[], reference: number, n: number): Float32Array | null {
  const native = features.filter((f) => f.flags[reference]);
  if (!native.length) return null;
  const recall = new Float32Array(n);
  for (let p = 0; p < n; p++) {
    let kept = 0;
    for (const f of native) kept += f.flags[p] ? 1 : 0;
    recall[p] = kept / native.length;
  }
  return recall;
}

/** Counts of values[start..end) in `bins` equal bins between lo and hi; values outside go to the end bins. */
export function histogram(values: ArrayLike<number>, lo: number, hi: number, bins: number, start = 0,
  end = values.length): number[] {
  const counts = new Array<number>(bins).fill(0);
  const width = (hi - lo) / bins || 1;
  for (let i = start; i < end; i++) counts[Math.min(bins - 1, Math.max(0, Math.floor((values[i] - lo) / width)))]++;
  return counts;
}

export interface WaterResidence {
  /** Distinct water molecules that bridge. */
  waters: number;
  /** Times the next analysed frame has another water at the bridge. */
  exchanges: number;
  /** Mean and longest uninterrupted stay of one water, in analysed frames. */
  meanStay: number;
  longest: number;
  longestWater: number | null;
}

/** Residence of the bridging waters of one water bridge between positions start and end: a stay is a
 * run of consecutive analysed frames with the same water. */
export function waterResidence(pairs: [number, number][], frames: number[], start = 0, end = frames.length): WaterResidence {
  const position = new Map(frames.map((f, i) => [f, i]));
  const water = new Map<number, number>();
  for (const [frame, w] of pairs) {
    const p = position.get(frame);
    if (p !== undefined && p >= start && p < end) water.set(p, w);
  }
  const stays: {water: number; length: number}[] = [];
  let exchanges = 0;
  for (let p = start; p < end; p++) {
    const w = water.get(p);
    if (w === undefined) continue;
    const previous = water.get(p - 1);
    if (p > start && previous === w) stays[stays.length - 1].length++;
    else {
      if (p > start && previous !== undefined) exchanges++;
      stays.push({water: w, length: 1});
    }
  }
  const longest = stays.reduce<{water: number; length: number} | null>((a, s) => (!a || s.length > a.length ? s : a), null);
  return {waters: new Set(water.values()).size, exchanges, meanStay: stays.length ? stays.reduce((a, s) => a + s.length, 0) / stays.length : 0,
    longest: longest?.length ?? 0, longestWater: longest?.water ?? null};
}

/** Smallest difference between two angles in degrees (0–180). */
export function angleGap(a: number, b: number): number {
  return Math.abs((((a - b) % 360) + 540) % 360 - 180);
}

/** Where a dihedral mostly is (the centre, in 15° steps, of the 60° window holding most frames, and
 * the share of frames in it) and how often it jumps by more than 60° between consecutive analysed
 * frames. Unlike fixed staggered wells this suits planar bonds too, whose minima are at 0° and 180°. */
export function torsionSummary(angles: ArrayLike<number>, positions: number[]): {peak: number; share: number; jumps: number} {
  let peak = 0;
  let most = -1;
  for (let centre = -180; centre < 180; centre += 15) {
    const near = positions.filter((p) => angleGap(angles[p], centre) <= 30).length;
    if (near > most) [peak, most] = [centre, near];
  }
  let jumps = 0;
  positions.forEach((p, k) => {
    const q = positions[k - 1];
    if (k > 0 && q === p - 1 && angleGap(angles[p], angles[q]) > 60) jumps++;
  });
  return {peak, share: Math.max(most, 0) / Math.max(positions.length, 1), jumps};
}
