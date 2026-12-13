import type {PharmFeature, PharmType, Vec3} from '../core/api';

export interface PharmTypeInfo {key: PharmType; label: string; color: string; tolerance: number}

/** LigandScout feature types, colours and the tolerances PharmacophoreGenerator writes. */
export const PHARM_TYPES: PharmTypeInfo[] = [
  {key: 'H', label: 'Hydrophobic', color: '#f2c200', tolerance: 1.5},
  {key: 'HBA', label: 'H-bond acceptor', color: '#e5484d', tolerance: 1.5},
  {key: 'HBD', label: 'H-bond donor', color: '#2fa84f', tolerance: 1.9499999},
  {key: 'AR', label: 'Aromatic', color: '#4f5bd5', tolerance: 0.9},
  {key: 'PI', label: 'Positive ionizable', color: '#2f80ed', tolerance: 1.5},
  {key: 'NI', label: 'Negative ionizable', color: '#d6336c', tolerance: 1.5},
];

export const PHARM_BY_KEY = new Map(PHARM_TYPES.map((t) => [t.key, t]));

export function sub(a: Vec3, b: Vec3): Vec3 {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}

export function unit(v: Vec3): Vec3 {
  const n = Math.hypot(v[0], v[1], v[2]) || 1;
  return [v[0] / n, v[1] / n, v[2] / n];
}

/** Two unit vectors spanning the plane perpendicular to n. */
export function planeAxes(n: Vec3): [Vec3, Vec3] {
  const a: Vec3 = Math.abs(n[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  const u = unit([n[1] * a[2] - n[2] * a[1], n[2] * a[0] - n[0] * a[2], n[0] * a[1] - n[1] * a[0]]);
  const v: Vec3 = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
  return [u, v];
}

/** Ends of the drawn vector: acceptors point from the protein to the ligand, donors the other way. */
export function vectorEnds(f: PharmFeature): [Vec3, Vec3] {
  return f.type === 'HBA' ? [f.partner!, f.ligand] : [f.ligand, f.partner!];
}

function escapeXml(text: string): string {
  return text.replace(/[<>&"']/g, (c) => ({'<': '&lt;', '>': '&gt;', '&': '&amp;', '"': '&quot;', '\'': '&apos;'}[c]!));
}

function xyz(tag: string, p: Vec3, tolerance?: number): string {
  const tol = tolerance === undefined ? '' : ` tolerance="${tolerance}"`;
  return `<${tag} x3="${p[0]}" y3="${p[1]}" z3="${p[2]}"${tol} />`;
}

/** LigandScout PML of the features, in the layout PharmacophoreGenerator writes. */
export function toPml(features: PharmFeature[], name: string): string {
  const complex = escapeXml(name);
  const body = features.map((f, i) => {
    const attrs = (extra = '') => `name="${f.type}" featureId="${escapeXml(f.id)}"${extra} optional="false" ` +
      `disabled="false" weight="1.0" coreCompound="${complex}" id="feature${i + 1}"`;
    if (f.type === 'HBA' || f.type === 'HBD') {
      const [origin, target] = vectorEnds(f);
      const vector = ` pointsToLigand="${f.type === 'HBA'}" hasSyntheticProjectedPoint="false"`;
      return `<vector ${attrs(vector)}>${xyz('origin', origin, 1.9499999)}${xyz('target', target, 1.5)}</vector>`;
    }
    if (f.type === 'AR') {
      const n = unit(sub(f.ligand, f.partner!));
      return `<plane ${attrs()}>${xyz('position', f.ligand, 0.9)}${xyz('normal', n, 0.43633232)}</plane>`;
    }
    return `<point ${attrs()}>${xyz('position', f.ligand, 1.5)}</point>`;
  }).join('');
  return '<?xml version=\'1.0\' encoding=\'UTF-8\'?>\n' +
    `<MolecularEnvironment version="0.0" id="OpenMMDL_Analysis_GUI" name="${complex}">` +
    `<pharmacophore name="${complex}" id="pharmacophore0" pharmacophoreType="LIGAND_SCOUT">${body}</pharmacophore>` +
    '</MolecularEnvironment>\n';
}

export interface DensityGrid {data: Float32Array; nx: number; ny: number; nz: number; origin: Vec3; spacing: number}

/** Gaussian-smoothed point density on a grid (x fastest), scaled so a point present in every
 * frame at one spot peaks at 1: the value reads as the share of frames. */
export function densityGrid(points: number[][], nFrames: number, spacing = 0.4, sigma = 0.6): DensityGrid | null {
  if (!points.length || nFrames <= 0) return null;
  const pad = 3 * sigma;
  const lo: Vec3 = [Infinity, Infinity, Infinity];
  const hi: Vec3 = [-Infinity, -Infinity, -Infinity];
  for (const p of points) {
    for (let a = 0; a < 3; a++) {
      lo[a] = Math.min(lo[a], p[a]);
      hi[a] = Math.max(hi[a], p[a]);
    }
  }
  const origin: Vec3 = [lo[0] - pad, lo[1] - pad, lo[2] - pad];
  const [nx, ny, nz] = [0, 1, 2].map((a) => Math.ceil((hi[a] - lo[a] + 2 * pad) / spacing) + 1);
  const data = new Float32Array(nx * ny * nz);
  const r = Math.ceil(pad / spacing);
  const inv = 1 / (2 * sigma * sigma);
  const weight = 1 / nFrames;
  for (const p of points) {
    const ci = Math.round((p[0] - origin[0]) / spacing);
    const cj = Math.round((p[1] - origin[1]) / spacing);
    const ck = Math.round((p[2] - origin[2]) / spacing);
    for (let k = Math.max(0, ck - r); k <= Math.min(nz - 1, ck + r); k++) {
      const dz = origin[2] + k * spacing - p[2];
      for (let j = Math.max(0, cj - r); j <= Math.min(ny - 1, cj + r); j++) {
        const dy = origin[1] + j * spacing - p[1];
        const row = nx * (j + ny * k);
        for (let i = Math.max(0, ci - r); i <= Math.min(nx - 1, ci + r); i++) {
          const dx = origin[0] + i * spacing - p[0];
          data[row + i] += weight * Math.exp(-(dx * dx + dy * dy + dz * dz) * inv);
        }
      }
    }
  }
  return {data, nx, ny, nz, origin, spacing};
}
