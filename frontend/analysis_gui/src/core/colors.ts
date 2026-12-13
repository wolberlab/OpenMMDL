import type {BindingMode} from '../compute/derive';

/** Interaction types as named by OpenMMDL's barcode grouping, with display colours.
 * Hues follow OpenMMDL's 2D binding-mode figures; UI shades are darkened for contrast on white. */
export interface InteractionType {key: string; label: string; color: string; halo: string}

export const TYPES: InteractionType[] = [
  {key: 'hydrophobic', label: 'Hydrophobic', color: '#c9a400', halo: 'rgb(255,255,0)'},
  {key: 'acceptor', label: 'H-bond acceptor', color: '#e0626b', halo: 'rgb(255,153,153)'},
  {key: 'donor', label: 'H-bond donor', color: '#3f6fe8', halo: 'rgb(77,128,255)'},
  {key: 'waterbridge', label: 'Water bridge', color: '#00a6b5', halo: 'rgb(0,255,230)'},
  {key: 'pistacking', label: 'π-stacking', color: '#2537c8', halo: 'rgb(0,0,255)'},
  {key: 'pication', label: 'π-cation', color: '#5b49c9', halo: 'rgb(0,0,255)'},
  {key: 'saltbridge_ni', label: 'Salt bridge (NI)', color: '#e08600', halo: 'rgb(255,153,0)'},
  {key: 'saltbridge_pi', label: 'Salt bridge (PI)', color: '#1f9e8f', halo: 'rgb(77,230,204)'},
  {key: 'halogen', label: 'Halogen bond', color: '#d02fb4', halo: 'rgb(255,0,230)'},
  {key: 'metal', label: 'Metal complex', color: '#b86b00', halo: 'rgb(255,153,0)'},
];

const BY_KEY = new Map(TYPES.map((t) => [t.key, t]));

export function typeInfo(key: string): InteractionType {
  return BY_KEY.get(key) ?? {key, label: key, color: '#64748b', halo: 'rgb(148,163,184)'};
}

const RANK = new Map(TYPES.map((t, i) => [t.key, i]));

export function typeRank(key: string): number {
  return RANK.get(key) ?? 99;
}

/** Red, green and blue of a #rrggbb colour, scaled to 0–max. */
export function rgb(hex: string, max = 255): [number, number, number] {
  const n = parseInt(hex.slice(1), 16);
  return [(n >> 16) & 255, (n >> 8) & 255, n & 255].map((c) => (c * max) / 255) as [number, number, number];
}

const HEAT = ['#22c55e', '#facc15', '#f97316', '#dc2626'];

/** Scale for magnitudes such as RMSF: green (0) through yellow and orange to red (1). */
export function heat(t: number): string {
  const v = Math.min(1, Math.max(0, t)) * (HEAT.length - 1);
  const i = Math.min(Math.floor(v), HEAT.length - 2);
  return mix(HEAT[i], HEAT[i + 1], v - i);
}

/** The colour a share t of the way from hex to target. */
export function mix(hex: string, target: string, t: number): string {
  const a = rgb(hex);
  const b = rgb(target);
  return `#${a.map((v, i) => Math.round(v + (b[i] - v) * t).toString(16).padStart(2, '0')).join('')}`;
}

/** Node colours of OpenMMDL's Markov chain figures. */
export const MARKOV_COLORS = {
  notTop10: {color: '#87ceeb', label: 'Not among the 10 most frequent modes'},
  first: {color: '#22a447', label: 'Mostly in the first third of the frames'},
  second: {color: '#f59e0b', label: 'Mostly in the second third'},
  third: {color: '#e5484d', label: 'Mostly in the last third'},
  even: {color: '#facc15', label: 'Spread over the whole trajectory'},
};

/** Qualitative palette for binding-mode identity (ethogram strip, mode markers). */
export const MODE_PALETTE = [
  '#4f46e5', '#0ea5e9', '#10b981', '#f59e0b', '#ef4444', '#8b5cf6', '#14b8a6', '#f97316',
  '#ec4899', '#84cc16',
];
export const MODE_OTHER = '#cbd5e1';

/** Colour of a binding mode by rank: the 10 most frequent get the palette, the rest grey. */
export function modeColor(mode: BindingMode | undefined): string {
  return mode && mode.rank < MODE_PALETTE.length ? MODE_PALETTE[mode.rank] : MODE_OTHER;
}
