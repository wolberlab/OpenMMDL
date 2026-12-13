import {h, s} from '../core/dom';
import {ResultsContext} from './context';

/** The frame range (a brush over the ligand RMSD) and the minimal occupancy every statistic uses. */
export class FilterBar {
  readonly el: HTMLElement;
  private window = h('div', {class: 'oa-brush-window'}, h('span', {class: 'grip start'}), h('span', {class: 'grip end'}));
  private before = h('div', {class: 'oa-brush-out'});
  private after = h('div', {class: 'oa-brush-out'});
  private label = h('span', {class: 'oa-filter-label'});
  private draft: {start: number; end: number} | null = null;
  private timer = 0;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    const n = ctx.nFrames;
    const track = h('div', {class: 'oa-brush', title: 'Drag to choose the frames every statistic uses; double-click for all frames'},
      this.sparkline(), this.before, this.after, this.window);
    this.wireBrush(track);

    const occupancyOut = h('output', null, '0%');
    const occupancy = h('input', {type: 'range', min: 0, max: 90, step: 5, value: 0, oninput: () => {
      occupancyOut.textContent = `${occupancy.value}%`;
      ctx.setMinOccupancy(Number(occupancy.value));
    }});
    this.el = h('div', {class: 'oa-filter-bar'},
      h('span', {class: 'oa-bar-label'}, 'Frames'), track, this.label,
      h('button', {class: 'oa-btn oa-btn-sm', type: 'button', onclick: () => ctx.setRange(0, n)}, 'All frames'),
      h('label', {class: 'oa-check oa-small', title: 'Show only the chosen frames on the x axis of the time charts (RMSD, contacts per frame)'},
        h('input', {type: 'checkbox', onchange: (e: Event) => ctx.setZoomCharts((e.target as HTMLInputElement).checked)}),
        'Zoom charts to frames'),
      h('span', {class: 'grow'}),
      h('label', {class: 'oa-range oa-filter-occ', title: 'Hide interactions present in fewer frames of the range in the interaction views'},
        h('span', {class: 'oa-bar-label'}, 'Occupancy ≥'), occupancy, occupancyOut));
    this.disposers.push(ctx.on('filter', () => this.show()));
    this.show();
  }

  /** Ligand RMSD over the analysed frames, scaled to the track. */
  private sparkline(): SVGSVGElement {
    const svg = s('svg', {class: 'oa-brush-spark', viewBox: '0 0 1000 100', preserveAspectRatio: 'none'});
    const rmsd = this.ctx.summary.rmsd;
    const series = rmsd?.series.find((sr) => sr.name.startsWith('resname ') || sr.name.startsWith('chainID ')) ?? rmsd?.series[0];
    if (!rmsd || !series) return svg;
    const byFrame = new Map(rmsd.frames.map((f, i) => [f, series.values[i]]));
    const values = this.ctx.frames.map((f) => byFrame.get(f) ?? null);
    const max = Math.max(1e-6, ...values.filter((v): v is number => v !== null));
    let d = '';
    values.forEach((v, i) => {
      if (v === null) return;
      d += `${d ? 'L' : 'M'}${(((i + 0.5) / values.length) * 1000).toFixed(1)},${(96 - (v / max) * 88).toFixed(1)}`;
    });
    svg.append(s('path', {d, fill: 'none', stroke: '#64748b', 'stroke-width': 1.4, 'vector-effect': 'non-scaling-stroke'}));
    return svg;
  }

  private wireBrush(track: HTMLElement): void {
    const n = this.ctx.nFrames;
    const at = (e: PointerEvent) => {
      const rect = track.getBoundingClientRect();
      return Math.min(n, Math.max(0, Math.round(((e.clientX - rect.left) / rect.width) * n)));
    };
    // Dragging a handle or the empty track moves one end against a fixed one; dragging inside shifts the window.
    let mode: 'resize' | 'move' | null = null;
    let fixed = 0;
    let anchor = 0;
    let origin = {start: 0, end: n};
    track.addEventListener('pointerdown', (e) => {
      const p = at(e);
      const {start, end} = this.ctx.range;
      const slack = Math.max(1, Math.round((8 / track.clientWidth) * n));
      mode = 'resize';
      if (Math.abs(p - start) <= slack) fixed = end;
      else if (Math.abs(p - end) <= slack) fixed = start;
      else if (p > start && p < end && end - start < n) mode = 'move';
      else fixed = p;
      anchor = p;
      origin = {start, end};
      track.setPointerCapture(e.pointerId);
      e.preventDefault();
    });
    track.addEventListener('pointermove', (e) => {
      if (!mode) return;
      const p = at(e);
      if (mode === 'move') {
        const shift = Math.max(-origin.start, Math.min(n - origin.end, p - anchor));
        this.draft = {start: origin.start + shift, end: origin.end + shift};
      } else {
        const start = Math.min(p, fixed);
        this.draft = {start, end: Math.max(p, fixed, start + 2)};
      }
      this.show();
      clearTimeout(this.timer);
      this.timer = window.setTimeout(() => this.commit(), 150);
    });
    const end = () => {
      if (!mode) return;
      mode = null;
      clearTimeout(this.timer);
      this.commit();
    };
    track.addEventListener('pointerup', end);
    track.addEventListener('pointercancel', end);
    track.addEventListener('dblclick', () => this.ctx.setRange(0, n));
  }

  private commit(): void {
    if (!this.draft) return;
    const {start, end} = this.draft;
    this.draft = null;
    this.ctx.setRange(start, end);
    this.show();
  }

  private show(): void {
    const n = this.ctx.nFrames;
    const {start, end} = this.draft ?? this.ctx.range;
    this.before.style.left = '0';
    this.before.style.width = `${(start / n) * 100}%`;
    this.after.style.left = `${(end / n) * 100}%`;
    this.after.style.right = '0';
    this.window.style.left = `${(start / n) * 100}%`;
    this.window.style.width = `${((end - start) / n) * 100}%`;
    const frames = this.ctx.frames;
    this.label.textContent = start === 0 && end === n ? `all ${n}` : `${frames[start]}–${frames[end - 1]} · ${end - start} of ${n}`;
  }

  dispose(): void {
    clearTimeout(this.timer);
    this.disposers.forEach((d) => d());
  }
}
