import {MODE_OTHER, modeColor, rgb} from '../../core/colors';
import {tanimoto} from '../../compute/derive';
import {h, hideTooltip, showTooltip} from '../../core/dom';
import {canvasToPng, download, exportButtons, safeName} from '../../core/export';
import {ResultsContext} from '../context';

/** Most frames drawn per side; longer ranges are sampled evenly. */
const MAX_SIDE = 240;
const LOW = [248, 250, 252];
const HIGH = [55, 48, 163];

/** Frame × frame Tanimoto similarity of the interaction fingerprints, with mode colours along both axes. */
export class SimilarityMap {
  readonly el: HTMLElement;
  private matrix = h('canvas', {class: 'oa-sim-matrix'});
  private top = h('canvas', {class: 'oa-sim-top'});
  private left = h('canvas', {class: 'oa-sim-left'});
  private cursorX = h('div', {class: 'oa-sim-cursor x'});
  private cursorY = h('div', {class: 'oa-sim-cursor y'});
  private note = h('div', {class: 'oa-small oa-muted'});
  private positions: number[] = [];
  private values = new Float32Array(0);
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    const plot = h('div', {class: 'oa-sim-plot'}, this.matrix, this.cursorX, this.cursorY);
    this.el = h('div', null,
      h('div', {class: 'oa-view-tools'}, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Interaction-fingerprint similarity'),
        h('span', {class: 'grow'}), exportButtons({PNG: () => this.exportPng()})),
      h('div', {class: 'oa-sim'}, h('span'), this.top, this.left, plot),
      this.note);
    plot.addEventListener('mousemove', (e) => {
      const [i, j] = this.cell(e, plot);
      showTooltip(e, h('div', null, h('b', null, `Frames ${this.ctx.frames[this.positions[i]]} × ${this.ctx.frames[this.positions[j]]}`),
        h('div', null, `Tanimoto ${this.values[i * this.positions.length + j].toFixed(2)}`),
        h('div', {class: 'oa-muted'}, 'Click to show the first frame in 3D')));
    });
    plot.addEventListener('mouseleave', hideTooltip);
    plot.addEventListener('click', (e) => this.ctx.setFrame(this.ctx.frames[this.positions[this.cell(e, plot)[0]]]));
    this.disposers.push(ctx.on('filter', () => this.render()), ctx.on('modes', () => this.drawModes()),
      ctx.on('frame', () => this.moveCursor()));
    this.render();
  }

  private cell(e: MouseEvent, plot: HTMLElement): [number, number] {
    const rect = plot.getBoundingClientRect();
    const n = this.positions.length;
    const clamp = (v: number) => Math.min(n - 1, Math.max(0, Math.floor(v * n)));
    return [clamp((e.clientY - rect.top) / rect.height), clamp((e.clientX - rect.left) / rect.width)];
  }

  private render(): void {
    const {start, end} = this.ctx.range;
    const step = Math.max(1, Math.ceil((end - start) / MAX_SIDE));
    this.positions = [];
    for (let p = start; p < end; p += step) this.positions.push(p);
    const shown = this.ctx.features.filter((f) => this.ctx.shown(f));
    const features = shown.length ? shown : this.ctx.features;
    const n = this.positions.length;
    this.values = new Float32Array(n * n);
    for (let i = 0; i < n; i++) {
      for (let j = i; j < n; j++) {
        const v = tanimoto(features, this.positions[i], this.positions[j]);
        this.values[i * n + j] = v;
        this.values[j * n + i] = v;
      }
    }
    this.matrix.width = n;
    this.matrix.height = n;
    const g = this.matrix.getContext('2d')!;
    const image = g.createImageData(n, n);
    for (let k = 0; k < n * n; k++) {
      const v = this.values[k];
      for (let c = 0; c < 3; c++) image.data[4 * k + c] = Math.round(LOW[c] + (HIGH[c] - LOW[c]) * v);
      image.data[4 * k + 3] = 255;
    }
    g.putImageData(image, 0, 0);
    this.note.textContent = `${features.length} interactions${shown.length ? '' : ' (none pass the occupancy, so all are used)'}` +
      ` · ${n} frames${step > 1 ? `, every ${step}th of the range` : ''}. White: no shared interactions; indigo: identical fingerprints.` +
      ' Mode colours along the edges.';
    this.drawModes();
    this.moveCursor();
  }

  private drawModes(): void {
    const n = this.positions.length;
    const colors = new Map(this.ctx.modes.modes.map((m) => [m.index, rgb(modeColor(m))]));
    const other = rgb(MODE_OTHER);
    for (const [canvas, wide] of [[this.top, true], [this.left, false]] as [HTMLCanvasElement, boolean][]) {
      canvas.width = wide ? n : 1;
      canvas.height = wide ? 1 : n;
      const g = canvas.getContext('2d')!;
      const image = g.createImageData(canvas.width, canvas.height);
      this.positions.forEach((p, k) => {
        const c = colors.get(this.ctx.modes.labels[p]) ?? other;
        image.data.set([...c, 255], 4 * k);
      });
      g.putImageData(image, 0, 0);
    }
  }

  private moveCursor(): void {
    const p = this.ctx.position(this.ctx.frame);
    const n = this.positions.length;
    const k = this.positions.findIndex((q) => q >= p);
    const visible = p >= this.ctx.range.start && p < this.ctx.range.end && k >= 0;
    for (const el of [this.cursorX, this.cursorY]) el.style.display = visible ? '' : 'none';
    const at = `${((k + 0.5) / n) * 100}%`;
    this.cursorX.style.left = at;
    this.cursorY.style.top = at;
  }

  private async exportPng(): Promise<void> {
    const n = this.positions.length;
    const scale = Math.max(1, Math.floor(1200 / n));
    const side = n * scale;
    const blob = await canvasToPng(side + 24, side + 24, (g) => {
      g.imageSmoothingEnabled = false;
      g.drawImage(this.top, 24, 0, side, 16);
      g.drawImage(this.left, 0, 24, 16, side);
      g.drawImage(this.matrix, 24, 24, side, side);
    });
    download(blob, `${safeName(`${this.ctx.summary.name}_fingerprint_similarity`)}.png`);
  }

  dispose(): void {
    hideTooltip();
    this.disposers.forEach((d) => d());
  }
}
