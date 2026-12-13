import {h} from '../../core/dom';

/** Size a canvas to its CSS box at device resolution; returns the 2D context and size. */
export function fitCanvas(canvas: HTMLCanvasElement): {g: CanvasRenderingContext2D; w: number; h: number} | null {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round(canvas.clientWidth * dpr);
  const h = Math.round(canvas.clientHeight * dpr);
  if (!w || !h) return null;
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const g = canvas.getContext('2d')!;
  g.clearRect(0, 0, w, h);
  return {g, w, h};
}

/** Presence runs of a 0/1 frame sequence; with more frames than pixel pairs, bar height is the share per column. */
export function drawBarcode(canvas: HTMLCanvasElement, flags: Uint8Array, color: string, cursor: number | null,
  range: FrameRange | null = null): void {
  const fit = fitCanvas(canvas);
  if (!fit) return;
  const {g, w, h} = fit;
  const n = flags.length;
  g.fillStyle = color;
  if (n > w / 2) {
    const bins = Math.max(1, Math.floor(w / 2));
    for (let b = 0; b < bins; b++) {
      const i0 = Math.floor((b * n) / bins);
      const i1 = Math.max(i0 + 1, Math.floor(((b + 1) * n) / bins));
      let sum = 0;
      for (let i = i0; i < i1; i++) sum += flags[i];
      if (!sum) continue;
      const x0 = Math.floor((b * w) / bins);
      const x1 = Math.floor(((b + 1) * w) / bins);
      const bar = Math.max(1, Math.round((h * sum) / (i1 - i0)));
      g.fillRect(x0, h - bar, Math.max(1, x1 - x0), bar);
    }
    shadeOutside(g, range, n, w, h);
    drawCursor(g, cursor, n, w, h);
    return;
  }
  let start = -1;
  for (let i = 0; i <= n; i++) {
    if (i < n && flags[i]) {
      if (start < 0) start = i;
    } else if (start >= 0) {
      const x0 = Math.floor((start / n) * w);
      const x1 = Math.max(x0 + 1, Math.ceil((i / n) * w));
      g.fillRect(x0, 0, x1 - x0, h);
      start = -1;
    }
  }
  shadeOutside(g, range, n, w, h);
  drawCursor(g, cursor, n, w, h);
}

/** Colour every frame position by a category index (mode ethogram). */
export function drawCategories(canvas: HTMLCanvasElement, labels: ArrayLike<number>, color: (label: number) => string,
  cursor: number | null, range: FrameRange | null = null): void {
  const fit = fitCanvas(canvas);
  if (!fit) return;
  const {g, w, h} = fit;
  const n = labels.length;
  let start = 0;
  for (let i = 1; i <= n; i++) {
    if (i === n || labels[i] !== labels[start]) {
      g.fillStyle = color(labels[start]);
      const x0 = Math.floor((start / n) * w);
      g.fillRect(x0, 0, Math.max(1, Math.ceil((i / n) * w) - x0), h);
      start = i;
    }
  }
  shadeOutside(g, range, n, w, h);
  drawCursor(g, cursor, n, w, h);
}

export interface FrameRange {start: number; end: number}

/** Wash out the frames outside the analysed range. */
function shadeOutside(g: CanvasRenderingContext2D, range: FrameRange | null, n: number, w: number, h: number): void {
  if (!range || (range.start <= 0 && range.end >= n)) return;
  g.fillStyle = 'rgba(148, 163, 184, 0.7)';
  const x0 = Math.round((range.start / n) * w);
  const x1 = Math.round((range.end / n) * w);
  g.fillRect(0, 0, x0, h);
  g.fillRect(x1, 0, w - x1, h);
}

function drawCursor(g: CanvasRenderingContext2D, cursor: number | null, n: number, w: number, h: number): void {
  if (cursor === null || cursor < 0) return;
  const x = ((cursor + 0.5) / n) * w;
  g.fillStyle = 'rgba(15, 23, 42, 0.85)';
  g.fillRect(Math.round(x) - 1, 0, Math.max(2, Math.round((window.devicePixelRatio || 1) * 1.5)), h);
}

/** Frame position under the mouse on a barcode canvas. */
export function positionAt(canvas: HTMLCanvasElement, event: MouseEvent, n: number): number {
  const rect = canvas.getBoundingClientRect();
  return Math.min(n - 1, Math.max(0, Math.floor(((event.clientX - rect.left) / rect.width) * n)));
}

/** Frame-number labels aligned with barcodes of the same width. */
export function frameAxis(frames: number[], ticks = 6): HTMLElement {
  const el = h('div', {class: 'oa-axis'});
  const n = frames.length;
  if (!n) return el;
  const seen = new Set<number>();
  for (let t = 0; t <= ticks; t++) {
    const p = Math.min(n - 1, Math.round((t / ticks) * (n - 1)));
    if (seen.has(p)) continue;
    seen.add(p);
    el.append(h('span', {style: {left: `${((p + 0.5) / n) * 100}%`}}, String(frames[p])));
  }
  return el;
}
