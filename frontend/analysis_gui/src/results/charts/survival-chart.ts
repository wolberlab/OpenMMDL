import {Lifetimes} from '../../compute/derive';
import {hideTooltip, s, showTooltip} from '../../core/dom';

const W = 900;
const M = {left: 48, right: 16, top: 14, bottom: 34};

export interface Curve {
  id: string;
  color: string;
  life: Lifetimes;
  tip: () => HTMLElement;
}

/** Kaplan–Meier step curves on one chart; times are analysed-frame counts, labelled in trajectory frames. */
export function survivalChart(curves: Curve[], stride: number, highlighted: string | null, xLabel: string,
  yLabel: string, height = 280): SVGSVGElement {
  const H = height;
  const xMax = Math.max(2, ...curves.map((c) => c.life.longest));
  const xOf = (t: number) => M.left + (t / xMax) * (W - M.left - M.right);
  const yOf = (p: number) => H - M.bottom - p * (H - M.top - M.bottom);
  const svg = s('svg', {class: 'oa-chart', viewBox: `0 0 ${W} ${H}`});
  for (const p of [0, 0.25, 0.5, 0.75, 1])
    svg.append(s('line', {class: 'grid', x1: M.left, x2: W - M.right, y1: yOf(p), y2: yOf(p)}),
      s('text', {x: M.left - 6, y: yOf(p) + 4, 'text-anchor': 'end'}, p.toFixed(2)));
  const ticks = Math.min(8, xMax);
  for (let k = 0; k <= ticks; k++) {
    const t = Math.round((k / ticks) * xMax);
    svg.append(s('text', {x: xOf(t), y: H - M.bottom + 16, 'text-anchor': 'middle'}, String(t * stride)));
  }
  svg.append(s('line', {class: 'axis', x1: M.left, x2: W - M.right, y1: yOf(0), y2: yOf(0)}),
    s('text', {x: (W + M.left) / 2, y: H - 4, 'text-anchor': 'middle'}, xLabel),
    s('text', {x: 12, y: (H - M.bottom) / 2, transform: `rotate(-90 12 ${(H - M.bottom) / 2})`, 'text-anchor': 'middle'}, yLabel));
  for (const curve of curves) {
    const pts = curve.life.survival;
    let d = `M${xOf(0)},${yOf(1)}`;
    for (let k = 1; k < pts.length; k++) d += `H${xOf(pts[k][0]).toFixed(1)}V${yOf(pts[k][1]).toFixed(1)}`;
    d += `H${xOf(curve.life.longest).toFixed(1)}`;
    const path = s('path', {class: 'curve', d, fill: 'none', stroke: curve.color, 'stroke-width': highlighted === curve.id ? 3.5 : 2});
    path.addEventListener('mousemove', (e) => showTooltip(e, curve.tip()));
    path.addEventListener('mouseleave', hideTooltip);
    svg.append(path);
  }
  return svg;
}

/** Survival curve for a CSV cell: "frames:probability" pairs. */
export function survivalText(life: Lifetimes, stride: number): string {
  return life.survival.map(([t, p]) => `${t * stride}:${p.toFixed(4)}`).join(' ');
}
