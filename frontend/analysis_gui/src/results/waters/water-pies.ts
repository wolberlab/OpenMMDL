import {MODE_OTHER, MODE_PALETTE} from '../../core/colors';
import {waterResidence, waterSlices, WaterSlice} from '../../compute/derive';
import {h, hideTooltip, pct, s, showTooltip} from '../../core/dom';
import {svgExportButtons} from '../../core/export';
import {drawCategories, positionAt} from '../charts/barcode';
import {FeatureView, ResultsContext} from '../context';

const R = 62;
const HOLE = 38;
const ABSENT = '#eef2f7';

const sliceColor = (slice: WaterSlice, i: number) => (slice.water === null ? MODE_OTHER : MODE_PALETTE[i % MODE_PALETTE.length]);
const sliceName = (slice: WaterSlice) => (slice.water === null ? 'Other waters' : `Water ${slice.water}`);

function arc(a0: number, a1: number): string {
  const p = (r: number, a: number) => `${(r * Math.sin(a)).toFixed(2)} ${(-r * Math.cos(a)).toFixed(2)}`;
  const large = a1 - a0 > Math.PI ? 1 : 0;
  return `M ${p(R, a0)} A ${R} ${R} 0 ${large} 1 ${p(R, a1)} L ${p(HOLE, a1)} A ${HOLE} ${HOLE} 0 ${large} 0 ${p(HOLE, a0)} Z`;
}

/** Per water bridge: which waters mediate it (pie, as OpenMMDL's Waterbridge_Piecharts) and in which frames. */
class WaterBridgeCard {
  readonly el: HTMLElement;
  readonly draw: () => void;
  private strip = h('canvas', {class: 'oa-wb-strip'});
  private labels: Int16Array;
  private svg: SVGSVGElement;

  constructor(private ctx: ResultsContext, private feature: FeatureView, pairs: [number, number][]) {
    const slices = waterSlices(pairs);
    const index = new Map(slices.map((slice, i) => [slice.water, i]));
    const otherIndex = index.get(null) ?? -1;
    this.labels = new Int16Array(ctx.nFrames).fill(-1);
    for (const [frame, water] of pairs) {
      const p = ctx.position(frame);
      if (p >= 0) this.labels[p] = index.get(water) ?? otherIndex;
    }

    const share = pairs.length / ctx.nFrames;
    this.svg = s('svg', {class: 'oa-wb-pie', viewBox: `${-R - 4} ${-R - 4} ${2 * R + 8} ${2 * R + 8}`, width: 2 * R + 8, height: 2 * R + 8});
    const legend = h('div', {class: 'oa-wb-legend'});
    let angle = 0;
    slices.forEach((slice, i) => {
      const sweep = (2 * Math.PI * slice.frames) / pairs.length;
      const color = sliceColor(slice, i);
      const shape = slices.length === 1
        ? s('path', {d: `M 0 ${-R} A ${R} ${R} 0 1 1 0 ${R} A ${R} ${R} 0 1 1 0 ${-R} M 0 ${-HOLE} A ${HOLE} ${HOLE} 0 1 0 0 ${HOLE} A ${HOLE} ${HOLE} 0 1 0 0 ${-HOLE} Z`,
          fill: color, 'fill-rule': 'evenodd'})
        : s('path', {d: arc(angle, angle + sweep), fill: color});
      shape.setAttribute('class', 'slice');
      angle += sweep;
      const row = h('button', {class: 'oa-wb-row', type: 'button'},
        h('span', {class: 'sw', style: {background: color}}), h('span', {class: 'name'}, sliceName(slice)),
        h('span', {class: 'oa-muted'}, `${slice.frames} · ${pct((100 * slice.frames) / pairs.length, 0)}`));
      const tip = h('div', null, h('b', null, sliceName(slice)),
        h('div', null, `${slice.frames} of ${pairs.length} bridged frames (${pct((100 * slice.frames) / pairs.length)})`),
        slice.water === null ? h('div', {class: 'oa-muted'}, 'Waters under 7% of the bridged frames') : null,
        h('div', {class: 'oa-muted'}, 'Click to show a frame with this water'));
      const focus = (on: boolean) => { shape.classList.toggle('hl', on); row.classList.toggle('hl', on); };
      for (const el of [shape, row] as Element[]) {
        el.addEventListener('mouseenter', () => { focus(true); this.ctx.hoverFeatures([feature.id]); });
        el.addEventListener('mousemove', (e) => showTooltip(e as MouseEvent, tip));
        el.addEventListener('mouseleave', () => { focus(false); hideTooltip(); this.ctx.hoverFeatures([]); });
        el.addEventListener('click', () => this.show(i));
      }
      this.svg.append(shape);
      legend.append(row);
    });
    this.svg.append(
      s('text', {class: 'big', y: 4, 'text-anchor': 'middle'}, pct(100 * share, 0)),
      s('text', {class: 'small', y: 20, 'text-anchor': 'middle'}, 'of frames'));

    this.strip.addEventListener('click', (e) => this.ctx.setFrame(this.ctx.frames[positionAt(this.strip, e, this.ctx.nFrames)]));
    this.strip.addEventListener('mousemove', (e) => {
      const p = positionAt(this.strip, e, this.ctx.nFrames);
      const slice = slices[this.labels[p]];
      showTooltip(e, h('div', null, h('b', null, `Frame ${this.ctx.frames[p]}`), ` · ${slice ? sliceName(slice) : 'no bridge'}`));
    });
    this.strip.addEventListener('mouseleave', hideTooltip);

    const colors = slices.map(sliceColor);
    this.draw = () => drawCategories(this.strip, this.labels, (l) => (l < 0 ? ABSENT : colors[l]), this.ctx.position(this.ctx.frame),
      this.ctx.range);
    this.el = h('div', {class: 'oa-wb-card'},
      h('div', {class: 'oa-wb-head'},
        h('div', null, h('b', null, feature.label), h('div', {class: 'oa-small oa-muted'}, feature.sublabel)),
        svgExportButtons(() => this.svg, () => `${this.ctx.summary.name}_waterbridge_${feature.id}`)),
      h('div', {class: 'oa-wb-body'}, this.svg, legend),
      this.strip);
  }

  /** Select the bridge and show the frame nearest the current one in which this slice's water mediates it. */
  private show(slice: number): void {
    const here = this.ctx.position(this.ctx.frame);
    let best = -1;
    this.labels.forEach((label, p) => {
      if (label === slice && (best < 0 || Math.abs(p - here) < Math.abs(best - here))) best = p;
    });
    this.ctx.selectFeatures([this.feature.id]);
    if (best >= 0) this.ctx.setFrame(this.ctx.frames[best]);
  }
}

/** Per water bridge, how long one water stays at it and how often another takes its place. */
function residenceTable(ctx: ResultsContext, bridges: [FeatureView, [number, number][]][]): HTMLElement {
  const {start, end} = ctx.range;
  const rows = bridges.map(([f, pairs]) => ({f, r: waterResidence(pairs, ctx.frames, start, end)})).filter(({r}) => r.waters);
  return h('div', {class: 'oa-life-table oa-water-sites'},
    h('div', {class: 'oa-life-row head'}, h('span', null, 'Water bridge'), h('span', null, 'Waters'), h('span', null, 'Exchanges'),
      h('span', null, 'Mean stay'), h('span', null, 'Longest stay')),
    ...rows.map(({f, r}) => {
      const row = h('div', {class: 'oa-life-row', title: f.id},
        h('span', null, h('b', null, f.label), h('small', null, f.sublabel)),
        h('span', null, String(r.waters)), h('span', null, String(r.exchanges)),
        h('span', null, `${(r.meanStay * ctx.stride).toFixed(1)} fr`),
        h('span', null, `${r.longest * ctx.stride} fr`, h('small', null, `water ${r.longestWater}`)));
      row.addEventListener('mouseenter', () => ctx.hoverFeatures([f.id]));
      row.addEventListener('mouseleave', () => ctx.hoverFeatures([]));
      row.addEventListener('click', () => ctx.selectFeatures([f.id]));
      return row;
    }));
}

export class WaterBridgePies {
  readonly el: HTMLElement;
  private sites = h('div');
  private cards: WaterBridgeCard[] = [];
  private disposers: (() => void)[] = [];
  private resize = new ResizeObserver(() => this.cards.forEach((c) => c.draw()));

  constructor(ctx: ResultsContext) {
    const bridging = ctx.data.bridgingWaters ?? {};
    const bridges = ctx.features
      .filter((f) => f.type === 'waterbridge' && bridging[f.id]?.length)
      .sort((a, b) => b.count - a.count);
    this.cards = bridges.map((f) => new WaterBridgeCard(ctx, f, bridging[f.id]));
    const drawSites = () => this.sites.replaceChildren(residenceTable(ctx, bridges.map((f) => [f, bridging[f.id]])));
    drawSites();
    this.el = this.cards.length
      ? h('div', null,
        h('div', {class: 'oa-small oa-muted', style: {margin: '0 0 8px'}},
          'Water sites: a stay is the run of consecutive analysed frames in which the same water mediates the bridge; an exchange is ' +
          'another water in the next frame. A long stay points to a structural water, many exchanges to a transient one.'),
        this.sites,
        h('div', {class: 'oa-small oa-muted', style: {margin: '0 0 8px'}},
          'Which water molecules mediate each bridge: the share of bridged frames per water, and below, the water in every frame (grey: no bridge).'),
        h('div', {class: 'oa-wb-grid'}, ...this.cards.map((c) => c.el)))
      : h('div', {class: 'oa-empty'}, 'No water indices in df_all.csv for the water bridges.');
    this.cards.forEach((c) => this.resize.observe(c.el));
    const redraw = () => this.cards.forEach((c) => c.draw());
    this.disposers.push(ctx.on('frame', redraw), ctx.on('filter', () => { redraw(); drawSites(); }));
  }

  dispose(): void {
    this.resize.disconnect();
    this.disposers.forEach((d) => d());
  }
}
