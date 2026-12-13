import * as NGL from 'ngl';
import {api, Vec3} from '../../core/api';
import {clear, h, icon, menuButton} from '../../core/dom';
import {densityGrid} from '../../compute/pharm';
import {ResultsContext} from '../context';

interface CloudSet {
  coordinates: number[][];
  color: Vec3;
  radius: number;
}

type Style = 'points' | 'surface';

const CLOUD_LABELS: Record<string, string> = {
  hydrophobic: 'Hydrophobic', acceptor: 'H-bond acceptor', donor: 'H-bond donor',
  waterbridge: 'Water bridge', negative_ionizable: 'Negative ionizable',
  positive_ionizable: 'Positive ionizable', pistacking: 'π-stacking', pication: 'π-cation',
  halogen: 'Halogen', metal: 'Metal',
};

/** clouds.json as dots, or as a density surface enclosing where a type occurs in a given share of frames. */
export class CloudLayer {
  readonly el: HTMLElement;
  private clouds: Record<string, CloudSet> | null = null;
  private on = new Set<string>();
  private style: Style = 'surface';
  private level = 0.15;
  private comps = new Map<string, NGL.Component>();
  private button: HTMLButtonElement;
  private pop = h('div', {class: 'oa-menu-pop'});
  readonly dispose: () => void;

  constructor(private ctx: ResultsContext, private stage: () => NGL.Stage | null) {
    this.button = h('button', {class: 'oa-btn oa-btn-sm', title: 'Interaction clouds over all frames'}, icon('layers'), 'Clouds');
    const menu = menuButton(this.button, this.pop, () => void this.renderMenu());
    this.el = menu.el;
    this.dispose = menu.dispose;
  }

  private async renderMenu(): Promise<void> {
    if (!this.clouds) {
      clear(this.pop);
      this.pop.append(h('div', {class: 'head'}, 'Loading…'));
      try {
        const response = await fetch(api.fileUrl(this.ctx.root, this.ctx.summary.clouds!));
        this.clouds = await response.json();
      } catch {
        clear(this.pop);
        this.pop.append(h('div', {class: 'head'}, 'Could not read clouds.json'));
        return;
      }
    }
    clear(this.pop);
    const seg = h('div', {class: 'oa-seg'}, ...([['surface', 'Surface'], ['points', 'Points']] as [Style, string][])
      .map(([id, label]) => h('button', {class: id === this.style ? 'active' : '', onclick: () => {
        this.style = id;
        this.rebuild();
        void this.renderMenu();
      }}, label)));
    this.pop.append(h('div', {class: 'head'}, 'Interaction clouds (all frames)'), seg);
    if (this.style === 'surface') {
      const value = h('span', {class: 'oa-muted'}, `${Math.round(this.level * 100)}%`);
      const slider = h('input', {type: 'range', min: 2, max: 80, step: 1, value: Math.round(this.level * 100),
        oninput: () => {
          this.level = Number(slider.value) / 100;
          value.textContent = `${slider.value}%`;
          this.comps.forEach((c) => c.reprList.forEach((r) => r.setParameters({isolevel: this.level})));
        }});
      this.pop.append(h('label', {class: 'oa-cloud-level',
        title: 'The surface encloses where the interaction occurs in at least this share of frames (smoothed, σ 0.6 Å)'},
      'Occurrence ≥', slider, value));
    }
    for (const [key, cloud] of Object.entries(this.clouds!)) {
      if (!cloud.coordinates.length) continue;
      const [r, g, b] = cloud.color.map((c) => Math.round(c * 255));
      const box = h('input', {type: 'checkbox', checked: this.on.has(key), onchange: () => {
        if (box.checked) this.on.add(key);
        else this.on.delete(key);
        this.show(key);
        this.button.classList.toggle('oa-btn-primary', this.on.size > 0);
      }});
      this.pop.append(h('label', null, box, h('span', {class: 'sw', style: {background: `rgb(${r},${g},${b})`}}),
        CLOUD_LABELS[key] ?? key, h('span', {class: 'oa-muted'}, ` ${cloud.coordinates.length}`)));
    }
  }

  private rebuild(): void {
    const stage = this.stage();
    this.comps.forEach((c) => stage?.removeComponent(c));
    this.comps.clear();
    this.on.forEach((key) => this.show(key));
  }

  private show(key: string): void {
    const stage = this.stage();
    if (!stage || !this.clouds) return;
    const visible = this.on.has(key);
    const existing = this.comps.get(key);
    if (existing || !visible) {
      existing?.setVisibility(visible);
      return;
    }
    const cloud = this.clouds[key];
    const label = CLOUD_LABELS[key] ?? key;
    let comp: NGL.Component;
    if (this.style === 'points') {
      const shape = new NGL.Shape(`cloud-${key}`);
      for (const p of cloud.coordinates) shape.addSphere(p as Vec3, cloud.color, Math.max(cloud.radius, 0.15), label);
      comp = stage.addComponentFromObject(shape) as NGL.Component;
      comp.addRepresentation('buffer', {opacity: 0.65});
    } else {
      const grid = densityGrid(cloud.coordinates, this.ctx.nFrames);
      if (!grid) return;
      const volume = new NGL.Volume(label, '', grid.data, grid.nx, grid.ny, grid.nz);
      volume.matrix.makeScale(grid.spacing, grid.spacing, grid.spacing).setPosition(...grid.origin);
      volume.setMatrix(volume.matrix);
      comp = stage.addComponentFromObject(volume) as NGL.Component;
      const color = (cloud.color[0] * 255 << 16) | (cloud.color[1] * 255 << 8) | (cloud.color[2] * 255);
      comp.addRepresentation('surface', {isolevelType: 'value', isolevel: this.level, smooth: 2,
        color, opacity: 0.45, depthWrite: false, side: 'front'});
    }
    this.comps.set(key, comp);
  }
}
