import {api} from '../../core/api';
import {typeInfo, typeRank} from '../../core/colors';
import {BindingMode} from '../../compute/derive';
import {clear, h, pct, toast} from '../../core/dom';
import {FeatureView, ResultsContext} from '../context';
import {residueOf} from '../interactions/residue-fractions';
import {OVERLAY, SHOWN} from '../view3d/compare';

/** Two binding modes side by side: how often and how stable each is, how far apart their
 * representative poses are, and which interactions and residues they share or not. The pair is
 * shared with Compare in the 3D view, which overlays them. */
export class ModeComparison {
  readonly el: HTMLElement;
  private body = h('div');
  private first: HTMLSelectElement;
  private second: HTMLSelectElement;
  private request = 0;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext) {
    this.first = h('select', {class: 'oa-select'});
    this.second = h('select', {class: 'oa-select'});
    this.el = h('div', {class: 'oa-section oa-mode-compare'},
      h('div', {class: 'oa-view-tools'},
        h('div', null, h('div', {class: 'oa-h4', style: {margin: '0'}}, 'Compare binding modes'),
          h('div', {class: 'oa-small oa-muted'}, 'Which interactions and residues two binding modes share, how stable each is and how ' +
            'far apart their representative poses are. The 3D view overlays them.')),
        h('span', {class: 'grow'}),
        h('label', {class: 'oa-compare-row'}, h('span', {class: 'sw', style: {background: SHOWN}}), this.first),
        h('label', {class: 'oa-compare-row'}, h('span', {class: 'sw', style: {background: OVERLAY}}), this.second),
        h('button', {class: 'oa-btn oa-btn-sm oa-btn-primary', type: 'button', onclick: () => this.compare()}, 'Compare')),
      this.body);
    this.disposers.push(ctx.on('compare', () => this.render()), ctx.on('modes', () => this.render()));
    this.render();
  }

  private compare(): void {
    const find = (el: HTMLSelectElement) => this.ctx.modes.modes.find((m) => m.index === Number(el.value));
    const a = find(this.first);
    const b = find(this.second);
    if (!a || !b || a.index === b.index) {
      toast('Choose two different binding modes');
      return;
    }
    this.ctx.setCompare({a, b});
  }

  private render(): void {
    const modes = this.ctx.modes.modes;
    const pair = this.ctx.compare;
    const options = (current: BindingMode | undefined) => modes.map((m) =>
      h('option', {value: m.index, selected: m.index === current?.index}, `${m.label} · ${pct(m.percent, 0)}`));
    this.first.replaceChildren(...options(pair?.a ?? modes[0]));
    this.second.replaceChildren(...options(pair?.b ?? modes[1]));
    clear(this.body);
    if (!pair) {
      this.body.append(h('div', {class: 'oa-small oa-muted'}, modes.length > 1
        ? 'Choose two binding modes and press Compare.' : 'There is only one binding mode at this threshold.'));
      return;
    }
    const {a, b} = pair;
    const features = (m: BindingMode) => new Set(m.features);
    const inA = features(a);
    const inB = features(b);
    const view = (ids: string[]) => ids.map((id) => this.ctx.byId.get(id)).filter((f): f is FeatureView => Boolean(f))
      .sort((x, y) => typeRank(x.type) - typeRank(y.type) || x.label.localeCompare(y.label));
    const shared = view([...inA].filter((id) => inB.has(id)));
    const onlyA = view([...inA].filter((id) => !inB.has(id)));
    const onlyB = view([...inB].filter((id) => !inA.has(id)));
    const residues = (fs: FeatureView[]) => new Set(fs.map((f) => residueOf(f).key));
    const resA = residues(view([...inA]));
    const resB = residues(view([...inB]));
    const pose = h('span', null, this.ctx.trajectory ? '…' : 'needs the trajectory');
    const rmsd = (m: BindingMode) => {
      const mean = this.ligandRmsd(m);
      return mean === null ? '–' : `${mean.toFixed(2)} Å`;
    };
    const head = (m: BindingMode, color: string) => h('th', null, h('span', {class: 'sw', style: {background: color}}), ` ${m.label}`);
    this.body.append(
      h('table', {class: 'oa-kv oa-compare-table'},
        h('tr', null, h('th'), head(a, SHOWN), head(b, OVERLAY)),
        h('tr', null, h('td', null, 'Frames'), h('td', null, `${pct(a.percent, 1)} (${a.positions.length})`),
          h('td', null, `${pct(b.percent, 1)} (${b.positions.length})`)),
        h('tr', null, h('td', null, 'Representative frame'), h('td', null, String(this.ctx.frames[a.representative])),
          h('td', null, String(this.ctx.frames[b.representative]))),
        h('tr', null, h('td', {title: 'Mean ligand RMSD to the start over the mode\'s frames (RMSD over time)'}, 'Mean ligand RMSD'),
          h('td', null, rmsd(a)), h('td', null, rmsd(b))),
        h('tr', null, h('td', null, 'Interactions'), h('td', null, String(inA.size)), h('td', null, String(inB.size)))),
      h('div', {class: 'oa-small', style: {margin: '6px 0 10px'}}, h('b', null, 'Between the representative poses: '), pose),
      h('div', {class: 'oa-compare-groups'},
        this.group('Shared', shared, '#64748b'),
        this.group(`Only in ${a.label}`, onlyA, SHOWN),
        this.group(`Only in ${b.label}`, onlyB, OVERLAY)),
      h('div', {class: 'oa-small', style: {marginTop: '8px'}},
        h('b', null, 'Residues: '),
        `shared ${[...resA].filter((r) => resB.has(r)).join(', ') || '–'}; only in ${a.label}: ${[...resA].filter((r) => !resB.has(r)).join(', ') || '–'}; ` +
        `only in ${b.label}: ${[...resB].filter((r) => !resA.has(r)).join(', ') || '–'}.`));
    void this.fillPose(a, b, pose);
  }

  /** Mean ligand RMSD over the mode's frames, from RMSD over time. */
  private ligandRmsd(mode: BindingMode): number | null {
    const rmsd = this.ctx.summary.rmsd;
    const series = rmsd?.series.find((s) => s.name.startsWith('resname ') || s.name.startsWith('chainID '));
    if (!rmsd || !series) return null;
    const byFrame = new Map(rmsd.frames.map((f, i) => [f, series.values[i]]));
    const values = mode.positions.map((p) => byFrame.get(this.ctx.frames[p])).filter((v): v is number => typeof v === 'number');
    return values.length ? values.reduce((s, v) => s + v, 0) / values.length : null;
  }

  private async fillPose(a: BindingMode, b: BindingMode, el: HTMLElement): Promise<void> {
    const ref = this.ctx.trajectory;
    if (!ref) return;
    const token = ++this.request;
    try {
      const pose = await api.poseRmsd(ref, this.ctx.frames[a.representative], this.ctx.frames[b.representative]);
      if (token === this.request)
        el.textContent = `ligand RMSD ${pose.pocket.toFixed(2)} Å in the pocket (fitted on the protein backbone), ` +
          `${pose.shape.toFixed(2)} Å in shape (ligands fitted onto each other).`;
    } catch (e) {
      if (token === this.request) el.textContent = (e as Error).message;
    }
  }

  private group(title: string, features: FeatureView[], color: string): HTMLElement {
    return h('div', {class: 'oa-compare-group'},
      h('div', {class: 'oa-compare-group-head', style: {borderColor: color}}, `${title} (${features.length})`),
      ...(features.length ? features.map((f) => {
        const row = h('div', {class: 'oa-mode-int', title: f.id},
          h('span', {class: 'sw', style: {background: typeInfo(f.type).color}}), h('b', null, f.label), h('span', null, f.sublabel));
        row.addEventListener('mouseenter', () => this.ctx.hoverFeatures([f.id]));
        row.addEventListener('mouseleave', () => this.ctx.hoverFeatures([]));
        return row;
      }) : [h('div', {class: 'oa-small oa-muted'}, 'none')]));
  }

  dispose(): void {
    this.request++;
    this.disposers.forEach((d) => d());
  }
}
