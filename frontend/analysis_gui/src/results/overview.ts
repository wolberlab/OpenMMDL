import {api, MethodsInfo} from '../core/api';
import {typeInfo} from '../core/colors';
import {h, icon, pct, toast} from '../core/dom';
import {download, safeName} from '../core/export';
import {methodsText} from '../compute/methods';
import {ResultsContext} from './context';
import {seriesLabel, stats} from './rmsd/rmsd';

function tile(value: string, label: string, title?: string, onclick?: () => void): HTMLElement {
  return h('div', {class: `oa-tile ${onclick ? 'clickable' : ''}`, title, onclick},
    h('div', {class: 'oa-tile-value'}, value), h('div', {class: 'oa-tile-label'}, label));
}

function formatValue(value: unknown): string {
  if (value === true) return 'yes';
  if (value === false || value === null || value === undefined || value === '') return '–';
  return String(value);
}

/** Summary of a results folder: key numbers, most frequent contacts, run settings, log messages. */
export class OverviewPanel {
  readonly el: HTMLElement;
  private tiles = h('div', {class: 'oa-tiles'});
  private bars = h('div', {class: 'oa-hbars'});
  private methodsBody = h('div', {class: 'oa-methods'});
  private methods: HTMLDetailsElement;
  private info: MethodsInfo | null = null;
  private disposers: (() => void)[] = [];

  constructor(private ctx: ResultsContext, private openTab: (tab: string) => void, private rerun: (() => void) | null) {
    const summary = ctx.summary;
    const values = summary.run?.values ?? {};
    const settings = h('table', {class: 'oa-kv'});
    const rows: [string, unknown][] = summary.run ? [
      ['Topology', values.topology], ['Trajectory', values.trajectory], ['Ligand', values.ligand_name ?? summary.ligand],
      ['Ligand SDF', values.ligand_sdf], ['Peptide chain', values.peptide], ['Engine', values.interaction_package ?? 'plip'],
      ['Mode threshold', `${summary.threshold}%`], ['Min transition', `${summary.minTransition}%`],
      ['Last frame', values.frames], ['Status', summary.run.status],
    ] : [
      ['Ligand', summary.ligand], ['Mode threshold', `${summary.threshold}% (CLI default; run file not found)`],
      ['Min transition', `${summary.minTransition}%`],
    ];
    for (const [key, value] of rows)
      settings.append(h('tr', null, h('td', null, key), h('td', {class: 'oa-mono', style: {overflowWrap: 'anywhere'}}, formatValue(value))));

    this.methods = h('details', {class: 'oa-details', style: {marginTop: '14px'}},
      h('summary', null, 'Methods text'), this.methodsBody);
    this.methods.addEventListener('toggle', () => void this.fillMethods());
    const messages = summary.log?.messages ?? [];
    this.el = h('div', null,
      this.tiles,
      h('div', {class: 'oa-two'},
        h('div', null, h('div', {class: 'oa-h4'}, 'Most frequent interactions'),
          ctx.features.length ? this.bars : h('div', {class: 'oa-empty'}, 'No interactions were found.')),
        h('div', null,
          h('div', {class: 'oa-h4'}, 'Analysis settings'), settings,
          summary.run?.command ? h('div', {style: {marginTop: '10px'}},
            h('div', {class: 'oa-command'}, summary.run.command),
            h('div', {style: {display: 'flex', gap: '6px', marginTop: '8px'}},
              h('button', {class: 'oa-btn oa-btn-sm', onclick: () => navigator.clipboard.writeText(summary.run!.command)
                .then(() => toast('Command copied'))}, icon('copy'), 'Copy command'),
              this.rerun ? h('button', {class: 'oa-btn oa-btn-sm', onclick: this.rerun}, icon('run'), 'Run again with changes') : null)) : null,
          this.methods,
          messages.length ? h('div', {style: {marginTop: '16px'}},
            h('div', {class: 'oa-h4'}, `Log messages (${messages.length})`),
            h('div', {class: 'oa-notes'}, ...messages.slice(0, 12).map((m) =>
              h('div', {class: `oa-note ${m.level === 'warning' ? 'warn' : 'error'}`}, m.text)))) : null)));
    this.fillTiles();
    this.fillBars();
    const refreshMethods = () => void this.fillMethods();
    this.disposers.push(ctx.on('modes', () => this.fillTiles()), ctx.on('filter', () => this.fillBars()),
      ctx.on('modes', refreshMethods), ctx.on('filter', refreshMethods));
  }

  private fillBars(): void {
    const {ctx} = this;
    const top = [...ctx.features].sort((a, b) => ctx.share(b) - ctx.share(a)).slice(0, 12);
    this.bars.replaceChildren(...top.map((f) => {
      const share = 100 * ctx.share(f);
      return h('div', {class: 'oa-hbar', title: `${f.label} · ${f.sublabel}`,
        onclick: () => { ctx.selectFeatures([f.id]); this.openTab('interactions'); }},
      h('span', {class: 'oa-hbar-label'}, f.label),
      h('div', {class: 'oa-hbar-track'}, h('div', {style: {width: `${share}%`, background: typeInfo(f.type).color}})),
      h('span', {class: 'oa-hbar-val'}, pct(share, 0)));
    }));
  }

  private fillTiles(): void {
    const {ctx} = this;
    this.tiles.replaceChildren();
    const top = ctx.modes.modes[0];
    this.tiles.append(
      ctx.rangeLength === ctx.nFrames ? tile(String(ctx.nFrames), 'Analysed frames') :
        tile(`${ctx.rangeLength} of ${ctx.nFrames}`, `Frames ${ctx.frames[ctx.range.start]}–${ctx.frames[ctx.range.end - 1]} used`),
      tile(String(ctx.features.length), 'Distinct interactions'),
      tile(String(ctx.modes.passing.length), `Above ${ctx.threshold}% threshold`),
      tile(String(ctx.modes.modes.length), 'Binding modes'),
      top ? tile(pct(top.percent), `Top mode (${top.label})`) : tile('–', 'Top mode'));
    const ligand = ctx.summary.rmsd?.series.find((sr) => sr.name.startsWith('resname ') || sr.name.startsWith('chainID '));
    if (ligand) this.tiles.append(tile(`${stats(ligand.values).median.toFixed(2)} Å`, `Median ${seriesLabel(ligand.name).toLowerCase()} RMSD`));
    if (ctx.summary.interactingWaters.length)
      this.tiles.append(tile(String(ctx.summary.interactingWaters.length), 'Bridging waters'));
  }

  /** Methods paragraph and provenance for the current frame range, threshold and filters. */
  private async fillMethods(): Promise<void> {
    if (!this.methods.open) return;
    const {ctx} = this;
    try {
      this.info ??= await api.methods(ctx.root);
    } catch (e) {
      this.methodsBody.replaceChildren(h('div', {class: 'oa-note error'}, (e as Error).message));
      return;
    }
    const {frames, range} = ctx;
    const input = {
      info: this.info, ligand: ctx.summary.ligand, peptide: ctx.summary.peptide,
      firstFrame: frames[range.start], lastFrame: frames[range.end - 1], frames: ctx.rangeLength, analysedFrames: ctx.nFrames,
      stride: ctx.stride,
      threshold: ctx.threshold, minTransition: ctx.minTransition, minOccupancy: ctx.minOccupancy,
      partners: ctx.schemaId === 'ligand' ? 'ligand atom' : 'protein residue and ligand atom', modes: ctx.modes.modes.length,
    };
    const text = methodsText(input);
    const provenance = {
      generated: new Date().toISOString(), tool: 'openmmdl analysis-gui', results: ctx.root, schema: ctx.schemaId,
      command: ctx.summary.run?.command ?? null, options: ctx.summary.run?.values ?? null, ...input,
    };
    this.methodsBody.replaceChildren(
      h('div', {class: 'oa-methods-text'}, text),
      h('div', {style: {display: 'flex', gap: '6px', marginTop: '8px'}},
        h('button', {class: 'oa-btn oa-btn-sm', onclick: () => navigator.clipboard.writeText(text).then(() => toast('Methods text copied'))},
          icon('copy'), 'Copy'),
        h('button', {class: 'oa-btn oa-btn-sm', title: 'Every setting, version and filter behind the shown results, as JSON',
          onclick: () => download(new Blob([JSON.stringify(provenance, null, 2)], {type: 'application/json'}),
            `${safeName(`${ctx.summary.name}_provenance`)}.json`)}, icon('download'), 'Provenance JSON')));
  }

  dispose(): void {
    this.disposers.forEach((d) => d());
  }
}
