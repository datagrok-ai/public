import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {defaultMetricOf, METRIC_IDS, METRIC_LABELS, MetricId, metricOfLabel} from '../metrics/metrics';
import {KeptOwner} from '../training/kept-models';
import {ValidationSettings} from '../training/k-fold';
import {ButtonGate} from './button-gate';
import {CollapsibleGroup} from './collapsible-group';
import {metricIdsOf} from './metrics-table';
import {ModelGrid, ModelRow} from './model-grid';
import {richTooltip} from './rich-tooltip';
import {RunInfo} from './run-info';
import {isSameModel, SessionRun} from './runs-panel';
import {describeOptions, termHtml} from './term-tooltip';
import {TuneSettings} from './tune-settings';

const GROUP = 'Compared models';
const ADD_TOOLTIP = 'Add the model to the comparison';
const KEEP_TOOLTIP = 'Keep the model in the comparison: the next best model search will not replace it';
const NO_MODEL = 'Train a model first.';
const NOT_TRAINED = 'Not trained';
const IN_COMPARISON = 'The model is already in the comparison.';

/** A model of the comparison: the current model or a grid row's. */
interface Entry {
  run: SessionRun;
  key: string;
  metricIds: MetricId[];
  /** A row of the last best model search not added with "+": the next search replaces it. */
  isFound?: boolean;
}

/** The **Compared models** group (Rank by and a {@link ModelGrid} of the models added with "+" and the found models of
 * the last best model search), the ribbon's "+" and the heading of the current model. The owner of their kept models:
 * the current model's, the found ones' and the **Best** ones' are protected, and the found ones' are not counted. */
export class ModelCards implements KeptOwner<SessionRun> {
  /** The ribbon's "+": adds the current model to the grid. */
  readonly addButton: HTMLElement;
  /** The current model's method and verdict above the results, or the selected method and `Not trained` while the
   * results show a hint; hidden without either. */
  readonly heading = ui.divH([], 'forge-model-heading');
  readonly rankBy: DG.ChoiceInput<string | null>;
  readonly group: CollapsibleGroup;
  private readonly modelGrid: ModelGrid;
  private readonly addGate: ButtonGate;
  private currentEntry: Entry | undefined;
  /** A model was added: the group expanded at the first one and keeps the user's state since. */
  private isAdded = false;
  /** The grid's rows: the found ones first, then those added with "+", newest first. */
  private rowEntries: Entry[] = [];
  private key: string | undefined;
  /** The form's result is the shown model: "+" may add it. */
  private canAdd = false;
  /** The selected method's name with its grey status while the results show no model; null while they show one. */
  private notTrainedHeading: {name: string; status: string} | null = null;
  private metric: MetricId | undefined;
  private isMetricChosen = false;
  /** Whether the last render listed found rows. */
  private hadFound = false;

  /** [onRestore] gets a clicked row's run; [onDropped] the runs that leave the comparison and stop being current, whose
   * kept models go; [refit] is called when a found run stays without its search (added with "+", or the current model
   * when the search's rows go), whose kept model counts from then on; [onFoundChanged] when found rows appear or all
   * go. */
  constructor(onRestore: (run: SessionRun) => void,
    private readonly onDropped: (...runs: SessionRun[]) => void,
    private readonly refit: () => void,
    private readonly onFoundChanged: () => void = () => {}) {
    this.rankBy = ui.input.choice<string | null>('Rank by', {items: [], value: null, nullable: false,
      tooltipText: termHtml('rankBy'), onValueChanged: (label) => {
        this.metric = metricOfLabel(label);
        this.isMetricChosen = true;
        this.render();
      }});
    this.modelGrid = new ModelGrid(onRestore, (run) => this.unpin(run));
    this.group = new CollapsibleGroup(GROUP, [this.rankBy.root, this.modelGrid.root], false);
    ui.setDisplay(this.group.root, false);
    this.addButton = ui.icons.add(() => this.addCurrent());
    this.addButton.classList.add('forge-ribbon-add');
    this.addGate = new ButtonGate(this.addButton, () => this.addBlocker(),
      () => this.isFound(this.shownCurrent()?.run) ? KEEP_TOOLTIP : ADD_TOOLTIP);
    ui.setDisplay(this.heading, false);
    this.addGate.update();
  }

  get grid(): DG.Grid {
    return this.modelGrid.grid;
  }

  get current(): SessionRun | undefined {
    return this.currentEntry?.run;
  }

  /** The name the heading shows with a grey status (`Not trained`, ...); null while it shows the current model. */
  get notTrained(): string | null {
    return this.notTrainedHeading?.name ?? null;
  }

  /** The runs of the grid's rows, newest added first. */
  get pinned(): SessionRun[] {
    return this.rowEntries.filter((e) => !e.isFound).map((e) => e.run);
  }

  /** The grid's rows in its order. */
  get rows(): ModelRow[] {
    return this.modelGrid.rows;
  }

  /** The data a run or the form trains on: the target and its task, the validation scheme with its folds or test
   * fraction, stratified, shuffle, and the seed when shuffled. */
  static keyOf(targetName: string, task: ModelTask, {scheme, folds, testFraction, stratified, shuffle}:
    ValidationSettings, seed: number): string {
    return JSON.stringify([targetName, task, scheme, scheme === 'holdout' ? testFraction : folds, stratified, shuffle,
      shuffle ? seed : null]);
  }

  /** Makes [run] the current model, in place of the previous one. */
  setCurrent(run: SessionRun): void {
    const previous = this.currentEntry?.run;
    this.currentEntry = ModelCards.entryOf(run);
    this.render();
    if (previous !== undefined)
      this.dropIfUnlisted(previous);
  }

  /** The found runs of the last best model search listed as rows, not added with "+". */
  get found(): SessionRun[] {
    return this.rowEntries.filter((e) => e.isFound).map((e) => e.run);
  }

  /** Whether [run] is a row of the last best model search not added with "+". */
  isFound(run: SessionRun | undefined): boolean {
    return run !== undefined && this.rowEntries.some((e) => e.isFound && e.run === run);
  }

  /** Adds [run] to the grid as a row; nothing while a row has its model. A found row of [run] becomes a permanent
   * one. The first added model expands the group. */
  pin(run: SessionRun): void {
    const found = this.rowEntries.find((e) => e.isFound && e.run === run);
    if (found !== undefined) {
      this.rowEntries = this.rowEntries.filter((e) => e !== found);
      this.refit();
    } else if (this.rowEntries.some((e) => !e.isFound && isSameModel(e.run, run)))
      return;
    this.rowEntries.splice(this.found.length, 0, ModelCards.entryOf(run));
    this.expandOnce();
    this.render();
  }

  /** Lists [runs], the found models of a best model search, in place of the last search's rows (those added with "+"
   * stay; a model a row has already is not listed again), and expands the group. */
  showFound(runs: SessionRun[]): void {
    const previous = this.found;
    const pinned = this.rowEntries.filter((e) => !e.isFound);
    this.rowEntries = [...runs.filter((run) => !pinned.some((e) => isSameModel(e.run, run)))
      .map((run): Entry => ({...ModelCards.entryOf(run), isFound: true})), ...pinned];
    this.isAdded = true;
    this.group.setExpanded(true);
    this.render();
    this.leaveFound(previous.filter((run) => !runs.includes(run)));
  }

  /** Removes the rows of the last best model search; those added with "+" stay. */
  clearFound(): void {
    const previous = this.found;
    if (previous.length === 0)
      return;
    this.rowEntries = this.rowEntries.filter((e) => !e.isFound);
    this.render();
    this.leaveFound(previous);
  }

  /** Removes the row of [run]. */
  unpin(run: SessionRun): void {
    if (!this.rowEntries.some((e) => e.run === run))
      return;
    this.rowEntries = this.rowEntries.filter((e) => e.run !== run);
    this.render();
    this.dropIfUnlisted(run);
  }

  /** Shows [run] in the row of [previous], in its place: the row follows the model it holds. */
  replacePinned(previous: SessionRun, run: SessionRun): void {
    const index = this.rowEntries.findIndex((e) => !e.isFound && e.run === previous);
    if (index < 0)
      return;
    this.rowEntries[index] = ModelCards.entryOf(run);
    this.render();
    this.dropIfUnlisted(previous);
  }

  /** The current model's run, in the grid or not, a found row's, or the run of a row **Best** marks. */
  isProtected(run: SessionRun): boolean {
    return this.currentEntry?.run === run || this.isFound(run) ||
      this.modelGrid.rows.some((r) => r.isBest && r.run === run);
  }

  /** A found row's run is outside the kept models' count cap. */
  isCounted(run: SessionRun): boolean {
    return !this.isFound(run);
  }

  /** Shows the current model and the rows trained on [key], the form's data ({@link keyOf}), and hides the others;
   * undefined hides all. [canAdd]: the form's result is the shown model (Save's rule), so "+" may add it. */
  update(key: string | undefined, canAdd: boolean): void {
    const isKeyChanged = key !== this.key;
    if (!isKeyChanged && canAdd === this.canAdd)
      return;
    this.key = key;
    this.canAdd = canAdd;
    if (isKeyChanged)
      this.render();
    else
      this.addGate.update();
  }

  /** The heading shows [name] (the selected method) with the grey [status] while the results show no model; null shows
   * the current model again. */
  setNotTrained(name: string | null, status: string = NOT_TRAINED): void {
    const heading = this.notTrainedHeading;
    if (name === (heading?.name ?? null) && (name === null || status === heading?.status))
      return;
    this.notTrainedHeading = name === null ? null : {name, status};
    this.renderHeading();
  }

  /** Forgets the current model and removes every row: a Table change starts a new list. */
  clear(): void {
    const runs = this.entries().map((e) => e.run);
    this.currentEntry = undefined;
    this.rowEntries = [];
    this.render();
    this.onDropped(...new Set(runs));
  }

  /** Restores the model of the grid's [row]; the grid's current row stays on the current model's row. */
  clickRow(row: number): void {
    this.modelGrid.clickRow(row);
  }

  /** Removes the grid's [row] from the comparison. */
  removeRow(row: number): void {
    this.modelGrid.removeRow(row);
  }

  private entries(): Entry[] {
    return [...(this.currentEntry === undefined ? [] : [this.currentEntry]), ...this.rowEntries];
  }

  /** The first added model expands the group; the user's state stays since. */
  private expandOnce(): void {
    if (this.isAdded)
      return;
    this.isAdded = true;
    this.group.setExpanded(true);
  }

  /** [runs], found rows that left the list: counted while still the current model, else dropped. */
  private leaveFound(runs: SessionRun[]): void {
    const dropped = runs.filter((run) => !this.entries().some((e) => e.run === run));
    for (const run of dropped)
      this.onDropped(run);
    if (dropped.length < runs.length)
      this.refit();
  }

  /** The current model when it was trained on the form's data. */
  private shownCurrent(): Entry | undefined {
    return this.currentEntry?.key === this.key ? this.currentEntry : undefined;
  }

  /** Why the ribbon's "+" is disabled; null while it adds the current model or keeps its found row. */
  private addBlocker(): string | null {
    const current = this.shownCurrent();
    return !this.canAdd || this.notTrainedHeading !== null || current === undefined ? NO_MODEL :
      this.rowEntries.some((e) => !e.isFound && isSameModel(e.run, current.run)) ? IN_COMPARISON : null;
  }

  private addCurrent(): void {
    const current = this.shownCurrent();
    if (current !== undefined)
      this.pin(current.run);
  }

  /** The heading and the ribbon's "+" of the current model, or of the `Not trained` method. */
  private renderHeading(): void {
    this.showHeading(this.shownCurrent()?.run);
    this.addGate.update();
  }

  /** The heading: the untrained name with its grey status (`Not trained`, ...), else [run]'s method with
   * {@link headingTooltip} and its verdict with the short {@link RunInfo.statusTooltip}; hidden without either. */
  private showHeading(run: SessionRun | undefined): void {
    ui.empty(this.heading);
    const notTrained = this.notTrainedHeading;
    ui.setDisplay(this.heading, notTrained !== null || run !== undefined);
    if (notTrained !== null) {
      const status = ui.divH([ui.span([notTrained.status])], 'forge-card-status forge-card-none');
      status.dataset.forgeQuality = 'not-trained';
      this.heading.append(ui.h2(notTrained.name), status);
      return;
    }
    if (run === undefined)
      return;
    const name = ui.h2(run.engine.name);
    const status = RunInfo.statusOf(RunInfo.qualityOfRun(run));
    ui.tooltip.bind(name, () => ModelCards.headingTooltip(run));
    ui.tooltip.bind(status, () => RunInfo.statusTooltip(run, true));
    this.heading.append(name, status);
  }

  private dropIfUnlisted(run: SessionRun): void {
    if (!this.entries().some((e) => e.run === run))
      this.onDropped(run);
  }

  private static entryOf(run: SessionRun): Entry {
    return {run, key: ModelCards.keyOf(run.targetName, run.task, run.validation, run.seed),
      metricIds: run.metrics === undefined ? [] : metricIdsOf({metrics: run.metrics})};
  }

  /** Shows the heading and the ribbon's "+" of the current model, and the rows of the form's data with Rank by of their
   * metrics, their ranking and **Best**; the group only while it has a row. */
  private render(): void {
    const current = this.shownCurrent();
    const listed = this.rowEntries.filter((e) => e.key === this.key);
    const hasFound = this.found.length > 0;
    if (hasFound !== this.hadFound) {
      this.hadFound = hasFound;
      this.onFoundChanged();
    }
    this.renderHeading();
    ui.setDisplay(this.group.root, listed.length > 0);
    if (listed.length === 0) {
      this.modelGrid.clear();
      return;
    }
    const ids = METRIC_IDS.filter((id) => listed.some((e) => e.metricIds.includes(id)));
    if (!this.isMetricChosen || this.metric === undefined || !ids.includes(this.metric)) {
      this.isMetricChosen = false;
      this.metric = defaultMetricOf(ids, (current ?? listed[0]).run.search?.metric);
    }
    this.showRankBy(ids);
    if (this.metric === undefined)
      this.modelGrid.clear();
    else
      this.modelGrid.show(listed.map((e) => e.run), this.metric, current?.run, this.found);
  }

  /** Lists [ids] in **Rank by** with the chosen metric, without counting it as the user's pick. */
  private showRankBy(ids: MetricId[]): void {
    const labels = ids.map((id) => METRIC_LABELS[id]);
    TuneSettings.silently(this.rankBy, () => {
      if (labels.length !== this.rankBy.items.length || labels.some((l, i) => l !== this.rankBy.items[i])) {
        this.rankBy.items = labels;
        describeOptions(this.rankBy.input, metricOfLabel);
      }
      const label = this.metric === undefined ? null : METRIC_LABELS[this.metric];
      // A set while the input fires its own change (the user's pick) throws on the platform.
      if (this.rankBy.value !== label)
        this.rankBy.value = label;
    });
  }

  /** The heading's tooltip of [run]'s method: its name in bold and its kind, or {@link RunInfo.NO_SETTINGS}. */
  private static headingTooltip(run: SessionRun): HTMLElement {
    return richTooltip({title: run.engine.name, main: [ui.divText(RunInfo.headKind(run) ?? RunInfo.NO_SETTINGS)],
      minor: []});
  }
}
