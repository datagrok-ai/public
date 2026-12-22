import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {defaultMetricOf, METRIC_IDS, METRIC_LABELS, MetricId, metricOfLabel} from '../metrics/metrics';
import {Quality} from '../metrics/quality';
import {ComparisonVerdict} from '../training/comparison';
import {KeptOwner} from '../training/kept-models';
import {ValidationSettings} from '../training/k-fold';
import {ButtonGate} from './button-gate';
import {CollapsibleGroup} from './collapsible-group';
import {NO_NAME} from '../storage/model-fields';
import {metricIdsOf} from './metrics-table';
import {ClickModifiers, ModelGrid, ModelRow} from './model-grid';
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
const NAME_TAKEN = 'Another model in Compared models has this name.';

/** A model of the comparison: the current model or a grid row's. */
interface Entry {
  run: SessionRun;
  key: string;
  metricIds: MetricId[];
  /** A row of a best model search not added with "+": the next search on the same data replaces it. */
  isFound?: boolean;
  /** A found row's: the data its search ran on (the view's `searchDataKey`); shown only while the form is on it. */
  searchKey?: string;
  /** The row is checked to compare. */
  isChecked?: boolean;
}

/** A grid row: its name, given when it was added and changed only by a rename. */
interface RowEntry extends Entry {
  name: string;
  isRenamed?: boolean;
}

/** What the group tells its view: the checks changed (by the user's check: [isCheck], or by a checked row's removal),
 * the user asked to compare the checked models, chose a Rank by metric, or renamed a row. */
export interface ModelCardsHooks {
  checksChanged(isCheck: boolean): void;
  compare(): void;
  rankChanged(): void;
  namesChanged(): void;
}

const NO_HOOKS: ModelCardsHooks = {checksChanged: () => {}, compare: () => {}, rankChanged: () => {},
  namesChanged: () => {}};

/** The heading of a comparison: the number of compared models and their verdict, undefined when a model has no
 * quality. */
export interface ComparingHeading { count: number; verdict: ComparisonVerdict | undefined }

/** The **Compared models** group (Rank by and a {@link ModelGrid} of the models added with "+" and the found models of
 * each best model search, shown while the form is on the data it searched), the ribbon's "+" and the heading of the
 * current model. The owner of their kept models: the current model's, the shown found ones' and the first row's are
 * protected, and the shown found ones' are not counted. The rows carry names (given once when added, changed only by
 * a rename) and checks to compare them. */
export class ModelCards implements KeptOwner<SessionRun> {
  /** The ribbon's "+": adds the current model to the grid. */
  readonly addButton: HTMLElement;
  /** The current model's name and verdict above the results, or the selected method and `Not trained` while the
   * results show a hint; hidden without either. */
  readonly heading = ui.divH([], 'forge-model-heading');
  readonly rankBy: DG.ChoiceInput<string | null>;
  readonly group: CollapsibleGroup;
  private readonly modelGrid: ModelGrid;
  private readonly addGate: ButtonGate;
  private currentEntry: Entry | undefined;
  /** A model was added: the group expanded at the first one and keeps the user's state since. */
  private isAdded = false;
  /** The grid's rows, hidden ones too: the found ones first (the last Find's first), then those added with "+", newest
   * first. */
  private rowEntries: RowEntry[] = [];
  private key: string | undefined;
  /** The form's search data ({@link setSearchKey}): the found rows of this data are shown. */
  private searchKey: string | undefined;
  /** The form's result is the shown model: "+" may add it. */
  private canAdd = false;
  /** The selected method's name with its grey status while the results show no model; null while they show one. */
  private notTrainedHeading: {name: string; status: string} | null = null;
  private metric: MetricId | undefined;
  private isMetricChosen = false;
  /** Whether the last render listed found rows. */
  private hadFound = false;
  /** The heading of the checked models the main view compares; null while it shows one model. */
  private comparing: ComparingHeading | null = null;
  /** The quality of the shown result of the current model, which a re-cut changes; the run's own without one. */
  private shownQuality: {run: SessionRun; quality: Quality | undefined} | undefined;

  /** [onRestore] gets a clicked row's run; [onDropped] the runs that leave the comparison and stop being current, whose
   * kept models go; [refit] is called when a found run stays without its search (added with "+", or the current model
   * when the search's rows go) or when found rows hide, whose kept models count from then on; [onFoundChanged] when
   * found rows appear or all go; [hooks] when the user changes the checks, asks to compare or chooses Rank by. */
  constructor(onRestore: (run: SessionRun) => void,
    private readonly onDropped: (...runs: SessionRun[]) => void,
    private readonly refit: () => void,
    private readonly onFoundChanged: () => void = () => {},
    private readonly hooks: ModelCardsHooks = NO_HOOKS) {
    this.rankBy = ui.input.choice<string | null>('Rank by', {items: [], value: null, nullable: false,
      tooltipText: termHtml('rankBy'), onValueChanged: (label) => {
        const metric = metricOfLabel(label);
        if (metric !== undefined)
          this.setRankBy(metric);
      }});
    this.modelGrid = new ModelGrid(onRestore, (run) => this.unpin(run), (runs, value) => {
      this.setChecked(runs, value);
      // After the grid's click: the comparison's rebuild swaps the grid's frame.
      queueMicrotask(() => this.hooks.checksChanged(true));
    }, (run, name) => this.rename(run, name), (run) => {
      this.openRenameDialog(run);
    });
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

  /** For tests: {@link ModelGrid.isFitted} of the grid of the rows. */
  get isGridFitted(): boolean {
    return this.modelGrid.isFitted();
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

  /** The checked runs of the shown rows, in the grid's order ({@link ModelGrid.ranked} by Rank by). */
  get checked(): SessionRun[] {
    const metric = this.metric;
    const runs = this.listed().filter((e) => e.isChecked === true).map((e) => e.run);
    return metric === undefined ? [] : ModelGrid.ranked(runs, metric).map((r) => r.run);
  }

  /** The metric of Rank by. */
  get rankMetric(): MetricId | undefined {
    return this.metric;
  }

  /** The grid's Compare header: every shown row checked, some, or none. */
  headerState(): 'none' | 'some' | 'all' {
    return this.modelGrid.headerState();
  }

  /** Checks or clears the rows of [runs]. */
  setChecked(runs: SessionRun[], value: boolean): void {
    for (const e of this.rowEntries) {
      if (runs.includes(e.run))
        e.isChecked = value;
    }
    this.render();
  }

  /** Ranks by [metric] as the user's pick. */
  setRankBy(metric: MetricId): void {
    this.metric = metric;
    this.isMetricChosen = true;
    this.render();
    this.hooks.rankChanged();
  }

  /** The heading reads `Comparing <count> models` with the [heading]'s verdict and no row is current; null shows the
   * current model again. Any change of the count or the verdict renders the heading anew. */
  setComparing(heading: ComparingHeading | null): void {
    if (JSON.stringify(heading) === JSON.stringify(this.comparing))
      return;
    this.comparing = heading;
    this.render();
  }

  /** The name of the shown row of [run] (or of its model), else its method's. */
  nameOf(run: SessionRun): string {
    return this.listedRowOf(run)?.name ?? run.engine.name;
  }

  /** Why [run]'s row cannot be named [name] (trimmed): empty, or another row of the same data has it; null when it
   * can, its own name included. */
  renameProblem(run: SessionRun, name: string): string | null {
    const trimmed = name.trim();
    if (trimmed === '')
      return NO_NAME;
    const row = this.rowEntries.find((e) => e.run === run);
    return row !== undefined && this.namesOf(row.key, run).has(trimmed) ? NAME_TAKEN : null;
  }

  /** Names [run]'s row [name], trimmed, and renders; refused ({@link renameProblem}) or without a row of [run],
   * false. */
  rename(run: SessionRun, name: string): boolean {
    const row = this.rowEntries.find((e) => e.run === run);
    if (row === undefined || this.renameProblem(run, name) !== null)
      return false;
    const trimmed = name.trim();
    const isChanged = trimmed !== row.name;
    if (isChanged) {
      row.name = trimmed;
      row.isRenamed = true;
    }
    this.render();
    if (isChanged)
      this.hooks.namesChanged();
    return true;
  }

  /** **Rename model** of [run]'s row: **Name**, OK disabled with {@link renameProblem} as its tooltip; OK renames.
   * Returns the shown dialog. */
  openRenameDialog(run: SessionRun): DG.Dialog {
    const problem = () => this.renameProblem(run, input.value);
    const input = ui.input.string('Name', {value: this.nameOf(run), nullable: false,
      onValueChanged: () => gate.update()});
    input.addValidator(problem);
    const dialog = ui.dialog('Rename model')
      .add(input)
      .onOK(() => this.rename(run, input.value));
    const gate = new ButtonGate(dialog.getButton('OK'), problem);
    gate.update();
    return dialog.show();
  }

  /** The name the user gave the shown row of [run] (or of its model); undefined when the row was never renamed. */
  renamedNameOf(run: SessionRun): string | undefined {
    const row = this.listedRowOf(run);
    return row?.isRenamed === true ? row.name : undefined;
  }

  /** For tests: whether the grid's [row] is renamed in place ({@link ModelGrid.canRename}). */
  canRename(row: number): boolean {
    return this.modelGrid.canRename(row);
  }

  /** For tests: an edit of the grid's [row] Model cell to [value] ({@link ModelGrid.edit}). */
  editCell(row: number, value: string): void {
    this.modelGrid.edit(row, value);
  }

  /** A click on the grid's [row] cell of [column] with [modifiers] ({@link ModelGrid.click}). */
  click(row: number, column: string, modifiers: ClickModifiers = {}): void {
    this.modelGrid.click(row, column, modifiers);
  }

  /** A click on the grid's Compare header ({@link ModelGrid.clickHeader}). */
  clickHeader(): void {
    this.modelGrid.clickHeader();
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
    this.shownQuality = undefined;
    this.render();
    if (previous !== undefined)
      this.dropIfUnlisted(previous);
  }

  /** The found runs of the best model search of the form's data listed as rows, not added with "+". */
  get found(): SessionRun[] {
    return this.listed().filter((e) => e.isFound).map((e) => e.run);
  }

  /** Whether [run] is a listed row of the best model search of the form's data, not added with "+". */
  isFound(run: SessionRun | undefined): boolean {
    return run !== undefined && this.listed().some((e) => e.isFound && e.run === run);
  }

  /** The runs of every row, hidden ones too. */
  get rowRuns(): SessionRun[] {
    return this.rowEntries.map((e) => e.run);
  }

  /** Shows the found rows of [key], the form's search data, and hides the other searches' rows, which count in the
   * kept models from then on. */
  setSearchKey(key: string | undefined): void {
    if (key === this.searchKey)
      return;
    this.searchKey = key;
    this.render();
    this.refit();
  }

  /** Adds [run] to the grid as a row named {@link freeName}; nothing while a row has its model. A found row of [run]
   * becomes a permanent one with its name. The first added model expands the group. */
  pin(run: SessionRun): void {
    const found = this.rowEntries.find((e) => e.isFound && e.run === run);
    if (found !== undefined) {
      this.rowEntries = this.rowEntries.filter((e) => e !== found);
      this.refit();
    } else if (this.rowEntries.some((e) => !e.isFound && isSameModel(e.run, run)))
      return;
    const entry = ModelCards.entryOf(run);
    const name = found?.name ?? ModelCards.freeName(run.engine.name, this.namesOf(entry.key));
    this.rowEntries.splice(this.rowEntries.filter((e) => e.isFound).length, 0,
      {...entry, name, isRenamed: found?.isRenamed, isChecked: found?.isChecked === true});
    this.expandOnce();
    this.render();
  }

  /** Lists [runs], the found models of a best model search on [searchKey], in place of the rows of the last search on
   * that data (other searches' rows stay hidden, those added with "+" stay; a model a row has already is not listed
   * again), each named {@link freeName} in the given order (the replaced rows' names are free again), makes
   * [searchKey] the form's search data and expands the group. */
  showFound(runs: SessionRun[], searchKey: string): void {
    const isReplaced = (e: Entry) => e.isFound === true && e.searchKey === searchKey;
    const previous = this.rowEntries.filter(isReplaced).map((e) => e.run);
    const otherFound = this.rowEntries.filter((e) => e.isFound && !isReplaced(e));
    const pinned = this.rowEntries.filter((e) => !e.isFound);
    this.rowEntries = [...otherFound, ...pinned];
    let index = 0;
    for (const run of runs.filter((r) => !pinned.some((e) => isSameModel(e.run, r)))) {
      const entry = ModelCards.entryOf(run);
      this.rowEntries.splice(index++, 0,
        {...entry, name: ModelCards.freeName(run.engine.name, this.namesOf(entry.key)), isFound: true, searchKey});
    }
    this.searchKey = searchKey;
    this.isAdded = true;
    this.group.setExpanded(true);
    this.render();
    this.leaveFound(previous.filter((run) => !runs.includes(run)));
  }

  /** Removes the shown rows of the best model search of the form's data; those added with "+" and other searches'
   * stay. */
  clearFound(): void {
    const previous = this.found;
    if (previous.length === 0)
      return;
    this.rowEntries = this.rowEntries.filter((e) => !e.isFound || !previous.includes(e.run));
    this.render();
    this.leaveFound(previous);
  }

  /** Removes the row of [run]; a checked row's removal changes the checks, not by the user's check. */
  unpin(run: SessionRun): void {
    const entry = this.rowEntries.find((e) => e.run === run);
    if (entry === undefined)
      return;
    this.rowEntries = this.rowEntries.filter((e) => e !== entry);
    this.render();
    this.dropIfUnlisted(run);
    if (entry.isChecked === true)
      this.hooks.checksChanged(false);
  }

  /** Shows [run] in the row of [previous], in its place, with its name and check: the row follows the model it
   * holds. */
  replacePinned(previous: SessionRun, run: SessionRun): void {
    const index = this.rowEntries.findIndex((e) => !e.isFound && e.run === previous);
    if (index < 0)
      return;
    const {name, isRenamed, isChecked} = this.rowEntries[index];
    this.rowEntries[index] = {...ModelCards.entryOf(run), name, isRenamed, isChecked: isChecked === true};
    this.render();
    this.dropIfUnlisted(previous);
  }

  /** The current model's run, in the grid or not, a shown found row's, or the first row's ({@link ModelRow.isBest}). */
  isProtected(run: SessionRun): boolean {
    return this.currentEntry?.run === run || this.isFound(run) ||
      this.modelGrid.rows.some((r) => r.isBest && r.run === run);
  }

  /** A shown found row's run is outside the kept models' count cap. */
  isCounted(run: SessionRun): boolean {
    return !this.isFound(run);
  }

  /** Shows the current model and the rows trained on [key], the form's data ({@link keyOf}), and the found rows of the
   * form's search data, {@link setSearchKey}, and hides the others; undefined hides all. [canAdd]: the form's result is
   * the shown model (Save's rule), so "+" may add it. */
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

  /** The heading's verdict of [run] is [quality], the quality of its shown result (a re-cut by Predict probability or
   * the threshold changes it), until another model becomes current. */
  setShownQuality(run: SessionRun, quality: Quality | undefined): void {
    const shown = this.shownQuality;
    if (shown?.run === run && JSON.stringify(shown.quality) === JSON.stringify(quality))
      return;
    this.shownQuality = {run, quality};
    this.renderHeading();
  }

  /** The quality the heading shows for [run]: its shown result's ({@link setShownQuality}), else the run's own. */
  qualityOf(run: SessionRun): Quality | undefined {
    return this.shownQuality?.run === run ? this.shownQuality.quality : RunInfo.qualityOfRun(run);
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

  /** For tests: removes the grid's [row] from the comparison, without the confirmation. */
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

  /** The heading: `Comparing <N> models` with the verdict ({@link RunInfo.verdictOf}, none without a verdict)
   * while comparing, the untrained name with its grey status (`Not trained`,
   * ...), else the name of [run]'s shown row (its method's without one) with {@link headingTooltip}, its verdict with
   * the short
   * {@link RunInfo.statusTooltip} and, before them, with two shown rows checked or more, the breadcrumb `Comparing <N>
   * models` (a link to the comparison) and the chevron; hidden without any. */
  private showHeading(run: SessionRun | undefined): void {
    ui.empty(this.heading);
    const notTrained = this.notTrainedHeading;
    const comparing = this.comparing;
    ui.setDisplay(this.heading, comparing !== null || notTrained !== null || run !== undefined);
    if (comparing !== null) {
      this.heading.append(ui.h2(`Comparing ${comparing.count} models`));
      if (comparing.verdict !== undefined)
        this.heading.append(RunInfo.verdictOf(comparing.verdict));
      return;
    }
    if (notTrained !== null) {
      const status = ui.divH([ui.span([notTrained.status])], 'forge-card-status forge-card-none');
      status.dataset.forgeQuality = 'not-trained';
      this.heading.append(ui.h2(notTrained.name), status);
      return;
    }
    if (run === undefined)
      return;
    const text = this.nameOf(run);
    const name = ui.h2(text);
    const quality = this.qualityOf(run);
    const status = RunInfo.statusOf(quality);
    ui.tooltip.bind(name, () => ModelCards.headingTooltip(run, text));
    ui.tooltip.bind(status, () => RunInfo.statusTooltip(run, true, quality));
    const checked = this.checked.length;
    if (checked >= 2)
      this.heading.append(ModelCards.comparisonCrumb(checked, () => this.hooks.compare()));
    this.heading.append(name, status);
  }

  /** The breadcrumb before a shown model's name while [count] rows are checked: the heading `Comparing <count> models`
   * in the comparison heading's style, a link to [onCompare], and the platform breadcrumbs' chevron. */
  private static comparisonCrumb(count: number, onCompare: () => void): HTMLElement {
    const separator = ui.iconFA('chevron-right');
    separator.classList.add('forge-heading-separator');
    const link = ui.h2(`Comparing ${count} models`, 'forge-compare-link');
    link.addEventListener('click', onCompare);
    return ui.divH([link, separator], 'forge-heading-crumb');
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
   * metrics, their ranking, names and checks; the group only while it has a row. Calls [onFoundChanged] last: the view
   * may render again from it. */
  private render(): void {
    const current = this.shownCurrent();
    const listed = this.listed();
    ui.setDisplay(this.group.root, listed.length > 0);
    if (listed.length === 0)
      this.modelGrid.clear();
    else {
      const ids = METRIC_IDS.filter((id) => listed.some((e) => e.metricIds.includes(id)));
      if (!this.isMetricChosen || this.metric === undefined || !ids.includes(this.metric)) {
        this.isMetricChosen = false;
        this.metric = defaultMetricOf(ids, (current ?? listed[0]).run.search?.metric);
      }
      this.showRankBy(ids);
      const runs = listed.map((e) => e.run);
      if (this.metric === undefined)
        this.modelGrid.clear();
      else {
        this.modelGrid.show(runs, this.metric, current?.run, {names: new Map(listed.map((e) => [e.run, e.name])),
          checked: new Set(listed.filter((e) => e.isChecked === true).map((e) => e.run)),
          isComparing: this.comparing !== null});
      }
    }
    this.renderHeading();
    const hasFound = this.found.length > 0;
    if (hasFound !== this.hadFound) {
      this.hadFound = hasFound;
      this.onFoundChanged();
    }
  }

  /** The rows trained on the form's data: the found ones only of the form's search data. */
  private listed(): RowEntry[] {
    return this.rowEntries.filter((e) => e.key === this.key && (!e.isFound || e.searchKey === this.searchKey));
  }

  /** The shown row of [run], else of its model. */
  private listedRowOf(run: SessionRun): RowEntry | undefined {
    const listed = this.listed();
    return listed.find((e) => e.run === run) ?? listed.find((e) => isSameModel(e.run, run));
  }

  /** The names of the rows of [key], hidden ones too, but [except]'s. */
  private namesOf(key: string, except?: SessionRun): Set<string> {
    return new Set(this.rowEntries.filter((e) => e.key === key && e.run !== except).map((e) => e.name));
  }

  /** [base] when [taken] lacks it, else `<base> (k)` for the smallest k >= 1 not taken. */
  private static freeName(base: string, taken: ReadonlySet<string>): string {
    if (!taken.has(base))
      return base;
    let k = 1;
    while (taken.has(`${base} (${k})`))
      k++;
    return `${base} (${k})`;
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

  /** The heading's tooltip of [run]: [name] in bold and its kind, or {@link RunInfo.NO_SETTINGS}. */
  private static headingTooltip(run: SessionRun, name: string): HTMLElement {
    return richTooltip({title: name, main: [ui.divText(RunInfo.headKind(run) ?? RunInfo.NO_SETTINGS)],
      minor: []});
  }
}
