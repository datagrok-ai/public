import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {Engine, isServerEngine} from '../engines/engine';
import {ModelTask} from '../generated/db';
import {METRIC_LABELS, MetricId} from '../metrics/metrics';
import {isRecord} from '../preparation/preparation-options';
import {DEFAULT_BUDGET_SECONDS, defaultMetric, defaultUncheckReason, exclusionOf, isQuickLimit, isQuickMethod,
  MethodProbabilities, probabilitiesOf, SEARCH_METRICS, SearchChoice} from '../training/search';
import {LimitInputs, StoredLimit, TRIALS} from './limit-inputs';
import {SearchOptions, SearchStore, TuneSettings} from './tune-settings';

/** The key of Find best model's settings in the view's {@link SearchStore}. */
export const FIND_KEY = 'Find best';
const DEFAULT_LIMIT: StoredLimit = {limit: TRIALS, minutes: DEFAULT_BUDGET_SECONDS / 60, trials: 100};
const NO_METHOD_CHECKED = 'Check at least one method';
const NO_PROBABILITY_METHOD = 'No checked method gives class probabilities';
const SERVER_TOOLTIP = 'Runs on the server; not searched in the browser';
const METHODS_TOOLTIP = 'The methods to try. The recommended ones are checked.';

/** A method of the Candidates list: whether it retrains live on the data and runs on the server, and its
 * probabilities. */
export interface MethodEntry { name: string; isLive: boolean; isServer: boolean; probabilities: MethodProbabilities }

/** What the view's store keeps: the metric, the limit and the user's method toggles. */
interface StoredFind extends StoredLimit {
  metric?: string;
  overrides: {[name: string]: boolean};
}

/** The Find best model block while **Method** is Auto: the ⚙ in Method's options shows or hides its **Search options**
 * (Metric, Limit, Max time or Max trials, and Candidates: the browser methods that can learn from the data, cheapest
 * first; a server method, one without class probabilities while Predict probability is on, or one without them under a
 * probability metric is not listed, its reason in the label's tooltip; a slow one, or a method whose probabilities are
 * a train input (SVM) on a classifier, unchecked unless the time limit is above a minute; SVM unchecked on a table of
 * more than 1000 rows at any limit). The search always uses these inputs and shares the limit equally between the
 * methods. They start at the task's default metric, 100 trials and the default checks; the metric, the limit and the
 * user's method toggles are kept in the view's store, so a rebuilt block (a Table change) gets them back and a new
 * Train view starts from the defaults. */
export class FindSettings {
  readonly root = ui.div([], 'forge-find');
  readonly grid = ui.div([], 'forge-tune-grid');
  readonly metric: HTMLSelectElement;
  /** Limit and Max time or Max trials. */
  readonly limit: LimitInputs;
  readonly candidates: DG.MultiChoiceInput<string>;
  readonly candidatesLabel: HTMLElement;
  /** The subscriptions of the block; the view drops them with the form. */
  readonly subs: rxjs.Subscription[] = [];
  private readonly store: SearchStore;
  private readonly host: {onChanged: () => void};
  private readonly options: SearchOptions;
  private entries: MethodEntry[] = [];
  private readonly overrides: {[name: string]: boolean};
  private task: ModelTask | undefined;
  private readonly storedMetric: string | undefined;
  /** Whether the limit was quick at the last listing ({@link isQuickLimit}): the methods' default checks follow it. */
  private isQuick = true;
  private predictProbability = false;
  private rowCount = 0;
  private isLocked = false;
  private isLoaded = false;
  private isRebuilding = false;

  /** The ⚙ goes into the options of [methodInput], whose label the grid's label column follows; the values come from
   * [store]; [host] is told of every change of the methods, the metric or the budget. */
  constructor(methodInput: DG.InputBase, store: SearchStore, host: {onChanged: () => void}) {
    this.store = store;
    this.host = host;
    const stored = FindSettings.load(store);
    this.storedMetric = stored.metric;
    this.overrides = {...stored.overrides};
    // The metric decides which methods are listed.
    const metric = TuneSettings.metricRow(() => {
      this.rebuild();
      this.onSearchChanged();
    });
    this.metric = metric.select;
    TuneSettings.setMetrics(this.metric, SEARCH_METRICS.classification, defaultMetric('classification'));
    this.candidates = ui.input.multiChoice<string>('Candidates', {items: [], value: [],
      onValueChanged: () => this.onMethodsChanged()});
    this.limit = new LimitInputs(stored, DEFAULT_LIMIT, () => this.onLimitChanged(),
      (trials) => this.trialsProblem(trials));
    this.candidates.root.classList.add('forge-tune-input', 'forge-find-candidates');
    this.candidatesLabel = ui.div(['Candidates'], 'forge-tune-label');
    ui.tooltip.bind(this.candidatesLabel, () => this.candidatesTooltip());
    this.grid.append(metric.label, metric.cell, ...this.limit.elements, this.candidatesLabel,
      ui.div([this.candidates.root], 'forge-tune-cell'));
    this.options = TuneSettings.searchOptions(this.grid,
      'Click to show the options of the search for the best model.', () => this.customizedItems());
    methodInput.addOptions(this.gear);
    methodInput.root.classList.add('forge-method-input');
    this.root.append(this.options.block);
    this.subs.push(TuneSettings.alignLabels(this.root, methodInput.captionLabel));
    this.rebuild();
    this.updateErrors();
    this.isLoaded = true;
  }

  /** The platform inputs of the block: Limit, Max time, Max trials and Candidates. */
  get inputs(): DG.InputBase[] {
    return [...this.limit.inputs, this.candidates];
  }

  /** The ⚙ in Method's options: shows or hides Search options. */
  get gear(): HTMLButtonElement {
    return this.options.gear;
  }

  /** Search options is shown. */
  get isExpanded(): boolean {
    return this.options.isExpanded();
  }

  /** The checked methods, in the list's order. */
  get checkedMethods(): string[] {
    const checked = this.candidates.value ?? [];
    return this.candidates.items.filter((name) => checked.includes(name));
  }

  /** Why Predict probability cannot be used: no checked method gives class probabilities; null while one does, while
   * none is checked (Find is blocked by that) or while the list is not known yet. */
  get probabilityReason(): string | null {
    const checked = this.checkedMethods;
    return this.entries.length === 0 || checked.length === 0 || this.entries.some((e) => e.probabilities !== 'none' &&
      checked.includes(e.name)) ? null : NO_PROBABILITY_METHOD;
  }

  /** Shows or hides Search options. */
  setExpanded(isExpanded: boolean): void {
    this.options.setExpanded(isExpanded);
  }

  /** Lists [entries]: the browser methods, cheapest first, then the server ones. */
  setMethods(entries: MethodEntry[]): void {
    this.entries = entries;
    this.rebuild();
    this.updateErrors();
  }

  /** Predict probability is [on]: the methods it keeps out, and the defaults, follow. */
  setPredictProbability(on: boolean): void {
    if (on === this.predictProbability)
      return;
    this.predictProbability = on;
    this.rebuild();
    this.updateErrors();
  }

  /** The table has [rowCount] rows: the default checks follow it ({@link defaultUncheckReason}). */
  setRowCount(rowCount: number): void {
    if (rowCount === this.rowCount)
      return;
    this.rowCount = rowCount;
    this.rebuild();
    this.updateErrors();
  }

  /** Lists the metrics of [task], keeping the chosen one when it applies, else the kept one, else the default. */
  setTask(task: ModelTask | undefined): void {
    if (task === undefined || task === this.task)
      return;
    this.task = TuneSettings.listMetrics(this.metric, this.task, task, this.storedMetric);
    this.rebuild();
    this.onSearchChanged();
  }

  /** Disables the inputs and Metric while the form is locked; the ⚙, in Method's options, is locked with that input. */
  setLocked(isLocked: boolean): void {
    this.isLocked = isLocked;
    this.candidates.enabled = !isLocked;
    this.limit.setLocked(isLocked);
    this.metric.disabled = isLocked;
  }

  /** Why Find cannot search: no method checked, or the limit; null when it can. */
  problem(): string | null {
    return this.checkedMethods.length === 0 ? NO_METHOD_CHECKED : this.limit.problem();
  }

  /** What the search is asked: the metric, an equal split, the limit and the checked methods. */
  choice(): SearchChoice {
    return {metric: this.metricId, strategy: 'equal', ...this.limit.limit(), methods: this.checkedMethods};
  }

  /** What differs from the defaults, for the ⚙: the metric, the limit, and the checked methods while a check differs
   * from its default. */
  customizedItems(): string[] {
    const items = TuneSettings.searchChanges(this.metricId, this.task, this.limit);
    const listed = this.candidates.items;
    if (Object.keys(this.overrides).some((name) => listed.includes(name))) {
      const checked = this.candidates.value ?? [];
      const names = listed.filter((name) => checked.includes(name));
      items.push(`Candidates: ${names.length > 0 ? names.join(', ') : 'none'}`);
    }
    return items;
  }

  /** The list entry of [engine], which retrains live on the data when [isLive]. */
  static entryOf(engine: Engine, isLive: boolean): MethodEntry {
    return {name: engine.name, isLive, isServer: isServerEngine(engine), probabilities: probabilitiesOf(engine)};
  }

  /** Candidates again: the entries that can take part, each checked by the user's toggle, else by its default. */
  private rebuild(): void {
    this.isQuick = this.isQuickNow;
    const listed = this.entries.filter((e) => this.reasonOf(e) === null);
    this.isRebuilding = true;
    try {
      // Cleared first: the platform keeps a checked item that is no longer listed.
      this.candidates.value = [];
      this.candidates.items = listed.map((e) => e.name);
      this.candidates.value = listed.filter((e) => this.overrides[e.name] ?? this.defaultCheck(e)).map((e) => e.name);
    } finally {
      this.isRebuilding = false;
    }
    // The new checkboxes do not know of the lock.
    if (this.isLocked) {
      for (const check of Array.from(this.candidates.root.querySelectorAll('input')))
        check.disabled = true;
    }
    this.options.refresh();
  }

  /** The tooltip of the Candidates label: what the list is, then why each unlisted method is not listed. */
  private candidatesTooltip(): HTMLElement {
    const reasons = this.entries.map((e) => this.reasonOf(e)).filter((r): r is string => r !== null);
    const unchecked = this.entries.filter((e) => this.reasonOf(e) === null)
      .map((e) => defaultUncheckReason(e.name, this.rowCount)).filter((r): r is string => r !== null);
    return ui.divV([METHODS_TOOLTIP, ...reasons.map((r) => `Not listed: ${r}`), ...unchecked]
      .map((text) => ui.divText(text)));
  }

  /** Why [entry] cannot take part: it runs on the server, or it gives no class probabilities while Predict
   * probability is on or the metric needs them; null when it can. */
  private reasonOf(entry: MethodEntry): string | null {
    if (entry.isServer)
      return `${entry.name}: ${SERVER_TOOLTIP}`;
    const metric = this.metricId;
    const exclusion = exclusionOf(entry.probabilities, this.predictProbability, metric);
    return exclusion === 'predictProbability' ? `${entry.name} gives no class probabilities` :
      exclusion === 'metric' ? `${entry.name} gives no class probabilities, which ${METRIC_LABELS[metric]} needs` :
        null;
  }

  /** Checked above the quick limit; at it, only a quick method ({@link isQuickMethod}); never one
   * {@link defaultUncheckReason} names. */
  private defaultCheck(entry: MethodEntry): boolean {
    return defaultUncheckReason(entry.name, this.rowCount) === null &&
      (!this.isQuick || isQuickMethod(entry.isLive, entry.probabilities, this.task === 'classification'));
  }

  /** Whether the limit is quick now: a trial limit, or a time limit of at most {@link QUICK_BUDGET_SECONDS}. */
  private get isQuickNow(): boolean {
    const limit = this.limit.limit();
    return isQuickLimit('budgetSeconds' in limit ? limit.budgetSeconds : undefined);
  }

  /** The limit changed: Candidates again only when it became quick or stopped being quick. */
  private onLimitChanged(): void {
    if (this.isQuickNow !== this.isQuick)
      this.rebuild();
    this.onSearchChanged();
  }

  /** A method was toggled: a toggle against its default is kept as the user's, one back to it is forgotten. */
  private onMethodsChanged(): void {
    if (this.isRebuilding)
      return;
    const checked = this.checkedMethods;
    for (const entry of this.entries) {
      if (this.reasonOf(entry) !== null)
        continue;
      const isChecked = checked.includes(entry.name);
      if (isChecked !== this.defaultCheck(entry))
        this.overrides[entry.name] = isChecked;
      else
        delete this.overrides[entry.name];
    }
    this.onSearchChanged();
  }

  /** Saved, the error line shown, the ⚙ refreshed, the host told; nothing while the block is being built. */
  private onSearchChanged(): void {
    if (!this.isLoaded)
      return;
    this.updateErrors();
    this.save();
    this.options.refresh();
    this.host.onChanged();
  }

  /** The limit validated; Search options opens on its error. */
  private updateErrors(): void {
    if (!this.limit.validate() && !this.isExpanded)
      this.options.setExpanded(true);
  }

  /** An equal split needs a trial per checked method. */
  private trialsProblem(trials: number): string | null {
    const checked = this.checkedMethods.length;
    return trials < checked ? `At least one trial per checked method: ${checked}` : null;
  }

  private get metricId(): MetricId {
    return TuneSettings.metricOf(this.metric, this.task);
  }

  private save(): void {
    if (this.isLoaded)
      this.store.set(FIND_KEY, this.record());
  }

  private record(): StoredFind {
    return {metric: this.metricId, ...this.limit.stored(), overrides: {...this.overrides}};
  }

  /** The settings kept in [store], each item checked: a malformed or stale one falls back to its default; the limit as
   * {@link LimitInputs.load} reads it; of the method toggles only the yes/no ones. */
  static load(store: SearchStore): StoredFind {
    const value = TuneSettings.storedRecord(store, FIND_KEY);
    const {metric} = value;
    const overrides: {[name: string]: boolean} = {};
    for (const [name, isChecked] of Object.entries(isRecord(value.overrides) ? value.overrides : {})) {
      if (typeof isChecked === 'boolean')
        overrides[name] = isChecked;
    }
    return {metric: typeof metric === 'string' ? metric : undefined, overrides,
      ...LimitInputs.load(value, DEFAULT_LIMIT)};
  }
}
