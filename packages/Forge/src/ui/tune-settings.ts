import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {defaultHyperparameters, defaultValuesOf, Engine, Hyperparameters, visibleHyperparametersOf}
  from '../engines/engine';
import {errorMessage} from '../forge-error';
import {ModelTask} from '../generated/db';
import {METRIC_DESCRIPTIONS, METRIC_LABELS, MetricId, metricOfLabel} from '../metrics/metrics';
import {isRecord} from '../preparation/preparation-options';
import {chosenOf, DEFAULT_BUDGET_SECONDS, defaultMetric, rangeProblem, SEARCH_METRICS, SearchChoice, SearchSpace,
  searchSpaceOf, SpaceDimension, TunedRange} from '../training/search';
import {LimitInputs, StoredLimit, TRIALS} from './limit-inputs';

export const MANUAL = 'Manual';
export const AUTO_TUNE = 'Auto-tune';
const DEFAULT_LIMIT: StoredLimit = {limit: TRIALS, minutes: DEFAULT_BUDGET_SECONDS / 60, trials: 50};
export const FIX_RANGE = 'Fix the highlighted range';
export const ALL_FIXED = 'All settings are fixed';
const CHOOSE_ONE = 'Choose at least one';
export type TuneStatus = 'Default' | 'Auto-tuned' | 'Customized';
export const CUSTOMIZED = 'Customized';
const PIN_TOOLTIP = 'Fix this value: the search does not change it';
const UNPIN_TOOLTIP = 'Search this setting in its range';
const SETTINGS_TOOLTIP = 'How the settings are chosen: by hand or by a search on this data';
const METRIC_TOOLTIP = 'Metric the search optimizes';
const FIXED_TOOLTIP = 'Fixed, can’t be tuned';
const HIDE_OPTIONS_TOOLTIP = 'Click to hide the search options.';

type Control = HTMLInputElement | HTMLSelectElement | HTMLButtonElement;

/** The search options of one Train view: a record per key (Tune's per method, Find best model's once). */
export type SearchStore = Map<string, object>;

/** The ⚙ of a search and the **Search options** block it shows or hides; [refresh] re-reads whether the options
 * differ from the defaults. */
export interface SearchOptions {
  gear: HTMLButtonElement;
  block: HTMLElement;
  isExpanded: () => boolean;
  setExpanded: (isExpanded: boolean) => void;
  refresh: () => void;
}

/** What the view's store keeps per method. */
interface StoredTune extends StoredLimit {
  mode: typeof MANUAL | typeof AUTO_TUNE;
  pinned: string[];
  ranges: {[name: string]: TunedRange};
  metric?: string;
}

/** A setting's row in **Search options**: its label, then on one line its value (a range, the choices, or the
 * setting's own value) and its pin, and the error line under them. */
export interface TuneRow {
  readonly property: DG.Property;
  /** The setting's input of Manual; [value] follows it both ways. */
  readonly own: DG.InputBase;
  readonly dim?: SpaceDimension;
  readonly label: HTMLElement;
  readonly line: HTMLElement;
  readonly from?: HTMLInputElement;
  readonly to?: HTMLInputElement;
  readonly choicesButton?: HTMLButtonElement;
  readonly choices?: HTMLInputElement[];
  readonly value: HTMLInputElement | HTMLSelectElement;
  readonly pin: HTMLButtonElement;
  readonly error: HTMLElement;
  isPinned: boolean;
}

/** A row with the parts a pin swaps (the range or choices, the own value with its box) and its problem as last
 * shown. */
interface Row extends TuneRow {
  readonly slot: HTMLElement;
  readonly tuned?: HTMLElement;
  readonly valueBox: HTMLElement;
  problem: string | null;
}

/** The data a tune ran on: the open table (compared by its `dart`), the target's and the features' names. */
export interface TuneContext {
  table: DG.DataFrame;
  target: string;
  features: string[];
}

/** What the settings ask of the Train view: the setting values, the form's data (undefined without a target), the
 * last tune of the method with its data ([isFound] when Find best model chose them), the call after a change of the
 * mode or the search (pins, ranges, metric, budget; [affectsRules] when the mode or a pin changed, which decide the
 * settings the method ignores), and the call after the user chose a mode. */
interface TuneHost {
  values: () => Hyperparameters;
  context: () => TuneContext | undefined;
  lastTuned: () => {values: Hyperparameters; context: TuneContext; isFound: boolean} | undefined;
  onChanged: (affectsRules: boolean) => void;
  /** The user chose a mode. */
  onModeChosen: () => void;
}

let gridCount = 0;

/** The method's **Settings** (Manual / Auto-tune) with the reset button (Manual) or the ⚙ (Auto-tune) in its options;
 * in Auto-tune the ⚙ shows or hides the **Search options** block (Metric, Limit and Max time or Max trials, then each
 * setting as a range, choices or its own value with a pin). Manual shows the settings' own inputs, which are the
 * view's. Both layouts are built once; the mode only shows one of them. The Search options grid is laid out by its own
 * grid (the user's decision: the platform form laid platform inputs out wrongly there), the limit's platform inputs in
 * its cells without their own labels; its label column follows the form's. Everything but the values is kept in the
 * view's store per method. */
export class TuneSettings {
  readonly root = ui.div([], 'forge-tune');
  readonly mode: DG.InputBase<string | null>;
  readonly resetButton: HTMLButtonElement;
  readonly grid = ui.div([], 'forge-tune-grid');
  readonly metric: HTMLSelectElement;
  /** Limit and Max time or Max trials. */
  readonly limit: LimitInputs;
  /** The subscriptions of the settings; the view drops them with the method. */
  readonly subs: rxjs.Subscription[] = [];
  /** The search space the method declares; undefined without one (Auto-tune is unavailable). */
  readonly space: SearchSpace | undefined;
  /** Why Auto-tune is unavailable: the method declares no search space, or a malformed one. */
  readonly noSpaceReason: string | undefined;
  private readonly engine: Engine;
  private readonly store: SearchStore;
  private readonly host: TuneHost;
  private readonly options: SearchOptions;
  private readonly autoItem: HTMLElement | undefined;
  private readonly rows = new Map<string, Row>();
  /** The default values as {@link status} compares them. */
  private readonly defaultsText: string | undefined;
  private inactive: ReadonlySet<string> = new Set();
  private task: ModelTask | undefined;
  private storedMetric: string | undefined;
  private isLocked = false;
  private isLoaded = false;
  private isResetting = false;
  /** {@link setManual} is switching the mode: no mode was chosen by the user. */
  private isSettingMode = false;

  constructor(engine: Engine, own: ReadonlyMap<string, DG.InputBase>, store: SearchStore, host: TuneHost) {
    this.engine = engine;
    this.store = store;
    this.host = host;
    const properties = visibleHyperparametersOf(engine);
    let space: SearchSpace | undefined;
    try {
      space = searchSpaceOf(engine, properties);
      this.noSpaceReason = space === undefined ? `${engine.name} declares no search space.` : undefined;
    } catch (e) {
      this.noSpaceReason = errorMessage(e);
    }
    this.space = space;
    const stored = TuneSettings.load(engine, space, properties, store);
    this.storedMetric = stored.metric;

    this.resetButton = TuneSettings.iconButton(ui.iconFA('undo'));
    this.resetButton.addEventListener('click', () => this.reset());
    ui.tooltip.bind(this.resetButton, () => this.resetButton.getAttribute('aria-label'));
    this.mode = ui.input.radio('Settings', {items: [MANUAL, AUTO_TUNE], value: stored.mode, nullable: false,
      onValueChanged: () => {
        const isChosen = !this.isSettingMode;
        if (isChosen && this.isAuto)
          this.options.setExpanded(false);
        this.showMode();
        this.save();
        this.host.onChanged(true);
        if (isChosen)
          this.host.onModeChosen();
      }});
    this.mode.root.classList.add('forge-inline-radio', 'forge-tune-mode');
    const isUnavailable = (option: HTMLElement) => option.textContent === AUTO_TUNE && this.noSpaceReason !== undefined;
    const options = LimitInputs.bindOptionTooltips(this.mode,
      (option) => isUnavailable(option) ? this.noSpaceReason! : SETTINGS_TOOLTIP);
    this.autoItem = options.find((item) => item.textContent === AUTO_TUNE);
    if (this.autoItem !== undefined && isUnavailable(this.autoItem))
      this.autoItem.classList.add('forge-tune-unavailable');
    ui.tooltip.bind(this.mode.captionLabel, SETTINGS_TOOLTIP);

    const metric = TuneSettings.metricRow(() => this.onSearchChanged());
    this.metric = metric.select;
    TuneSettings.setMetrics(this.metric, SEARCH_METRICS.classification, defaultMetric('classification'));
    this.limit = new LimitInputs(stored, DEFAULT_LIMIT, () => this.onSearchChanged());
    this.grid.append(metric.label, metric.cell, ...this.limit.elements);

    for (const property of properties) {
      const input = own.get(property.name);
      if (input !== undefined)
        this.rows.set(property.name, this.rowOf(property, input, stored));
    }
    this.defaultsText = this.textOf(defaultValuesOf(properties));

    this.options = TuneSettings.searchOptions(this.grid,
      `Click to show the options of the search for the best settings of ${engine.name}.`,
      () => this.customizedItems());
    this.mode.addOptions(ui.div([this.resetButton, this.gear], 'forge-tune-icons'));
    // A method without settings shows no Settings row at all.
    if (this.rows.size > 0) {
      this.root.append(this.mode.root, ...[...this.rows.values()].map((row) => row.own.root),
        this.options.block);
    }

    this.subs.push(TuneSettings.alignLabels(this.root, this.mode.captionLabel));
    this.showMode();
    this.updateMode();
    this.updateReset();
    this.isLoaded = true;
  }

  get isAuto(): boolean {
    return this.mode.value === AUTO_TUNE;
  }

  /** Auto-tune's ⚙: shows or hides Search options. */
  get gear(): HTMLButtonElement {
    return this.options.gear;
  }

  /** Search options is shown. */
  get isExpanded(): boolean {
    return this.options.isExpanded();
  }

  /** The platform inputs of the settings: the mode, Limit, Max time and Max trials. */
  get inputs(): DG.InputBase[] {
    return [this.mode, ...this.limit.inputs];
  }

  /** Every control of the settings but the platform inputs and the ⚙: the reset button, each row's fields, choices and
   * pin, and Metric. */
  get controls(): Control[] {
    return [this.resetButton, ...[...this.rows.values()].flatMap((row) => [...TuneSettings.fieldsOf(row), row.pin]),
      this.metric];
  }

  /** The settings the search chooses: those in the space and not pinned. */
  get tunedNames(): Set<string> {
    return new Set([...this.rows].filter(([, row]) => !row.isPinned).map(([name]) => name));
  }

  /** Auto-tuned when the values are the last tune's and the form's data is the tune's ({@link isSameContext}), unless
   * they are the method's defaults and a Tune (not Find best model) chose them; else Default for the defaults, else
   * Customized; the values compared as text over every setting. */
  get status(): TuneStatus {
    const tuned = this.tunedContext();
    const isTuned = tuned !== undefined && TuneSettings.isSameContext(tuned, this.host.context());
    return isTuned && (this.host.lastTuned()!.isFound || !this.isDefault) ? 'Auto-tuned' :
      this.isDefault ? 'Default' : CUSTOMIZED;
  }

  /** The values are the method's defaults. */
  private get isDefault(): boolean {
    return this.textOf(this.host.values()) === this.defaultsText;
  }

  /** The row of the setting [name] in Search options. */
  row(name: string): TuneRow | undefined {
    return this.rows.get(name);
  }

  /** Whether the method uses the setting [name] with the form's values. */
  isActive(name: string): boolean {
    return !this.inactive.has(name);
  }

  /** The settings the method ignores with the form's values: disabled, their ranges not checked. */
  setInactive(inactive: ReadonlySet<string>): void {
    if (inactive.size === this.inactive.size && [...inactive].every((name) => this.inactive.has(name)))
      return;
    this.inactive = inactive;
    this.updateControls();
    this.updateErrors();
  }

  /** Disables every control and the mode while the form is locked; the unlock gives each its own state back. */
  setLocked(isLocked: boolean): void {
    this.isLocked = isLocked;
    this.updateMode();
    this.updateControls();
  }

  /** Lists the metrics of [task], keeping the chosen one when it applies, else the remembered one, else the default. */
  setTask(task: ModelTask | undefined): void {
    if (task === undefined || task === this.task)
      return;
    this.task = TuneSettings.listMetrics(this.metric, this.task, task, this.storedMetric);
    this.options.refresh();
  }

  /** Switches the mode as the user would. */
  setMode(mode: typeof MANUAL | typeof AUTO_TUNE): void {
    if (this.mode.value !== mode)
      this.mode.value = mode;
  }

  /** Switches to Manual for a restore or a search's winner, without telling the view a mode was chosen. */
  setManual(): void {
    this.isSettingMode = true;
    try {
      this.setMode(MANUAL);
    } finally {
      this.isSettingMode = false;
    }
  }

  /** What differs from the defaults, for the ⚙: the metric, the limit, and each setting pinned, with fewer choices or
   * another range (as the search reads it, {@link rangeOf}). */
  customizedItems(): string[] {
    const items = TuneSettings.searchChanges(this.metricId, this.task, this.limit);
    for (const row of this.rows.values()) {
      const {dim} = row;
      const caption = row.own.caption;
      if (dim === undefined)
        continue;
      if (row.isPinned) {
        items.push(`${caption}: pinned`);
        continue;
      }
      const {choices, low, high} = TuneSettings.rangeOf(row);
      if (choices !== undefined) {
        if (choices.length !== (dim.choices ?? []).length)
          items.push(`${caption}: ${choices.map(String).join(', ')}`);
      } else if (low !== dim.low || high !== dim.high)
        items.push(`${caption}: ${row.from?.value}–${row.to?.value}`);
    }
    return items;
  }

  /** What differs from the defaults at the head of Search options: [metric] (the default is [task]'s) and [limit]. */
  static searchChanges(metric: MetricId, task: ModelTask | undefined, limit: LimitInputs): string[] {
    return [...(metric === defaultMetric(task ?? 'classification') ? [] : [`Metric: ${METRIC_LABELS[metric]}`]),
      ...limit.changes()];
  }

  /** The reset button's look: disabled at the defaults, its label naming the method. */
  private updateReset(): void {
    this.resetButton.setAttribute('aria-disabled', String(this.isDefault));
    this.resetButton.setAttribute('aria-label', this.resetText());
  }

  /** Why Tune cannot search: a tuned setting's range or choices (as the error lines show them), nothing to tune, or the
   * limit; null when it can. */
  problem(): string | null {
    const tuned = [...this.rows].filter(([name, row]) => !row.isPinned && !this.inactive.has(name));
    if (tuned.some(([, row]) => row.problem !== null))
      return FIX_RANGE;
    return tuned.length === 0 ? ALL_FIXED : this.limit.problem();
  }

  /** What the search is asked: the metric, the limit, the pinned settings and the tuned ones' ranges. */
  choice(): SearchChoice {
    const pinned: string[] = [];
    const ranges: {[name: string]: TunedRange} = {};
    for (const [name, row] of this.rows) {
      if (row.dim === undefined)
        continue;
      if (row.isPinned)
        pinned.push(name);
      else
        ranges[name] = TuneSettings.rangeOf(row);
    }
    return {metric: this.metricId, ...this.limit.limit(), space: {pinned, ranges}};
  }

  /** Pins or unpins [name], as a click on its pin does: its row shows its own value, or its range or choices. */
  togglePin(name: string): void {
    const row = this.rows.get(name);
    if (row === undefined || row.dim === undefined || this.isLocked)
      return;
    // The pin's tooltip changes with the click, and a hovered control leaving the document gets no mouseleave.
    ui.tooltip.hide();
    row.isPinned = !row.isPinned;
    TuneSettings.showPin(row);
    this.onSearchChanged(true);
  }

  /** Why the row of [name] cannot be searched as shown: its range or choices when tuned, its own value's validity
   * when pinned or fixed; null for a setting the method ignores. */
  rowProblem(name: string): string | null {
    const row = this.rows.get(name);
    if (row === undefined || this.inactive.has(name))
      return null;
    if (row.isPinned)
      return row.own.validity;
    if (row.choices !== undefined)
      return row.choices.some((c) => c.checked) ? null : CHOOSE_ONE;
    return rangeProblem(row.dim!, row.property, TuneSettings.numberOf(row.from!.value),
      TuneSettings.numberOf(row.to!.value));
  }

  /** The reset button's tooltip and label, naming the method. */
  private resetText(): string {
    return this.isDefault ? `${this.engine.name} settings are already default` :
      `Reset ${this.engine.name} settings to defaults`;
  }

  private get metricId(): MetricId {
    return TuneSettings.metricOf(this.metric, this.task);
  }

  /** [values] as {@link status} compares them: every setting's value as text. */
  private textOf(values: Hyperparameters | undefined): string | undefined {
    return values === undefined ? undefined : JSON.stringify([...this.rows.keys()].map((name) => String(values[name])));
  }

  /** The data of the method's last tune when the values are that tune's; undefined otherwise. */
  private tunedContext(): TuneContext | undefined {
    const tuned = this.host.lastTuned();
    return tuned !== undefined && this.textOf(this.host.values()) === this.textOf(tuned.values) ? tuned.context :
      undefined;
  }

  /** A pin, a range, the choices or the limit changed: saved, the errors shown, the ⚙ refreshed, the view told. */
  private onSearchChanged(affectsRules = false): void {
    this.updateErrors();
    this.save();
    this.options.refresh();
    this.host.onChanged(affectsRules);
  }

  /** Manual shows the settings' own inputs and the reset button; Auto-tune the ⚙ and the Search options block while
   * it is expanded. */
  private showMode(): void {
    const isAuto = this.isAuto;
    for (const row of this.rows.values())
      ui.setDisplay(row.own.root, !isAuto);
    ui.setDisplay(this.resetButton, !isAuto);
    ui.setDisplay(this.gear, isAuto);
    ui.setDisplay(this.options.block, isAuto && this.isExpanded);
    this.updateErrors();
  }

  /** The mode follows the lock; Auto-tune stays unavailable for a method without a space, whatever enabled the
   * radio. */
  private updateMode(): void {
    this.mode.enabled = !this.isLocked;
    const radio = this.autoItem?.querySelector('input');
    if (radio !== null && radio !== undefined && this.noSpaceReason !== undefined)
      radio.disabled = true;
  }

  private rowOf(property: DG.Property, own: DG.InputBase, stored: StoredTune): Row {
    const name = property.name;
    const dim = this.space?.find((d) => d.name === name);
    const caption = own.caption;
    const describe = (element: HTMLElement) => property.description ? ui.tooltip.bind(element, property.description) :
      element;
    const label = describe(ui.div([caption], 'forge-tune-label'));
    const pin = TuneSettings.iconButton(ui.iconFA('thumbtack'));
    pin.classList.add('forge-tune-pin');
    const error = ui.div([], 'forge-tune-err');
    error.setAttribute('role', 'alert');
    const {value, valueBox} = this.valueOf(own, property);
    describe(value);
    const slot = ui.div([], 'forge-tune-slot');
    const line = ui.div([slot, pin], 'forge-tune-row');
    this.grid.append(label, ui.div([line, error], 'forge-tune-cell'));
    const base = {property, own, label, line, value, pin, error, slot, valueBox, problem: null};
    if (dim === undefined) {
      slot.append(valueBox);
      pin.querySelector('i')?.classList.replace('fal', 'fas');
      pin.setAttribute('aria-disabled', 'true');
      pin.setAttribute('aria-pressed', 'true');
      pin.setAttribute('aria-label', `${caption}: ${FIXED_TOOLTIP}`);
      ui.tooltip.bind(pin, `${caption}: ${FIXED_TOOLTIP}`);
      return {...base, isPinned: true};
    }
    pin.addEventListener('click', () => this.togglePin(name));
    const range = stored.ranges[name];
    const isPinned = stored.pinned.includes(name);
    let row: Row;
    if (dim.type === 'categorical') {
      const chosen = (range?.choices ?? dim.choices!).map(String);
      const {box, button, checks} = this.choicesOf(caption, dim.choices!.map(String), chosen);
      for (const element of [button, ...checks.map((check) => check.parentElement!)])
        describe(element);
      row = {...base, dim, tuned: box, choicesButton: button, choices: checks, isPinned};
    } else {
      const from = TuneSettings.field(`${caption} from`, `${range?.low ?? dim.low}`);
      const to = TuneSettings.field(`${caption} to`, `${range?.high ?? dim.high}`);
      for (const field of [from, to]) {
        describe(field);
        field.addEventListener('input', () => this.onSearchChanged());
      }
      row = {...base, dim, tuned: ui.div([from, ui.span(['–'], 'forge-tune-hint'), to], 'forge-tune-range'), from, to,
        isPinned};
    }
    ui.tooltip.bind(pin, () => row.isPinned ? UNPIN_TOOLTIP : PIN_TOOLTIP);
    TuneSettings.showPin(row);
    return row;
  }

  /** The control of the setting's own value: a select for a choice, a checkbox for a yes/no, a field otherwise; it
   * sets [own] as typed and follows it, whoever changes it. */
  private valueOf(own: DG.InputBase, property: DG.Property):
    {value: HTMLInputElement | HTMLSelectElement; valueBox: HTMLElement} {
    const choices = property.choices ?? [];
    const isCheck = choices.length === 0 && property.propertyType === DG.TYPE.BOOL;
    let value: HTMLInputElement | HTMLSelectElement;
    let valueBox: HTMLElement;
    if (choices.length > 0) {
      const select: HTMLSelectElement = ui.element('select');
      select.append(...choices.map((c) => TuneSettings.option(c, c)));
      select.setAttribute('aria-label', own.caption);
      value = select;
      valueBox = TuneSettings.selectBox(select);
    } else if (isCheck) {
      const check: HTMLInputElement = ui.element('input');
      check.type = 'checkbox';
      check.setAttribute('aria-label', own.caption);
      value = check;
      valueBox = ui.div([check], 'forge-tune-check');
    } else {
      value = TuneSettings.field(own.caption, '');
      valueBox = value;
    }
    const show = () => {
      if (isCheck)
        (value as HTMLInputElement).checked = own.stringValue === 'true';
      else if (value.value !== (own.stringValue ?? ''))
        value.value = own.stringValue ?? '';
    };
    show();
    value.addEventListener(isCheck || choices.length > 0 ? 'change' : 'input', () => {
      own.stringValue = isCheck ? String((value as HTMLInputElement).checked) : value.value;
      // The input validates after it tells its listeners: the error line reads the validity once it is current.
      own.validate();
      this.updateErrors();
    });
    this.subs.push(own.onChanged.subscribe(() => {
      show();
      if (this.isResetting)
        return;
      this.updateErrors();
      this.updateReset();
    }));
    return {value, valueBox};
  }

  /** The choices of a tuned categorical setting: a field listing the checked ones that opens a list of checkboxes. */
  private choicesOf(caption: string, choices: string[], chosen: string[]):
    {box: HTMLElement; button: HTMLButtonElement; checks: HTMLInputElement[]} {
    const text = ui.span([], 'forge-tune-choices-text');
    const button: HTMLButtonElement = ui.element('button', 'forge-tune-choices-button');
    button.type = 'button';
    button.classList.add('forge-tune-control');
    button.setAttribute('aria-label', `${caption} choices`);
    button.setAttribute('aria-haspopup', 'true');
    button.append(text);
    const checks = choices.map((choice) => {
      const check: HTMLInputElement = ui.element('input');
      check.type = 'checkbox';
      check.checked = chosen.includes(choice);
      return check;
    });
    const list = ui.div(checks.map((check, i) => {
      const item = ui.element('label', 'forge-tune-choice');
      item.append(check, ui.span([choices[i]]));
      return item;
    }), 'forge-tune-choice-list');
    const box = ui.div([button, list], 'forge-tune-choices');
    const showText = () => {
      const checked = choices.filter((_, i) => checks[i].checked);
      text.textContent = checked.length > 0 ? checked.join(', ') : 'None';
    };
    const onOutside = (e: MouseEvent) => {
      if (!box.contains(e.target as Node))
        setOpen(false);
    };
    const setOpen = (isOpen: boolean) => {
      ui.setDisplay(list, isOpen);
      button.setAttribute('aria-expanded', String(isOpen));
      if (isOpen)
        document.addEventListener('mousedown', onOutside, true);
      else
        document.removeEventListener('mousedown', onOutside, true);
    };
    button.addEventListener('click', () => setOpen(list.style.display === 'none'));
    box.addEventListener('keydown', (e) => {
      if (e.key === 'Escape')
        setOpen(false);
    });
    for (const check of checks) {
      check.addEventListener('change', () => {
        showText();
        this.onSearchChanged();
      });
    }
    showText();
    setOpen(false);
    return {box, button, checks};
  }

  /** Each control's state: all disabled while locked; a setting the method ignores keeps only its pin. */
  private updateControls(): void {
    for (const [name, row] of this.rows) {
      const isOff = this.isLocked || this.inactive.has(name);
      for (const control of TuneSettings.fieldsOf(row))
        control.disabled = isOff;
      row.pin.disabled = this.isLocked;
    }
    for (const control of [this.resetButton, this.metric])
      control.disabled = this.isLocked;
    this.limit.setLocked(this.isLocked);
  }

  /** In Auto-tune, the error line of each row and of the limit; Search options opens on one. */
  private updateErrors(): void {
    if (!this.isAuto)
      return;
    let hasError = false;
    for (const [name, row] of this.rows) {
      row.problem = this.rowProblem(name);
      hasError ||= row.problem !== null;
      row.error.textContent = row.problem ?? '';
      ui.setDisplay(row.error, row.problem !== null);
      for (const field of [row.from, row.to, row.choicesButton, row.value])
        field?.setAttribute('aria-invalid', String(row.problem !== null));
    }
    hasError = !this.limit.validate() || hasError;
    if (hasError && !this.isExpanded)
      this.options.setExpanded(true);
  }

  /** Sets the settings to the method's defaults at once; the mode, pins, ranges, metric and limit stay. */
  private reset(): void {
    if (this.isDefault || this.isLocked)
      return;
    const defaults = defaultHyperparameters(this.engine);
    this.isResetting = true;
    try {
      for (const [name, row] of this.rows) {
        const value = defaults[name];
        if (value !== undefined && String(row.own.value) !== String(value))
          row.own.value = value;
      }
    } finally {
      this.isResetting = false;
    }
    this.updateErrors();
    this.updateReset();
  }

  private save(): void {
    if (this.isLoaded)
      this.store.set(this.engine.name, this.record());
  }

  /** What the store keeps: everything but the values. */
  private record(): StoredTune {
    const pinned: string[] = [];
    const ranges: {[name: string]: TunedRange} = {};
    for (const [name, row] of this.rows) {
      if (row.dim === undefined)
        continue;
      ranges[name] = TuneSettings.rangeOf(row);
      if (row.isPinned)
        pinned.push(name);
    }
    return {mode: this.isAuto ? AUTO_TUNE : MANUAL, pinned, ranges, metric: this.metricId, ...this.limit.stored()};
  }

  /** The record of [key] in [store]; empty when it is missing or malformed. */
  static storedRecord(store: SearchStore, key: string): {[key: string]: unknown} {
    const value: unknown = store.get(key);
    return isRecord(value) ? value : {};
  }

  /** The metric of [task] chosen in [select]; the task's default while none of its metrics is. */
  static metricOf(select: HTMLSelectElement, task: ModelTask | undefined): MetricId {
    const of = task ?? 'classification';
    return SEARCH_METRICS[of].find((id) => id === select.value) ?? defaultMetric(of);
  }

  /** Lists the metrics of [task] in [select] (after [previous]), keeping the chosen one when it applies, else
   * [stored], else the default; [task]. */
  static listMetrics(select: HTMLSelectElement, previous: ModelTask | undefined, task: ModelTask,
    stored: string | undefined): ModelTask {
    const chosen = previous === undefined ? undefined : TuneSettings.metricOf(select, previous);
    const ids = SEARCH_METRICS[task];
    TuneSettings.setMetrics(select, ids, ids.find((x) => x === chosen) ?? ids.find((x) => x === stored) ??
      defaultMetric(task));
    return task;
  }

  /** Runs [change] of [input] with its change events off: a programmatic set its owner must not hear. */
  static silently(input: DG.InputBase, change: () => void): void {
    input.notify = false;
    try {
      change();
    } finally {
      input.notify = true;
    }
  }

  /** The ⚙ of a search and its **Search options** block (the heading and [grid]), collapsed at first; a click on the ⚙
   * shows or hides the block. Its tooltip reads [showText] while they are hidden, else offers to hide them; while
   * [items] (what differs from the defaults) has any, the ⚙ is accented and the tooltip adds `Changed: <items>`. */
  static searchOptions(grid: HTMLElement, showText: string, items: () => string[]): SearchOptions {
    const block = ui.div([ui.h3('Search options', 'forge-search-heading'), grid],
      'forge-search-options forge-tune-auto');
    block.id = `forge-search-options-${gridCount++}`;
    const gear = TuneSettings.iconButton(ui.icons.settings(() => {}));
    gear.classList.add('forge-search-gear');
    gear.setAttribute('aria-controls', block.id);
    const isExpanded = () => gear.getAttribute('aria-expanded') === 'true';
    const lines = (list: string[]) => [
      isExpanded() ? HIDE_OPTIONS_TOOLTIP : showText,
      ...(list.length > 0 ? [`Changed: ${list.join('; ')}`] : [])];
    ui.tooltip.bind(gear, () => ui.divV(lines(items()).map((line) => ui.div(line))));
    const refresh = () => {
      const list = items();
      gear.classList.toggle('forge-search-customized', list.length > 0);
      gear.setAttribute('aria-label', lines(list).join(' '));
    };
    const setExpanded = (isShown: boolean) => {
      ui.setDisplay(block, isShown);
      gear.setAttribute('aria-expanded', String(isShown));
      refresh();
    };
    gear.addEventListener('click', () => setExpanded(!isExpanded()));
    setExpanded(false);
    return {gear, block, isExpanded, setExpanded, refresh};
  }

  /** The Metric row of Tune's or Find best model's Search options grid: its label and its cell with the select, which
   * calls [onChange]. */
  static metricRow(onChange: () => void): {label: HTMLElement; cell: HTMLElement; select: HTMLSelectElement} {
    const select: HTMLSelectElement = ui.element('select');
    select.setAttribute('aria-label', 'Metric');
    select.addEventListener('change', onChange);
    const label = ui.div(['Metric'], 'forge-tune-label');
    for (const element of [label, select])
      ui.tooltip.bind(element, METRIC_TOOLTIP);
    return {label, cell: TuneSettings.selectBox(select), select};
  }

  /** Lists the metrics [ids] in [select], [id] chosen. */
  static setMetrics(select: HTMLSelectElement, ids: MetricId[], id: MetricId): void {
    select.replaceChildren(...ids.map((x) => TuneSettings.option(x, METRIC_LABELS[x])));
    select.value = id;
  }

  /** Each metric option in [select] shows [description] of its metric on hover. */
  static describeMetricOptions(select: HTMLElement,
    description: (id: MetricId) => string = (id) => METRIC_DESCRIPTIONS[id]): void {
    for (const option of select.querySelectorAll('option')) {
      const id = metricOfLabel(option.textContent);
      if (id !== undefined)
        option.title = description(id);
    }
  }

  /** The label column of [root]'s grid is as wide as [label] of the form (the platform sets the labels' widths). */
  static alignLabels(root: HTMLElement, label: HTMLElement): rxjs.Subscription {
    return ui.onSizeChanged(label).subscribe(() => {
      const width = label.getBoundingClientRect().width;
      if (width > 0)
        root.style.setProperty('--forge-tune-label', `${width}px`);
    });
  }

  /** [row]'s slot shows its own value when pinned, else its range or choices; its pin shows the state. */
  private static showPin(row: Row): void {
    row.slot.replaceChildren(row.isPinned ? row.valueBox : row.tuned!);
    row.pin.classList.toggle('forge-tune-pinned', row.isPinned);
    row.pin.querySelector('i')?.classList.replace(row.isPinned ? 'fal' : 'fas', row.isPinned ? 'fas' : 'fal');
    row.pin.setAttribute('aria-pressed', String(row.isPinned));
    row.pin.setAttribute('aria-label', `${row.own.caption}: ` +
      (row.isPinned ? 'pinned, excluded from tuning' : 'will be tuned'));
  }

  /** The row's fields that set its value: the range, the choices and the own value. */
  private static fieldsOf(row: TuneRow): Control[] {
    return [row.from, row.to, row.choicesButton, ...row.choices ?? [], row.value]
      .filter((c): c is Control => c !== undefined);
  }

  /** Whether [a] and [b] are the same data: the same open table, target and set of features. */
  private static isSameContext(a: TuneContext, b: TuneContext | undefined): boolean {
    return b !== undefined && a.table.dart === b.table.dart && a.target === b.target &&
      a.features.length === b.features.length && a.features.every((name) => b.features.includes(name));
  }

  /** The number typed in a field; null when it is empty. */
  private static numberOf(text: string): number | null {
    return text.trim() === '' ? null : Number(text);
  }

  private static rangeOf(row: TuneRow): TunedRange {
    if (row.choices !== undefined)
      return {choices: row.dim!.choices!.filter((_, i) => row.choices![i].checked)};
    return {low: TuneSettings.numberOf(row.from!.value) ?? undefined,
      high: TuneSettings.numberOf(row.to!.value) ?? undefined};
  }

  private static field(ariaLabel: string, value: string): HTMLInputElement {
    const field: HTMLInputElement = ui.element('input', 'forge-tune-field');
    field.type = 'text';
    field.classList.add('forge-tune-control');
    field.value = value;
    field.setAttribute('aria-label', ariaLabel);
    return field;
  }

  /** [select] as the platform's choice input draws it (`ui-input-editor`), in a box that fills its cell. */
  private static selectBox(select: HTMLSelectElement): HTMLElement {
    select.classList.add('ui-input-editor', 'forge-tune-control');
    return ui.div([select], 'forge-tune-select');
  }

  private static option(value: string, text: string): HTMLOptionElement {
    const option: HTMLOptionElement = ui.element('option');
    option.value = value;
    option.textContent = text;
    return option;
  }

  private static iconButton(icon: HTMLElement): HTMLButtonElement {
    const button: HTMLButtonElement = ui.element('button', 'forge-tune-icon');
    button.type = 'button';
    button.append(icon);
    return button;
  }

  /** The settings of [engine] kept in [store], each item checked against its space and settings ([properties]): a
   * malformed or stale item (a setting no longer in the space, a range outside its min and max, a mode the method
   * cannot have) falls back to its default; the limit as {@link LimitInputs.load} reads it. */
  static load(engine: Engine, space: SearchSpace | undefined, properties: DG.Property[], store: SearchStore):
    StoredTune {
    const value = TuneSettings.storedRecord(store, engine.name);
    const names = (space ?? []).map((d) => d.name);
    const ranges: {[name: string]: TunedRange} = {};
    const storedRanges = isRecord(value.ranges) ? value.ranges : {};
    for (const dim of space ?? []) {
      const range = storedRanges[dim.name];
      const property = properties.find((p) => p.name === dim.name);
      if (!isRecord(range) || property === undefined)
        continue;
      if (dim.type === 'categorical') {
        const chosen = Array.isArray(range.choices) ? chosenOf(dim, range.choices) : [];
        if (chosen.length > 0)
          ranges[dim.name] = {choices: chosen};
      } else if (typeof range.low === 'number' && typeof range.high === 'number' &&
        rangeProblem(dim, property, range.low, range.high) === null)
        ranges[dim.name] = {low: range.low, high: range.high};
    }
    return {mode: value.mode === AUTO_TUNE && space !== undefined && properties.length > 0 ? AUTO_TUNE : MANUAL,
      pinned: Array.isArray(value.pinned) ? names.filter((name) => (value.pinned as unknown[]).includes(name)) : [],
      ranges, metric: typeof value.metric === 'string' ? value.metric : undefined,
      ...LimitInputs.load(value, DEFAULT_LIMIT)};
  }
}
