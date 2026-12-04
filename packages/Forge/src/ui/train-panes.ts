import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {qualityText} from '../metrics/quality';
import {isRecord} from '../preparation/preparation-options';
import {MethodSetting, ModelCards} from './model-cards';
import {modelIcon} from './model-panes';
import {reportError} from './report-error';
import {PANEL_TEXTS, wrongPredictionsGrid, WrongPredictionsState} from './results-viewers';
import {RunsPanel, SessionRun} from './runs-panel';

const TRAIN_PANES_TYPE = 'forge.train.panes';
const HANDLER_NAME = 'Forge Train view handler';
const SETTINGS_TEXTS: [title: string, tooltip: string] = ['Method settings',
  'The settings the shown model was trained with; hover one for its meaning.'];
const RUNS_TEXTS: [title: string, tooltip: string] = ['Training runs',
  'The trainings of this view, newest first; click one to set its inputs again.'];
const NO_RUNS = 'No trainings yet.';
const NO_RESULT = 'No model is shown.';
const CLOSED = 'The Train view is closed.';
const MAX_WRONG_ROWS = 5;

/** What the panes show of their Train view. */
export interface TrainPanesSource {
  /** `<Method>: <table>` while a model is shown, else `<table>`. */
  title: () => string;
  runsPanel: RunsPanel;
  wrongPredictions: () => WrongPredictionsState;
  /** The **Training runs** row of the model the results show; undefined while none is shown or it has no row. */
  shownRun: () => SessionRun | undefined;
}

/** The elements of the newest render that later changes refill. */
interface Rendered {
  title: HTMLElement;
  status: HTMLElement;
  settings: HTMLElement;
  /** The **Method settings** pane, hidden while the shown model has no settings or no model is shown. */
  settingsPane: HTMLElement;
  runs: HTMLElement;
  wrong: HTMLElement;
  /** The **Wrong predictions** pane, hidden for a regression. */
  wrongPane: HTMLElement;
}

/** What **Wrong predictions** has to show; a regression has no such pane. */
type WrongPaneState = Exclude<WrongPredictionsState, {kind: 'regression'}>;

/** The context panel of a Train view: the title, the shown model's quality under it as its card shows it, **Method
 * settings**, **Wrong predictions** and **Training runs**. It keeps data only: the panel kills its widgets on every
 * change of the current object, so each render builds new grids, and changes refill the newest render's hosts while
 * they are in the document. */
export class TrainPanes {
  readonly kind = TRAIN_PANES_TYPE;
  /** The grid of the newest **Training runs**; null without one. */
  runsGrid: DG.Grid | null = null;
  /** The grid of the newest **Wrong predictions**; null without one. */
  wrongGrid: DG.Grid | null = null;
  private rendered: Rendered | null = null;
  private wrongLine: HTMLElement | null = null;
  /** The run whose quality the newest header shows; null before the header is filled. */
  private headerRun: SessionRun | undefined | null = null;
  /** The run whose settings the newest **Method settings** lists; null before it is filled. */
  private settingsRun: SessionRun | undefined | null = null;

  /** [source] is dropped on {@link close}: a closed view's panes keep nothing of it. */
  constructor(private source: TrainPanesSource | null) {}

  get isClosed(): boolean {
    return this.source === null;
  }

  caption(): string {
    return this.source?.title() ?? '';
  }

  /** The line of the newest **Wrong predictions**; null without one. */
  get wrongText(): string | null {
    return this.wrongLine?.textContent ?? null;
  }

  /** The newest title; null before a render. */
  get titleText(): string | null {
    return this.rendered?.title.textContent ?? null;
  }

  /** The quality state under the newest title; null without one. */
  get statusState(): string | null {
    return this.rendered?.status.querySelector<HTMLElement>('[data-forge-quality]')?.dataset.forgeQuality ?? null;
  }

  /** The quality's text under the newest title's state; null without one. */
  get statusText(): string | null {
    return this.rendered?.status.querySelector('.forge-train-status-text')?.textContent ?? null;
  }

  /** Whether the newest render shows **Wrong predictions** (not for a regression); null before a render. */
  get hasWrongPane(): boolean | null {
    return TrainPanes.isShown(this.rendered?.wrongPane);
  }

  /** Whether the newest render shows **Method settings**; null before a render. */
  get hasSettingsPane(): boolean | null {
    return TrainPanes.isShown(this.rendered?.settingsPane);
  }

  /** The newest **Method settings**: `<caption> <value>` per setting; none while it is empty. */
  get settingsLines(): string[] {
    const table = this.rendered?.settings.querySelector('table');
    return table ? Array.from(table.rows, (row) => Array.from(row.cells, (cell) => cell.textContent ?? '').join(' ')) :
      [];
  }

  /** The line of **Wrong predictions** for [state]: under the grid for wrong rows, else the pane's only line. */
  static wrongLineOf(state: WrongPaneState): string {
    if (state.kind === 'none')
      return NO_RESULT;
    const count = state.kind === 'rows' ? state.mismatches.frame.filter.trueCount : 0;
    return `${count === 0 ? 'No' : count} wrong prediction${count === 1 ? '' : 's'} on the training rows.`;
  }

  /** The accordion: the title with the model icon and the quality under it, both in the accordion's title area, then
   * the three panes, **Method settings** folded and the other two open the first time, kept in the accordion. */
  render(): HTMLElement {
    const source = this.source;
    if (source === null)
      return ui.divText(CLOSED);
    // The panes' roots replace the placeholders once the panes are added; a pane fills itself only when expanded.
    const rendered: Rendered = {title: ui.label(''), status: ui.divV([], 'forge-train-status'), settings: ui.divV([]),
      settingsPane: ui.div([]), runs: ui.divV([], 'forge-pane-fill'), wrong: ui.divV([], 'forge-pane-fill'),
      wrongPane: ui.div([])};
    this.reset(rendered);
    this.fillHeader(rendered, source);
    const accordion = ui.accordion(TRAIN_PANES_TYPE);
    accordion.addTitle(ui.divV([ui.span([modelIcon(), rendered.title]), rendered.status]));
    const settingsPane = accordion.addPane(SETTINGS_TEXTS[0], () => {
      this.fillSettings(rendered.settings, source.shownRun());
      return rendered.settings;
    }, {expanded: false, allowDragOut: false});
    rendered.settingsPane = settingsPane.root;
    const options = {expanded: true, allowDragOut: false};
    const [wrongTitle, wrongTooltip] = PANEL_TEXTS.wrongPredictions;
    const wrongPane = accordion.addPane(wrongTitle, () => {
      const state = source.wrongPredictions();
      if (state.kind !== 'regression')
        this.fillWrong(rendered.wrong, state);
      return rendered.wrong;
    }, options);
    rendered.wrongPane = wrongPane.root;
    TrainPanes.showPanes(rendered, source.shownRun(), source.wrongPredictions());
    const runsPane = accordion.addPane(RUNS_TEXTS[0], () => {
      this.fillRuns(rendered.runs, source);
      return rendered.runs;
    }, options);
    TrainPanes.bindHeaderTooltip(settingsPane, SETTINGS_TEXTS[1]);
    TrainPanes.bindHeaderTooltip(wrongPane, wrongTooltip);
    TrainPanes.bindHeaderTooltip(runsPane, RUNS_TEXTS[1]);
    return accordion.root;
  }

  /** The newest render follows the view: the title and the quality, then each pane in the document whose grid is not
   * over the frame it should show now (a frame that refills in place keeps its grid, and only the Wrong predictions
   * line is set again). */
  refresh(): void {
    const {rendered, source} = this;
    if (rendered === null || source === null)
      return;
    try {
      this.fillHeader(rendered, source);
      const run = source.shownRun();
      const state = source.wrongPredictions();
      TrainPanes.showPanes(rendered, run, state);
      if (rendered.settings.isConnected && run !== this.settingsRun)
        this.fillSettings(rendered.settings, run);
      if (rendered.runs.isConnected && !TrainPanes.isOver(this.runsGrid, source.runsPanel.frame))
        this.fillRuns(rendered.runs, source);
      if (state.kind === 'regression' || !rendered.wrong.isConnected)
        return;
      if (TrainPanes.isOver(this.wrongGrid, state.kind === 'rows' ? state.mismatches.frame : null) &&
        this.wrongLine !== null)
        this.wrongLine.textContent = TrainPanes.wrongLineOf(state);
      else
        this.fillWrong(rendered.wrong, state);
    } catch (e) {
      reportError(e);
    }
  }

  /** The view is closed: a render says so, and nothing is refilled. */
  close(): void {
    this.source = null;
    this.reset(null);
  }

  /** The newest render is [rendered], with nothing filled yet. */
  private reset(rendered: Rendered | null): void {
    this.rendered = rendered;
    this.runsGrid = null;
    this.wrongGrid = null;
    this.wrongLine = null;
    this.headerRun = null;
    this.settingsRun = null;
  }

  /** The title, and under it the shown run's quality as its card shows it: the state (`ModelCards.statusOf`), then
   * its text; nothing without a quality, and nothing rebuilt for the run it shows already. */
  private fillHeader({title, status}: Rendered, source: TrainPanesSource): void {
    title.textContent = source.title();
    const run = source.shownRun();
    if (run === this.headerRun)
      return;
    this.headerRun = run;
    ui.empty(status);
    const quality = run === undefined ? undefined : ModelCards.qualityOfRun(run);
    if (quality !== undefined)
      status.append(ModelCards.statusOf(quality), ui.divText(qualityText(quality), 'forge-train-status-text'));
    ui.setDisplay(status, quality !== undefined);
  }

  /** [run]'s settings; nothing without settings. */
  private fillSettings(host: HTMLElement, run: SessionRun | undefined): void {
    ui.empty(host);
    this.settingsRun = run;
    const settings = run === undefined ? [] : ModelCards.settingsOf(run);
    if (settings.length > 0)
      host.append(TrainPanes.settingsTable(settings));
  }

  /** [settings] as a name-value table, one pair a row, each name and value with its description as the tooltip. */
  static settingsTable(settings: MethodSetting[]): HTMLTableElement {
    const described = (setting: MethodSetting, text: string) => {
      const element = ui.span([text]);
      if (setting.description !== '')
        ui.tooltip.bind(element, setting.description);
      return element;
    };
    const table = ui.table(settings, (s) => [described(s, s.caption), described(s, s.value)]);
    table.classList.add('forge-settings-table');
    return table;
  }

  /** **Method settings** while the shown model has settings, **Wrong predictions** but for a regression. */
  private static showPanes(rendered: Rendered, run: SessionRun | undefined, state: WrongPredictionsState): void {
    ui.setDisplay(rendered.settingsPane, ModelCards.hasSettings(run));
    ui.setDisplay(rendered.wrongPane, state.kind !== 'regression');
  }

  private static isShown(pane: HTMLElement | undefined): boolean | null {
    return pane === undefined ? null : pane.style.display !== 'none';
  }

  private fillRuns(host: HTMLElement, source: TrainPanesSource): void {
    ui.empty(host);
    this.runsGrid = source.runsPanel.grid();
    host.append(this.runsGrid === null ? ui.divText(NO_RUNS) : this.runsGrid.root);
  }

  private fillWrong(host: HTMLElement, state: WrongPaneState): void {
    ui.empty(host);
    this.wrongGrid = null;
    this.wrongLine = ui.divText(TrainPanes.wrongLineOf(state));
    if (state.kind === 'rows') {
      const grid = wrongPredictionsGrid(state.mismatches, MAX_WRONG_ROWS);
      grid.props.allowChangeCurrentObject = false;
      this.wrongGrid = grid;
      host.append(grid.root);
    }
    host.append(this.wrongLine);
  }

  /** [grid] shows [frame]: both none, or the grid over that frame. */
  private static isOver(grid: DG.Grid | null, frame: DG.DataFrame | null): boolean {
    return grid === null || frame === null ? grid === null && frame === null : grid.dataFrame.dart === frame.dart;
  }

  private static bindHeaderTooltip(pane: DG.AccordionPane, text: string): void {
    const header = pane.root.querySelector('.d4-accordion-pane-header');
    if (header instanceof HTMLElement)
      ui.tooltip.bind(header, text);
  }
}

/** Shows a {@link TrainPanes} in the context panel. */
export class TrainPanesHandler extends DG.ObjectHandler<TrainPanes> {
  get type(): string {
    return TRAIN_PANES_TYPE;
  }

  get name(): string {
    return HANDLER_NAME;
  }

  /** Registers the handler once per page, unless [registered] (the handlers' names) has it already. */
  static registerOnce(registered: string[]): void {
    if (!registered.includes(HANDLER_NAME))
      DG.ObjectHandler.register(new TrainPanesHandler());
  }

  // By its kind, not its class: the package-test bundle builds panes of its own copy of the class.
  isApplicable(x: unknown): boolean {
    return isRecord(x) && x.kind === TRAIN_PANES_TYPE && typeof x.render === 'function';
  }

  getCaption(x: TrainPanes): string {
    return x.caption();
  }

  renderProperties(x: TrainPanes): HTMLElement {
    return x.render();
  }
}
