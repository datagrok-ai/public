// UI for solving initial value problem for ordinary differential equations

import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import type {EditorView} from 'codemirror';
import type {EditorState} from '@codemirror/state';
import {SensitivityAnalysisView} from '@datagrok-libraries/compute-utils/function-views/src/sensitivity-analysis-view';
import {FittingView} from '@datagrok-libraries/compute-utils/function-views/src/fitting-view';
import {getFormatted} from '@datagrok-libraries/compute-utils/function-views/src/shared/lookup-tools';
import {getIvp2WebWorker, getPipelineCreator, getInputVector, applyPipeline, getOutputNames} from 'diff-grok';

import {CONTROL_EXPR, LOOP, MAX_LINE_CHART} from './constants';
import {TEMPLATES, DEMO_TEMPLATE} from './templates';
import {USE_CASES} from './use-cases';

import {HINT, TITLE, LINK, HOT_KEY, ERROR_MSG, INFO, DOCK_RATIO, TEMPLATE_TITLES, EXAMPLE_TITLES,
  WARNING, MISC, demoInfo, INPUT_TYPE, PATH, UI_TIME, MODEL_HINT, MAX_RECENT_COUNT, MODEL_ICON,
  modelImageLink, CUSTOM_MODEL_IMAGE_LINK, INPUTS_DF,
  LIBRARY_CHANGED_EVENT} from './ui-constants';

import {getIVP, getScriptLines, getScriptParams, IVP, Input, SCRIPTING,
  BRACE_OPEN, BRACE_CLOSE, BRACKET_OPEN, BRACKET_CLOSE, ANNOT_SEPAR,
  CONTROL_SEP, STAGE_COL_NAME, ARG_INPUT_KEYS, DEFAULT_SOLVER_SETTINGS, INCEPTION} from './scripting-tools';

import {CallbackAction} from './solver-tools';
import {buildFacetGrid} from './facet-grid';

import {unusedFileName, sanitizeModelFileName, getTableFromLastRows, getInputsTable, getLookupsInfo, hasNaN,
  getCategoryWidget, getReducedTable, closeWindows,
  removeTitle, noModels, removeTitleBar, getTryRunOptions,
  prefetchRecentModelsTable, getCachedRecentModelsTable, invalidateRecentCache,
  getCachedRecentModelsTableSync, isCachedRecentModelsFailed,
  prefetchMyModelFiles, invalidateMyModelFilesCache,
  getCachedMyModelFilesSync, isCachedMyModelFilesFailed,
  prefetchExternalLibraryEntries, getCachedExternalLibraryEntries,
  getCachedExternalLibraryEntriesSync,
  prefetchFolderListing, getCachedFileInfo, invalidateFolderListing,
  getCachedFileInfoSync,
  loadModelContent, setCachedModelContent, readAndCacheModelContent, prefetchMyModelFilesContent,
  findParamsIdx, parseStartingInputs, getArgIssue, ArgSpec,
  ExternalLibraryEntry} from './utils';

import {ModelError, showModelErrorHint, getIsNotDefined, getUnexpected, getNullOutput} from './error-utils';

import {showExportDialog, Format} from './export/export-dialog';

//@ts-ignore
import '../css/app-styles.css';

import {_package} from './package';

let _cm: {
  basicSetup: typeof import('codemirror')['basicSetup'];
  EditorView: typeof EditorView;
  EditorState: typeof EditorState;
  python: typeof import('@codemirror/lang-python')['python'];
  autocompletion: typeof import('@codemirror/autocomplete')['autocompletion'];
} | null = null;
async function getCM() {
  if (!_cm) {
    const [{basicSetup, EditorView}, {EditorState}, {python}, {autocompletion}] = await Promise.all([
      import('codemirror'),
      import('@codemirror/state'),
      import('@codemirror/lang-python'),
      import('@codemirror/autocomplete'),
    ]);
    _cm = {basicSetup, EditorView, EditorState, python, autocompletion};
  }
  return _cm;
}

/** State of IVP code editor */
export enum EDITOR_STATE {
  EMPTY = 'empty',
  BASIC_TEMPLATE = 'basic',
  ADVANCED_TEMPLATE = 'advanced',
  FROM_FILE = 'from-file',
  EXTENDED_TEMPLATE = 'extended',
  CHEM_REACT = 'chem-react',
  ROBERT = 'robertson',
  FERM = 'fermentation',
  PK = 'pk',
  PKPD = 'pk-pd',
  ACID_PROD = 'ga-production',
  NIMOTUZUMAB = 'nimotuzumab',
  BIOREACTOR = 'bioreactor',
  POLLUTION = 'pollution',
  LOTKA_VOLT = 'lotka-volterra',
};

/** Build rich tooltip for a model (icon + name + description) matching hub cards */
function buildModelTooltip(name: string, description: string, iconUrl: string): HTMLElement {
  const tooltipIcon = ui.iconImage('diff-studio', iconUrl);
  tooltipIcon.classList.add('diff-studio-hub-tooltip-icon');
  const tooltipName = ui.label(name);
  tooltipName.classList.add('diff-studio-hub-tooltip-name');
  const tooltipHeader = ui.divH([tooltipIcon, tooltipName]);
  tooltipHeader.classList.add('diff-studio-hub-tooltip-header');
  const tooltipDesc = ui.divText(description);
  return ui.divV([tooltipHeader, tooltipDesc]);
}

/** Icon URL for a built-in model */
function getModelIconUrl(title: TITLE): string {
  const iconFile = MODEL_ICON.get(title);
  return iconFile ? `${_package.webRoot}files/${iconFile}` : `${_package.webRoot}/package.png`;
}

/** Return path corresponding to state */
function stateToPath(state: EDITOR_STATE): string {
  switch (state) {
  case EDITOR_STATE.FROM_FILE:
    return PATH.CUSTOM;

  case EDITOR_STATE.EMPTY:
    return '';

  case EDITOR_STATE.BASIC_TEMPLATE:
  case EDITOR_STATE.ADVANCED_TEMPLATE:
  case EDITOR_STATE.EXTENDED_TEMPLATE:
    return `/${TITLE.TEMPL}/${state}`;

  default:
    return `/${TITLE.LIBRARY}/${state}`;
  }
}

/** State-to-template/use-case map */
const MODEL_BY_STATE = new Map<EDITOR_STATE, TEMPLATES | USE_CASES>([
  [EDITOR_STATE.BASIC_TEMPLATE, TEMPLATES.BASIC],
  [EDITOR_STATE.ADVANCED_TEMPLATE, TEMPLATES.ADVANCED],
  [EDITOR_STATE.EXTENDED_TEMPLATE, TEMPLATES.EXTENDED],
  [EDITOR_STATE.CHEM_REACT, USE_CASES.CHEM_REACT],
  [EDITOR_STATE.ROBERT, USE_CASES.ROBERTSON],
  [EDITOR_STATE.FERM, USE_CASES.FERMENTATION],
  [EDITOR_STATE.PK, USE_CASES.PK],
  [EDITOR_STATE.PKPD, USE_CASES.PK_PD],
  [EDITOR_STATE.ACID_PROD, USE_CASES.ACID_PROD],
  [EDITOR_STATE.NIMOTUZUMAB, USE_CASES.NIMOTUZUMAB],
  [EDITOR_STATE.BIOREACTOR, USE_CASES.BIOREACTOR],
  [EDITOR_STATE.POLLUTION, USE_CASES.POLLUTION],
  [EDITOR_STATE.LOTKA_VOLT, USE_CASES.LOTKA_VOLT],
]);

/** Model title-to-editor state map */
export const STATE_BY_TITLE = new Map<TITLE, EDITOR_STATE>([
  [TITLE.BASIC, EDITOR_STATE.BASIC_TEMPLATE],
  [TITLE.ADV, EDITOR_STATE.ADVANCED_TEMPLATE],
  [TITLE.EXT, EDITOR_STATE.EXTENDED_TEMPLATE],
  [TITLE.CHEM, EDITOR_STATE.CHEM_REACT],
  [TITLE.ROB, EDITOR_STATE.ROBERT],
  [TITLE.FERM, EDITOR_STATE.FERM],
  [TITLE.PK, EDITOR_STATE.PK],
  [TITLE.PKPD, EDITOR_STATE.PKPD],
  [TITLE.ACID, EDITOR_STATE.ACID_PROD],
  [TITLE.NIM, EDITOR_STATE.NIMOTUZUMAB],
  [TITLE.BIO, EDITOR_STATE.BIOREACTOR],
  [TITLE.POLL, EDITOR_STATE.POLLUTION],
  [TITLE.LV, EDITOR_STATE.LOTKA_VOLT],
]);

/** Model state-to-title map */
const TITLE_BY_STATE = new Map();
STATE_BY_TITLE.forEach((val, key) => TITLE_BY_STATE.set(val, key));

/** Models & templates */
const MODELS: string[] = [
  EDITOR_STATE.BASIC_TEMPLATE,
  EDITOR_STATE.ADVANCED_TEMPLATE,
  EDITOR_STATE.EXTENDED_TEMPLATE,
  EDITOR_STATE.CHEM_REACT,
  EDITOR_STATE.ROBERT,
  EDITOR_STATE.FERM,
  EDITOR_STATE.PK,
  EDITOR_STATE.PKPD,
  EDITOR_STATE.ACID_PROD,
  EDITOR_STATE.NIMOTUZUMAB,
  EDITOR_STATE.BIOREACTOR,
  EDITOR_STATE.POLLUTION,
  EDITOR_STATE.LOTKA_VOLT,
];

/** Return help link with respect to IVP editor state */
export function getLink(state: EDITOR_STATE): string {
  switch (state) {
  case EDITOR_STATE.CHEM_REACT:
    return LINK.CHEM_REACT;

  case EDITOR_STATE.ROBERT:
    return LINK.ROBERTSON;

  case EDITOR_STATE.FERM:
    return LINK.FERMENTATION;

  case EDITOR_STATE.PK:
    return LINK.PK;

  case EDITOR_STATE.PKPD:
    return LINK.PKPD;

  case EDITOR_STATE.ACID_PROD:
    return LINK.GA_PRODUCTION;

  case EDITOR_STATE.NIMOTUZUMAB:
    return LINK.NIMOTUZUMAB;

  case EDITOR_STATE.BIOREACTOR:
    return LINK.BIOREACTOR;

  case EDITOR_STATE.POLLUTION:
    return LINK.POLLUTION;

  case EDITOR_STATE.LOTKA_VOLT:
    return LINK.LOTKA_VOLT;

  case EDITOR_STATE.EXTENDED_TEMPLATE:
    return LINK.INTERFACE;

  default:
    return LINK.DIF_STUDIO_REL;
  }
} // getLink

/** Completions of control expressions */
const completions = [
  {label: `${CONTROL_EXPR.NAME}: `, type: 'keyword', info: INFO.NAME},
  {label: `${CONTROL_EXPR.DESCR}: `, type: 'keyword', info: INFO.DESCR},
  {label: `${CONTROL_EXPR.DIF_EQ}:\n  `, type: 'keyword', info: INFO.DIF_EQ},
  {label: `${CONTROL_EXPR.EXPR}:\n  `, type: 'keyword', info: INFO.EXPR},
  {label: `${CONTROL_EXPR.ARG}: `, type: 'keyword', info: INFO.ARG},
  {label: `${CONTROL_EXPR.INITS}:\n  `, type: 'keyword', info: INFO.INITS},
  {label: `${CONTROL_EXPR.PARAMS}:\n  `, type: 'keyword', info: INFO.PARAMS},
  {label: `${CONTROL_EXPR.CONSTS}:\n  `, type: 'keyword', info: INFO.CONSTS},
  {label: `${CONTROL_EXPR.TOL}: `, type: 'keyword', info: INFO.TOL},
  {label: `${CONTROL_EXPR.SOLVER}: `, type: 'keyword', info: INFO.SOLVER},
  {label: `${CONTROL_EXPR.LOOP}:\n  `, type: 'keyword', info: INFO.LOOP},
  {label: `${CONTROL_EXPR.UPDATE}:  `, type: 'keyword', info: INFO.UPDATE},
  {label: `${CONTROL_EXPR.OUTPUT}:\n  `, type: 'keyword', info: INFO.OUTPUT},
  {label: `${CONTROL_EXPR.COMMENT}: `, type: 'keyword', info: INFO.COMMENT},
  {label: `${CONTROL_EXPR.INPUTS}: `, type: 'keyword', info: INFO.INPUS},
];

/** Control expressions completion utility */
function contrCompletions(context: any) {
  const before = context.matchBefore(/[#]\w*/);

  if (!context.explicit && !before) return null;
  return {
    from: before ? before.from : context.pos,
    options: completions,
    validFor: /^\w*$/,
  };
}

/** Return options of line chart */
function getLineChartOptions(colNames: string[]): Partial<DG.ILineChartSettings> {
  const count = colNames.length;
  return {
    xColumnName: colNames[0],
    yColumnNames: (count > 1) ? colNames.slice(1).filter((name) => name !== STAGE_COL_NAME) : [colNames[0]],
    showTitle: true,
    multiAxis: count > MAX_LINE_CHART,
    multiAxisLegendPosition: DG.FlexExtendedPosition.RightTop,
    segmentColumnName: colNames.includes(STAGE_COL_NAME) ? STAGE_COL_NAME: undefined,
    showAggrSelectors: false,
    showSplitSelector: false,
  };
}

/**  String-to-value */
const strToVal = (s: string) => {
  const num = Number(s);
  return !isNaN(num) ? num : s === 'true' ? true : s === 'false' ? false : s;
};

/** Browse properties */
type Browsing = {
  treeNode: DG.TreeViewGroup,
  browsePanel: DG.BrowsePanel,
};

/** Last called model specification */
type LastModel = {
  info: string,
  isCustom: boolean,
};

/** Lookup data specification */
type LookupData = {
  arr: Int32Array | Uint32Array | Float32Array | Float64Array,
  format: string | null | undefined,
};

/** Docking options */
export type UiOptions = {
  inputsTabDockRatio: number,
  graphsDockRatio: number,
  /** Skip prefetching user models and library entries (not needed by demos, slows their start) */
  skipPrefetch?: boolean,
};

/** Metadata attached to a tree item; consumed by the centralized selection handler and the
 *  context-menu builder. Carries the display/section/help fields the menu needs so it can be
 *  built from `node.value` alone. */
type ItemPreviewMeta =
  | {kind: 'builtin', state: EDITOR_STATE, name: TITLE, section: TITLE}
  | {kind: 'custom', path: string, name: string}
  | {kind: 'external', path: string, name: string, helpUrl: string | undefined};

/** Solver of differential equations */
export class DiffStudio {
  /** Run Diff Studio application */
  public async runSolverApp(content?: string, state?: EDITOR_STATE, path?: string): Promise<DG.ViewBase> {
    // Full-view supersedes any reusable tree preview — release it so the platform's
    // preview slot frees up and the static reference does not pin a stale instance.
    DiffStudio.releaseSharedPreview();
    closeWindows();
    await this.createEditorView(content);
    this.solverView.setRibbonPanels(this.getRibbonPanels());
    this.updateRibbonWgts();

    this.toChangePath = true;

    setTimeout(async () => {
      if (content) { // Solve equations passed to the solver
        this.fromFileHandler = true;

        if (path) {
          this.isRecentRun = true;
          this.entityPath = path;
        } else
          this.entityPath = `${PATH.APPS_DS}${PATH.CUSTOM}`;
        await this.runSolving();
      } else if (state) { // Set the passed state
        this.inBrowseRun = true;
        await this.setState(state);
      } else { // Process starting URL
        const modelIdx = this.startingPath.lastIndexOf('/') + 1;
        const paramsIdx = findParamsIdx(this.startingPath);

        if (paramsIdx > -1) { // There are parameters in URL
          const model = this.startingPath.slice(modelIdx, paramsIdx);

          if (MODELS.includes(model)) { // Check & run built-in model
            this.startingInputs = parseStartingInputs(this.startingPath);
            await this.setState(model as EDITOR_STATE, false);
          } else // Unknown model, run last called model
            await this.runLastCalledModel();
        } else { // Check folder with models
          const folderName = this.startingPath.slice(modelIdx);
          const node = this.appTree.items.find((node) => node.text === folderName);

          if (node !== undefined) { // Folder exists
            setTimeout(() => {
              node.root.click();
              this.solverView.close();
            }, UI_TIME.SWITCH_TO_FOLDER);
          } else // Run last called model
            await this.runLastCalledModel();
        }
      }
    }, UI_TIME.APP_RUN_SOLVING);

    return this.solverView;
  } // runSolverApp

  /** Run Diff Studio demo application */
  public async runSolverDemoApp(): Promise<void> {
    await this.createEditorView(DEMO_TEMPLATE);
    closeWindows();
    this.solverView.setRibbonPanels(this.getRibbonPanels());
    this.updateRibbonWgts();

    this.toChangePath = false;
    grok.shell.windows.context.visible = true;
    grok.shell.windows.showContextPanel = false;
    grok.shell.windows.help.visible = true;
    await this.runSolving();

    // Last: showing the panel and solving switch it to the view's help, which would replace the demo info
    const helpMD = ui.markdown(demoInfo, {trusted: true});
    helpMD.classList.add('diff-studio-demo-app-div-md');
    grok.shell.windows.help.showHelp(ui.div([helpMD], 'diff-studio-demo-app-div-help'));
  } // runSolverDemoApp

  /** Return file preview view. When `addToRecent` is true (default), the file is
   *  recorded in the Recent folder; tree-click hover-previews pass `false` so they
   *  do not pollute Recent — that slot is reserved for intentional opens. */
  public async getFilePreview(file: DG.FileInfo, path: string, addToRecent = true): Promise<DG.View> {
    closeWindows();
    const equations = await readAndCacheModelContent(file);

    if (addToRecent && file.fullPath.includes(PATH.SLASH)) // Skip drag-n-dropped files (no platform path)
      await this.saveModelToRecent(file.fullPath, true);

    await this.createEditorView(equations);

    // Set the "model from file" routing
    this.mainPath = `${PATH.FILE}/${file.fullPath.replace(':', '.')}`;
    this.entityPath = '';

    this.toChangePath = true;

    // Wire shared Update button to the previewed file; it stays hidden until the user edits
    this.updateBtnFilePath = file.fullPath;
    this.updateBtn.hidden = true;

    this.solverView.setRibbonPanels(this.getRibbonPanels());
    this.updateRibbonWgts();

    // Process URL & extract input values
    if (findParamsIdx(path) > -1)
      this.startingInputs = parseStartingInputs(path);

    this.toRunWhenFormCreated = true;
    this.schedulePreviewDock();

    return this.solverView;
  } // getFilePreview

  /** Dock the inputs tab on the left and kick off solving — shared by previews */
  private schedulePreviewDock(): void {
    if (this.previewDockTimer !== null)
      clearTimeout(this.previewDockTimer);
    this.previewDockTimer = window.setTimeout(() => {
      this.previewDockTimer = null;
      const node = this.solverView.dockManager.dock(
        this.tabControl.root,
        DG.DOCK_TYPE.LEFT,
        null,
        undefined,
        this.uiOpts.inputsTabDockRatio,
      );

      removeTitleBar(node);

      this.runSolving();
    }, UI_TIME.PREVIEW_RUN_SOLVING);
  }

  /** Return preview view for a built-in template/example */
  public async getStatePreview(state: EDITOR_STATE): Promise<DG.View> {
    closeWindows();
    const equations = MODEL_BY_STATE.get(state) as string;

    await this.createEditorView(equations);

    this.editorState = state;
    this.solverView.helpUrl = getLink(state);
    this.entityPath = stateToPath(state);
    this.toChangePath = true;

    this.solverView.setRibbonPanels(this.getRibbonPanels());
    this.updateRibbonWgts();

    this.toRunWhenFormCreated = true;
    this.schedulePreviewDock();

    return this.solverView;
  } // getStatePreview

  /** Public entry for showing a built-in template/example in the shared preview.
   *  First call (no editor yet) goes through the cold path — full setup with
   *  dock and ribbon. Subsequent calls reuse the existing view: drain stale
   *  state, swap the editor doc via `EditorState.create`, and re-solve directly
   *  without the docking setTimeout. */
  public async applyState(state: EDITOR_STATE): Promise<DG.View> {
    if (!this.editorView)
      return this.getStatePreview(state);

    closeWindows();
    this.resetForReuse();

    const equations = MODEL_BY_STATE.get(state) as string;
    await this.swapEditorDoc(equations);

    this.editorState = state;
    this.solverView.helpUrl = getLink(state);
    // Reset main path: a previous file preview may have set it to `file/...`,
    // and the cold-path equivalent (`getStatePreview`) only works because a fresh
    // instance starts with the default `PATH.APPS_DS` — warm reuse needs this explicit.
    this.mainPath = PATH.APPS_DS;
    this.entityPath = stateToPath(state);
    this.toChangePath = true;

    this.updateRibbonWgts();

    this.toRunWhenFormCreated = true;
    await this.runSolving();

    return this.solverView;
  } // applyState

  /** Public entry for showing a file in the shared preview. See `applyState` for
   *  the cold/warm split. The warm path additionally re-reads the file, refreshes
   *  recent-models (when `addToRecent` is true), re-wires the Update button, and
   *  re-parses URL params. */
  public async applyFile(file: DG.FileInfo, path: string, addToRecent = true): Promise<DG.View> {
    if (!this.editorView)
      return this.getFilePreview(file, path, addToRecent);

    closeWindows();
    const equations = await readAndCacheModelContent(file);

    if (addToRecent && file.fullPath.includes(PATH.SLASH))
      await this.saveModelToRecent(file.fullPath, true);

    this.resetForReuse();

    await this.swapEditorDoc(equations);

    this.mainPath = `${PATH.FILE}/${file.fullPath.replace(':', '.')}`;
    this.entityPath = '';
    this.toChangePath = true;

    this.updateBtnFilePath = file.fullPath;
    this.updateBtn.hidden = true;

    this.updateRibbonWgts();

    if (findParamsIdx(path) > -1)
      this.startingInputs = parseStartingInputs(path);

    this.toRunWhenFormCreated = true;
    await this.runSolving();

    return this.solverView;
  } // applyFile

  /** Replace the CodeMirror document in-place without recreating EditorView.
   *  Cheaper than `createEditorView` (no DOM mount, no event-handler wiring) and
   *  preserves the editor's parent in the layout. */
  private async swapEditorDoc(content: string): Promise<void> {
    const {basicSetup, EditorState, python, autocompletion} = await getCM();
    const newState = EditorState.create({
      doc: content,
      extensions: [basicSetup, python(), autocompletion({override: [contrCompletions]})],
    });
    this.editorView!.setState(newState);
  }

  /** Drain transient per-model state so the instance can be safely reused for a
   *  different model. Cancels pending dock/facet timers from the previous solve,
   *  clears the solution table, hides the update button, and switches the user
   *  back to the solve pane (in case they were editing the previous model). */
  private resetForReuse(): void {
    if (this.previewDockTimer !== null) {
      clearTimeout(this.previewDockTimer);
      this.previewDockTimer = null;
    }
    if (this.facetDockTimer !== null) {
      clearTimeout(this.facetDockTimer);
      this.facetDockTimer = null;
    }

    this.removeFacetGrid();

    this.solutionTable = DG.DataFrame.create();
    this.solverView.dataFrame = this.solutionTable;

    this.startingInputs = null;
    this.updateBtnFilePath = null;
    this.updateBtn.hidden = true;
    this.updateSaveToModelCatalogWidget(true);

    this.isModelChanged = false;
    this.isSolvingSuccess = false;
    this.toChangeSolutionViewerProps = true;
    this.toSwitchToModelTab = false;
    this.toChangeInputs = true;

    if (this.tabControl.currentPane !== this.solvePane)
      this.tabControl.currentPane = this.solvePane;
  } // resetForReuse

  /** Run Diff Studio with the specified content */
  public async handleContent(content: string): Promise<void> {
    closeWindows();
    await this.createEditorView(content);
    this.solverView.setRibbonPanels(this.getRibbonPanels());
    this.updateRibbonWgts();
    this.toChangePath = true;
    this.solverView.basePath = PATH.APPS_DS;
    this.entityPath = PATH.CUSTOM;

    setTimeout(async () => {
      await this.runSolving();
    }, UI_TIME.APP_RUN_SOLVING);
  } // handleContent

  /** Run Diff Studio with the specified content */
  public async runModel(content: string): Promise<void> {
    closeWindows();
    await this.createEditorView(content);
    this.solverView.setRibbonPanels([[this.fittingWgt, this.sensAnWgt]]);
    this.updateRibbonWgts();
    this.toChangePath = false;

    await new Promise<void>((r) => setTimeout(r, UI_TIME.APP_RUN_SOLVING));
    await this.runSolving();
    if (this.facetReadyPromise)
      await this.facetReadyPromise;
  } // runModel

  /** Set starting pass */
  public setStartingPath(path: string): void {
    this.startingPath = path;
  }

  static isStartingUriProcessed: boolean = false;

  private solutionTable = DG.DataFrame.create();
  private startingPath = '';
  private startingInputs: Map<string, number> | null = null;
  private solverView: DG.TableView;

  /** Single reusable preview instance shared across consecutive tree clicks.
   *  Owned by `openItemPreview` — created on first click, reused on the rest, and
   *  released by `releaseSharedPreview()` whenever the platform's preview slot
   *  goes away (full-view opened, navigation, etc.). */
  private static sharedPreview: DiffStudio | null = null;

  /** Single active subscription that adds Diff Studio items' context menu to the Browse tree.
   *  Kept static (one per app, not per instance) so re-entering `createTree` never stacks
   *  duplicate handlers. */
  private static ctxMenuSub: {unsubscribe: () => void} | null = null;

  /** Drop the shared preview reference and detach the platform's preview view.
   *  Safe to call when there is no shared preview — used as the canonical reset
   *  before any path that would conflict with a live shared instance. */
  private static releaseSharedPreview(): void {
    DiffStudio.sharedPreview = null;
    grok.shell.preview = null;
  }

  /** `view.temp` keys used to mark Diff Studio gallery / hub views so we can
   *  later find them in `grok.shell.views` without relying on the view name
   *  (which may collide with views from other apps) or JS-reference equality
   *  (wrappers may be re-instantiated by the platform). `temp` is a
   *  dart-side map, so the marker survives JS-wrapper re-creation. */
  public static readonly GALLERY_TAG = 'diff-studio-gallery';
  public static readonly HUB_TAG = 'diff-studio-hub';

  /** Per-key in-flight flag for async gallery builds. Prevents two
   *  concurrent dblclicks on the same folder from creating two tabs while
   *  the first build is still running (no live view yet, so the find-loop
   *  returns null for both). */
  private static galleryBuilding: Set<TITLE> = new Set();

  /** Currently mounted hub renderer, kept so that `notifyDataChanged` can
   *  refresh the open hub in place. Set by `runDiffStudio` in package.ts;
   *  cleared in its onViewRemoved subscription. */
  public static currentHubRenderer: (() => void | Promise<void>) | null = null;

  /** Find the open gallery view for `key`, if any. Source of truth is
   *  `grok.shell.views`; matching is by `view.temp[GALLERY_TAG]` which we
   *  stamp ourselves at creation. No name lookup, no reference equality. */
  public static findGalleryView(key: TITLE): DG.View | null {
    for (const v of grok.shell.views)
      if (v.temp?.[DiffStudio.GALLERY_TAG] === key) return v;
    return null;
  }

  /** Find the open hub view, if any. */
  public static findHubView(): DG.View | null {
    for (const v of grok.shell.views)
      if (v.temp?.[DiffStudio.HUB_TAG] === true) return v;
    return null;
  }

  /** If the platform's preview slot currently holds the gallery for `key`,
   *  return it; otherwise null. Preview views live in `grok.shell.preview`,
   *  not `grok.shell.views`, so they require a separate check. */
  public static findGalleryPreview(key: TITLE): DG.View | null {
    const p = grok.shell.preview as DG.View | null;
    return (p && p.temp?.[DiffStudio.GALLERY_TAG] === key) ? p : null;
  }

  /** Mark a freshly created view as a Diff Studio gallery for `key`. */
  public static stampGalleryView(view: DG.View, key: TITLE): void {
    view.temp[DiffStudio.GALLERY_TAG] = key;
  }

  /** Mark a freshly created view as the Diff Studio hub. */
  public static stampHubView(view: DG.View): void {
    view.temp[DiffStudio.HUB_TAG] = true;
  }

  /** Activate `key`'s existing gallery tab if open; otherwise build a fresh
   *  view, stamp it with the gallery tag, and add it as a view. The
   *  `galleryBuilding` flag collapses concurrent dblclicks during an async
   *  build into a single tab. */
  private static async openOrFocusGallery(
    key: TITLE,
    build: () => Promise<DG.View>,
  ): Promise<void> {
    const existing = DiffStudio.findGalleryView(key);
    if (existing) {
      grok.shell.v = existing;
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      return;
    }
    if (DiffStudio.galleryBuilding.has(key)) return;
    DiffStudio.galleryBuilding.add(key);
    try {
      const view = await build();
      DiffStudio.stampGalleryView(view, key);
      // If our same gallery is currently in the platform's preview slot,
      // drop it before opening as a tab — otherwise the gallery would be
      // visible in two places (preview slot + tab). Other apps' previews
      // are left alone.
      if (DiffStudio.findGalleryPreview(key))
        grok.shell.preview = null;
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(view, undefined, undefined, null);
    } finally {
      DiffStudio.galleryBuilding.delete(key);
    }
  } // openOrFocusGallery

  /** Notify that data backing a gallery / hub section has changed. The open
   *  gallery is closed (next click rebuilds with fresh data); the hub is
   *  re-rendered in place via the stored renderer. */
  private static notifyDataChanged(scope: 'library' | 'recent'): void {
    const galleryKey = scope === 'library' ? TITLE.LIBRARY : TITLE.RECENT;
    const galleryView = DiffStudio.findGalleryView(galleryKey);
    if (galleryView) galleryView.close();

    if (DiffStudio.currentHubRenderer && DiffStudio.findHubView())
      void DiffStudio.currentHubRenderer();
  } // notifyDataChanged

  private entityPath: string = PATH.CUSTOM;
  private mainPath: string = PATH.APPS_DS;

  private solutionViewer: DG.Viewer | null = null;
  private viewerDockNode: DG.DockNode | null = null;
  private toChangeSolutionViewerProps = false;
  private modelDiv = ui.divV([]);
  private inputsPanel = ui.panel([]);
  private prevInputsNode: Node | null = null;
  private tabControl: DG.TabControl = ui.tabControl();
  private editorState: EDITOR_STATE = EDITOR_STATE.BASIC_TEMPLATE;
  private toShowWarning = true;
  private isModelChanged = false;
  private toChangeInputs = false;
  private isSolvingSuccess = false;
  private toChangePath = false;
  private toRunWhenFormCreated = true;
  private toCheckPerformance = true;
  private toShowPerformanceDlg = true;
  private isStartingRun = true;
  private secondsLimit = UI_TIME.SOLV_DEFAULT_TIME_SEC;
  private editPane: DG.TabPane;
  private solvePane: DG.TabPane;
  private editorView: EditorView | undefined;
  private performanceDlg: DG.Dialog | null = null;
  private inBrowseRun = false;
  private fromFileHandler = false;
  private appTree: DG.TreeViewGroup | null = null;
  private recentFolder: DG.TreeViewGroup | null = null;
  private appTreeResolver: (() => DG.TreeViewGroup) | null = null;
  private librarySub: {unsubscribe: () => void} | null = null;
  private treeSelSub: {unsubscribe: () => void} | null = null;
  private treeFocusSub: {unsubscribe: () => void} | null = null;
  private treeFocusGuardCleanup: (() => void) | null = null;
  private pendingItemPreviewTimer: number | null = null;
  private browsePanel: DG.BrowsePanel | null = null;
  private isRecentRun = false;

  private inputsByCategories = new Map<string, DG.InputBase[]>();
  private toPreventSolving = false;
  private inputByName: Map<string, DG.InputBase> | null = null;
  private topCategory: string | null = null;

  private toSwitchToModelTab: boolean = true;

  private isEditState = false;

  private openComboMenu = this.getOpenComboMenu();
  private addNewWgt = this.getAddNewWgt();
  private appStateInputWgt = this.getEditToggle();
  private saveBtn = this.getSaveBtn();
  private updateBtnFilePath: string | null = null;
  private updateBtn = this.getUpdateBtn();
  private downloadComboMenu = this.getDownloadComboMenu();
  private helpIcon = this.getHelpIcon();
  private openHelpInNewTabIcon = this.getHelpInNewTabIcon();
  private exportToJsWgt = this.getExportToJsWgt();
  private refreshWgt = this.getRefreshWgt();
  private sensAnWgt = this.getSensAnWgt();
  private fittingWgt = this.getFitWgt();

  private addToModelCatalogWgt = this.getAddToModelHubWgt();
  private isSavingToLibrary = false;
  private canSaveToLibrary = true;

  private facetGridDiv: HTMLDivElement | null = null;
  private facetGridNode: DG.DockNode | null = null;
  private facetPlots: DG.Viewer[] = [];

  /** Tracked setTimeout ids so a fast tree click can cancel pending work scheduled
   *  by the previous model — otherwise stale dock/facet operations would fire after
   *  the new model has already taken over. */
  private previewDockTimer: number | null = null;
  private facetDockTimer: number | null = null;

  /** Resolves when the deferred facet-grid dock has run; awaited by `runModel`. */
  private facetReadyPromise: Promise<void> | null = null;

  private uiOpts: UiOptions;

  constructor(toAddTableView: boolean = true, toDockTabCtrl: boolean = true, isFilePreview: boolean = false,
    browsing?: Browsing, dockOptions?: UiOptions) {
    if (!dockOptions?.skipPrefetch) {
      prefetchRecentModelsTable();
      prefetchMyModelFiles();
      prefetchMyModelFilesContent();
      prefetchExternalLibraryEntries(_package.webRoot);
    }
    this.solverView = DG.TableView.create(this.solutionTable, false);
    if (toAddTableView) {
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(this.solverView);
    }

    this.uiOpts = dockOptions ?? {
      inputsTabDockRatio: DOCK_RATIO.INPUTS_TAB,
      graphsDockRatio: DOCK_RATIO.GRAPHS,
    };

    this.solverView.helpUrl = LINK.DIF_STUDIO_REL;
    this.solverView.name = MISC.VIEW_DEFAULT_NAME;
    this.solvePane = this.tabControl.addPane(TITLE.SOLVE, () => this.inputsPanel);
    this.editPane = this.tabControl.addPane(TITLE.EDIT, () => {
      setTimeout(() => {
        this.modelDiv.style.height = '100%';
        if (this.editorView)
          this.editorView!.dom.style.height = '100%';
      }, 10);
      return this.modelDiv;
    });
    this.tabControl.header.hidden = true;

    this.tabControl.onTabChanged.subscribe(async (_) => {
      if ((this.tabControl.currentPane === this.solvePane) && this.toChangeInputs)
        await this.runSolving();
    });

    const dockTabCtrl = () => {
      const node = this.solverView.dockManager.dock(
        this.tabControl.root,
        DG.DOCK_TYPE.LEFT,
        null,
        TITLE.CONTROLS,
        this.uiOpts.inputsTabDockRatio,
      );

      removeTitleBar(node);
    };

    if (toDockTabCtrl && !isFilePreview) {
      if (!toAddTableView) {
        const sub = grok.events.onViewAdded.subscribe((v) => {
          if (v.dart === this.solverView.dart) {
            sub.unsubscribe();
            dockTabCtrl();
          }
        });
      } else
        dockTabCtrl();
    }

    this.createTree(browsing);

    this.solverView.ribbonMenu = DG.Menu.create();
  }; // constructor

  /** Return ribbon panels */
  private getRibbonPanels(): HTMLElement[][] {
    return [
      [this.openComboMenu, this.addNewWgt],
      [this.refreshWgt, this.exportToJsWgt, this.helpIcon, this.fittingWgt, this.sensAnWgt],
      [this.addToModelCatalogWgt, this.downloadComboMenu, this.saveBtn,
        this.appStateInputWgt, this.updateBtn],
    ];
  } // getRibbonPanels

  /** Switch the app to the equations editor pane */
  public showEditor(): void {
    if (this.isEditState)
      return;
    this.appStateInputWgt.click();
  }

  /** Update ribbon panel widgets */
  private updateRibbonWgts() {
    this.sensAnWgt.hidden = this.isEditState;
    this.fittingWgt.hidden = this.isEditState;
    this.refreshWgt.hidden = !this.isEditState;
    this.exportToJsWgt.hidden = !this.isEditState;
    this.helpIcon.hidden = !this.isEditState;
    this.openHelpInNewTabIcon.hidden = !this.isEditState;
  }

  /** Return the save model button */
  private getSaveBtn(): HTMLButtonElement {
    return ui.bigButton(TITLE.SAVE, () => this.saveToMyFiles(), HINT.SAVE_MY);
  }

  /** Return the update-current-file button. Hidden until a backing file is known and the user has unsaved edits. */
  private getUpdateBtn(): HTMLButtonElement {
    const btn = ui.button(TITLE.UPDATE, async () => {
      if (!this.updateBtnFilePath || !this.editorView)
        return;
      try {
        const doc = this.editorView.state.doc.toString();
        await grok.dapi.files.writeAsText(this.updateBtnFilePath, doc);
        // Keep the content cache coherent regardless of how the file was opened
        // (tree click, file handler, deep link, etc.) — the path is the single source of truth.
        setCachedModelContent(this.updateBtnFilePath, doc);
        btn.hidden = true;
      } catch {
        grok.shell.error(ERROR_MSG.FAILED_TO_SAVE);
      }
    }, HINT.UPDATE);
    btn.hidden = true;
    return btn;
  }

  /** Build the Save/Export combo as a ui.dropDown. The menu is rebuilt on every
   *  click via the builder, so per-item empty-model guards stay inside each
   *  handler (downloadAsIvp / openExportDialog). */
  private getDownloadComboMenu(): HTMLElement {
    const dd = ui.dropDown(
      ui.iconFA('arrow-to-bottom', () => {}, HINT.DOWNLOAD),
      (menu) => {
        menu.item(TITLE.SAVE_IVP, () => this.downloadAsIvp(),
          undefined, {description: HINT.SAVE_IVP_ITEM});
        menu.item(TITLE.EXPORT_LATEX, () => this.openExportDialog('latex'),
          undefined, {description: HINT.EXPORT_LATEX_ITEM});
        menu.item(TITLE.EXPORT_MARKDOWN, () => this.openExportDialog('markdown'),
          undefined, {description: HINT.EXPORT_MARKDOWN_ITEM});
      },
    );
    dd.root.classList.add('diff-studio-ribbon-widget');
    ui.tooltip.bind(dd.root, HINT.DOWNLOAD);
    return dd.root;
  }

  /** Save the current IVP text to a local `.ivp` file. Shows an info balloon and
   *  exits early when the editor is empty or not yet mounted. */
  private downloadAsIvp(): void {
    if (!this.editorView) {
      grok.shell.info(HINT.NO_MODEL_LOADED);
      return;
    }
    const text = this.editorView.state.doc.toString();
    if (!text.trim()) {
      grok.shell.info(HINT.NO_MODEL_LOADED);
      return;
    }
    const link = document.createElement('a');
    const file = new Blob([text], {type: 'text/plain'});
    link.href = URL.createObjectURL(file);
    link.download = MISC.FILE_DEFAULT_NAME;
    link.click();
    URL.revokeObjectURL(link.href);
  } // downloadAsIvp

  /** Open the LaTeX/Markdown export dialog with the given preset format. Skips
   *  when the editor is empty; falls back to a default base name when the IVP
   *  parser fails on the current text. */
  private openExportDialog(format: Format): void {
    if (!this.editorView) {
      grok.shell.info(HINT.NO_MODEL_LOADED);
      return;
    }
    const text = this.editorView.state.doc.toString();
    if (!text.trim()) {
      grok.shell.info(HINT.NO_MODEL_LOADED);
      return;
    }
    let name = 'diff-export';
    try {
      const ivp = getIVP(text);
      if (ivp?.name) name = ivp.name;
    } catch {
      // parser failures are fine here — fall back to the default name
    }
    showExportDialog(text, name, format);
  } // openExportDialog

  /** Return the run fitting widget */
  private getFitWgt(): HTMLElement {
    const span = ui.span(['Fit']);
    span.classList.add('diff-studio-ribbon-text');
    const icn = ui.iconImage('Fit', `${_package.webRoot}files/icons/diff-studio-icon-chart-dots.svg`);
    icn.classList.add('diff-studio-svg-icon');

    const wgt = ui.divH([icn, span]);
    wgt.onclick = () => this.runFitting();
    ui.tooltip.bind(wgt, 'Fit parameters. Opens a separate view');

    return wgt;
  }

  /** Return the run sensitivity analysis widget */
  private getSensAnWgt(): HTMLElement {
    const span = ui.span(['Sensitivity']);
    span.classList.add('diff-studio-ribbon-text');

    const icn = ui.iconImage('Fit', `${_package.webRoot}files/icons/diff-studio-icon-chart-sensitivity.svg`);
    icn.classList.add('diff-studio-svg-icon');

    icn.classList.add('diff-studio-ribbon-sa-icon');
    const wgt = ui.divH([icn, span]);
    wgt.onclick = () => this.runSensitivityAnalysis();
    ui.tooltip.bind(wgt, 'Run sensitivity analysis. Opens a separate view');

    return wgt;
  }

  /** Return the edit toggle widget */
  private getEditToggle(): HTMLElement {
    const input = ui.input.toggle('', {value: this.isEditState});

    const span = ui.span([TITLE.EDIT]);
    span.classList.add('diff-studio-ribbon-text');

    const wgt = ui.divH([input.root, span]);

    ui.tooltip.bind(wgt, this.isEditState ? 'Finish editing' : 'Edit equations');

    wgt.onclick = (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();

      this.isEditState = !this.isEditState;
      input.value = this.isEditState;
      ui.tooltip.bind(wgt, this.isEditState ? 'Finish editing' : 'Edit equations');
      this.tabControl.currentPane = this.isEditState ? this.editPane : this.solvePane;
      this.updateRibbonWgts();
      this.updateRefreshWidget(this.isModelChanged);
    };

    return wgt;
  }

  /** Return the open model in a new view widget */
  private getAddNewWgt(): HTMLElement {
    const span = ui.span(['New']);
    span.classList.add('diff-studio-ribbon-text');
    const wgt = ui.divH([ui.iconFA('plus'), span]);
    wgt.onclick = async () => {
      const solver = new DiffStudio();
      await solver.handleContent(this.editorView!.state.doc.toString());
    };
    ui.tooltip.bind(wgt, 'Open a copy of the current model in a new view');

    return wgt;
  }

  /** Return the open help widget */
  private getHelpIcon(): HTMLElement {
    const icon = ui.icons.help(() => {
      grok.shell.windows.showHelp = true;
      this.tabControl.currentPane.content.click();
    }, 'Help');
    icon.classList.add('diff-studio-help-icon');

    return icon;
  }

  /** Return a widget for opening help in a new window */
  private getHelpInNewTabIcon(): HTMLElement {
    const icon = ui.icons.help(() => window.open(LINK.DIF_STUDIO, '_blank'), HINT.HELP);
    icon.classList.add('diff-studio-help-icon');

    return icon;
  }

  /** Return the export to JavaScript widget */
  private getExportToJsWgt(): HTMLElement {
    const wgt = ui.span(['</>']);
    wgt.classList.add('d4-ribbon-name');
    wgt.classList.add();
    wgt.style.minWidth = '20px';
    wgt.style.marginLeft = '7px';
    wgt.style.marginRight = '14px';
    wgt.onclick = () => this.exportToJS();
    ui.tooltip.bind(wgt, HINT.TO_JS);

    return wgt;
  }

  /** Return the save-to-Library widget. The click handler is a no-op when there
   *  is nothing new to save (toggled by `updateSaveToModelCatalogWidget`) or
   *  when a previous save is still in flight, preventing duplicate Library
   *  entries from rapid double-clicks. */
  private getAddToModelHubWgt(): HTMLElement {
    const icon = ui.iconFA(
      'layer-plus',
      () => {
        if (!this.canSaveToLibrary || this.isSavingToLibrary)
          return;
        this.saveModelToLibrary();
      },
      HINT.SAVE_TO_LIB,
    );

    icon.classList.add('diff-studio-ribbon-save-to-model-catalog-icon');

    return icon;
  }

  /** Return the refresh solution widget */
  private getRefreshWgt(): HTMLElement {
    const span = ui.span(['Refresh']);
    span.classList.add('diff-studio-ribbon-text');
    span.style.color = this.isModelChanged ? '#40607F' : 'var(--grey-3)';

    const icn = ui.iconFA('sync');
    icn.style.color = this.isModelChanged ? '#40607F' : 'var(--grey-3)';

    const wgt = ui.divH([icn, span]);
    wgt.onclick = async () => {
      if (this.isModelChanged) {
        await this.runSolving();
        this.updateRefreshWidget(this.isModelChanged);
      }
    };

    ui.tooltip.bind(wgt, 'Apply changes (F5)');

    return wgt;
  }

  /** Return widget color */
  private getColor(enabled: boolean) {
    return enabled ? '#40607F' : 'var(--grey-3)';
  }

  /** Update state of the refresh solution widget */
  private updateRefreshWidget(enabled: boolean) {
    const ch = this.refreshWgt.children;
    const color = this.getColor(enabled);
    (ch.item(0) as HTMLElement).style.color = color;
    (ch.item(1) as HTMLElement).style.color = color;
  }

  /** Update state of the export to JavaScript widget */
  private updateExportToJsWidget(enabled: boolean) {
    const color = this.getColor(enabled);
    this.exportToJsWgt.style.color = color;
  }

  /** Update state of the save-to-Library widget. Tracks whether a save would do
   *  anything new (`canSaveToLibrary`) and applies a disabled visual via the
   *  shared `diff-studio-ribbon-icon-disabled` class — the click handler in
   *  `getAddToModelHubWgt` reads `canSaveToLibrary` to short-circuit. */
  private updateSaveToModelCatalogWidget(enabled: boolean) {
    this.canSaveToLibrary = enabled;
    this.addToModelCatalogWgt.style.color = this.getColor(enabled);
    this.addToModelCatalogWgt.classList.toggle('diff-studio-ribbon-icon-disabled', !enabled);
  }

  /** Create model editor */
  private async createEditorView(content?: string): Promise<void> {
    const {basicSetup, EditorView, python, autocompletion} = await getCM();
    this.editorView = new EditorView({
      doc: content ?? TEMPLATES.BASIC,
      extensions: [basicSetup, python(), autocompletion({override: [contrCompletions]})],
      parent: this.modelDiv,
    });

    this.editorView.dom.addEventListener('keydown', async (e) => {
      if (e.key !== HOT_KEY.RUN) {
        this.isModelChanged = true;
        this.toChangeInputs = true;

        if (!this.mainPath.includes(PATH.FILE))
          this.entityPath = PATH.CUSTOM;

        if (this.updateBtnFilePath !== null)
          this.updateBtn.hidden = false;

        this.startingInputs = null;
        this.solverView.helpUrl = LINK.DIF_STUDIO_REL;
        this.isSolvingSuccess = false;
        this.toRunWhenFormCreated = true;
        this.toChangeSolutionViewerProps = true;
        this.toSwitchToModelTab = true;
        this.updateRefreshWidget(true);
        this.updateExportToJsWidget(true);
        this.updateSaveToModelCatalogWidget(true);
      } else {
        e.stopImmediatePropagation();
        e.preventDefault();

        await this.runSolving();
      }
    });

    this.editorView.dom.classList.add('diff-studio-eqs-editor');
  } // createEditorView

  /** Load IVP from file */
  private async loadFn(): Promise<void> {
    let text = '';
    const dlg = ui.dialog('Open a file');
    const fileInp = document.createElement('input');
    fileInp.type = 'file';
    fileInp.onchange = () => {
      //@ts-ignore
      const [file] = document.querySelector('input[type=file]').files;
      const reader = new FileReader();
      reader.addEventListener('load', () => {
        text = reader.result as string;
        this.mainPath = PATH.APPS_DS;
        this.entityPath = PATH.CUSTOM;
        this.setState(EDITOR_STATE.FROM_FILE, true, text);
        dlg.close();
      }, false);

      if (file)
        reader.readAsText(file);
    };

    dlg.add(fileInp);
    fileInp.click();
  }; // loadFn

  /** Save the current IVP to My files */
  private async saveToMyFiles(): Promise<void> {
    const modelCode = this.editorView!.state.doc.toString();
    const modelName = getIVP(modelCode).name.replaceAll(' ', '-');
    const login = grok.shell.user.project.name;
    const folder = login.charAt(0).toUpperCase() + login.slice(1) + `:${PATH.HOME}/`;
    const files = await grok.dapi.files.list(folder);

    // get model file names in from the user's folder
    const existingNames = files.filter((file) => file.extension === MISC.MODEL_FILE_EXT).map((file) => file.name);

    let fileName = unusedFileName(modelName, existingNames);
    const nameInput = ui.input.string(TITLE.NAME, {
      value: fileName,
      nullable: false,
      onValueChanged: () => {
        if (nameInput.value !== null) {
          fileName = nameInput.value.replaceAll(' ', '-');
          dlg.getButton(TITLE.SAVE).disabled = false;
        } else
          dlg.getButton(TITLE.SAVE).disabled = true;
      },
    });

    const save = async () => {
      const path = `${folder}${fileName}.${MISC.MODEL_FILE_EXT}`;

      try {
        await grok.dapi.files.writeAsText(path, modelCode);
        setCachedModelContent(path, modelCode);
        invalidateMyModelFilesCache();
        prefetchMyModelFiles();
        invalidateFolderListing(folder);
        prefetchFolderListing(folder);
        await this.saveModelToRecent(path, true);
        this.mainPath = `${PATH.FILE}/${path.replace(':', '.')}`;
        this.entityPath = '';
        this.toChangePath = true;
        this.solverView.path = `${this.mainPath}${this.entityPath}`;
        this.updateBtnFilePath = path;
        this.updateBtn.hidden = true;
        grok.shell.info(`Model saved to ${path}`);
      } catch (error) {
        grok.shell.error(`Failed to save model: ${error instanceof Error ? error.message : 'platform issue'}`);
      }

      dlg.close();
    };

    const dlg = ui.dialog({title: TITLE.SAVE_TO_MY_FILES, helpUrl: LINK.LOAD_SAVE})
      .add(nameInput)
      .addButton(TITLE.SAVE, async () => {
        if (!existingNames.includes(`${fileName}.${MISC.MODEL_FILE_EXT}`))
          await save();
        else {
          ui.dialog({title: WARNING.TITLE})
            .add(ui.label(WARNING.OVERWRITE_FILE))
            .onOK(async () => await save())
            .show();
        }
      }, undefined, HINT.SAVE_MY)
      .show();
  }; // saveToMyFiles

  /** Set IVP code editor state */
  private async setState(state: EDITOR_STATE,
    toClearStartingInputs: boolean = true, text?: string | undefined): Promise<void> {
    this.toChangeSolutionViewerProps = true;
    this.isModelChanged = false;
    this.editorState = state;
    this.updateBtnFilePath = null;
    this.updateBtn.hidden = true;
    this.updateSaveToModelCatalogWidget(true);
    this.solutionTable = DG.DataFrame.create();
    this.solverView.dataFrame = this.solutionTable;
    this.solverView.helpUrl = getLink(state);

    if (toClearStartingInputs)
      this.startingInputs = null;

    const {basicSetup, EditorState, python, autocompletion} = await getCM();
    const newState = EditorState.create({
      doc: text ?? MODEL_BY_STATE.get(state) as string,
      extensions: [basicSetup, python(), autocompletion({override: [contrCompletions]})],
    });

    this.editorView!.setState(newState);

    // set path
    if (state !== EDITOR_STATE.FROM_FILE)
      this.entityPath = `${stateToPath(state)}`;

    // save model to recent
    switch (state) {
    case EDITOR_STATE.EMPTY:
      this.clearSolution();
      break;

    case EDITOR_STATE.FROM_FILE:
      await this.runSolving();
      break;

    case EDITOR_STATE.BASIC_TEMPLATE:
      await this.runSolving();
      break;

    case EDITOR_STATE.ADVANCED_TEMPLATE:
    case EDITOR_STATE.EXTENDED_TEMPLATE:
      await this.saveModelToRecent(state, false);
      await this.runSolving();
      break;

    default:
      await this.saveModelToRecent(state, false);
      await this.runSolving();
      break;
    }

    this.isStartingRun = false;
  }; // setState

  /** Overwrite the editor content */
  private async overwrite(state?: EDITOR_STATE): Promise<void> {
    if (this.toShowWarning && this.isModelChanged) {
      const boolInput = ui.input.bool(
        WARNING.CHECK, {
          value: true,
          onValueChanged: () => this.toShowWarning = !this.toShowWarning,
        },
      );
      const dlg = ui.dialog({title: WARNING.TITLE, helpUrl: LINK.DIF_STUDIO_REL});
      this.solverView.append(dlg);

      dlg.add(ui.label(WARNING.OVERWRITE_MODEL))
        .add(boolInput.root)
        .onCancel(() => dlg.close())
        .onOK(async () => {
          if (state === undefined)
            await this.loadFn();
          else
            this.setState(state ?? EDITOR_STATE.EMPTY);
        })
        .show();
    } else if (state === undefined)
      await this.loadFn();
    else
      this.setState(state ?? EDITOR_STATE.EMPTY);
  }; // overwrite

  /** Get JS-script for solving the current IVP */
  private async exportToJS(): Promise<void> {
    try {
      const ivp = getIVP(this.editorView!.state.doc.toString());
      await this.tryToSolve(ivp);
      const scriptText = getScriptLines(ivp, true, true).join('\n');
      const script = DG.Script.create(scriptText);
      const sView = DG.ScriptView.create(script);
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(sView);
    } catch (err) {
      this.processError(err);
    }
  }; // exportToJS

  /** True if `path` is registered in the Library manifest. A missing or
   *  unparseable manifest is treated as "not listed" so callers fall back to
   *  the regular save flow. */
  private async isPathInLibraryManifest(path: string): Promise<boolean> {
    const manifestPath = `${PATH.LIBRARY_FOLDER}/${PATH.EXTERNAL_MODELS_JSON}`;
    if (!(await grok.dapi.files.exists(manifestPath)))
      return false;
    try {
      const text = await grok.dapi.files.readAsText(manifestPath);
      const parsed = JSON.parse(text);
      return Array.isArray(parsed?.models) && parsed.models.some((m: any) => m?.path === path);
    } catch {
      return false;
    }
  }

  /** Ask the user whether to save a duplicate copy of a model already in the
   *  Library. Resolves to true on OK and false on Cancel/dismiss. */
  private confirmSaveDuplicateInLibrary(): Promise<boolean> {
    return new Promise<boolean>((resolve) => {
      let decided = false;
      ui.dialog({title: WARNING.TITLE})
        .add(ui.label(WARNING.MODEL_IN_LIBRARY))
        .onOK(() => {
          decided = true;
          resolve(true);
        })
        .onCancel(() => {
          if (!decided) resolve(false);
        })
        .show();
    });
  }

  /** Save the current model to the Library folder and register it in
   *  external-models.json. Guarded against re-entry: rapid double-clicks while
   *  the previous save is still awaiting `writeAsText` would otherwise create
   *  multiple `Name(N).ivp` copies and emit a balloon flow. After a successful
   *  save the icon is disabled until the user makes further edits. When the
   *  current model is already registered in the Library, the user is asked
   *  whether to save a duplicate copy under a fresh `Name(N).ivp` name. */
  private async saveModelToLibrary(): Promise<void> {
    if (this.isSavingToLibrary)
      return;
    this.isSavingToLibrary = true;
    // Disable the icon as immediate feedback that the click was registered.
    // Re-enabled below only on the dialog-cancel path; success keeps it disabled
    // until the user makes new edits, errors are handled by `processError`.
    this.updateSaveToModelCatalogWidget(false);
    let progress: DG.TaskBarProgressIndicator | null = null;
    try {
      const model = this.editorView!.state.doc.toString();
      const ivp = getIVP(model);
      await this.tryToSolve(ivp);

      const lowerMain = this.mainPath.toLowerCase();
      const fromFile = this.mainPath.includes(PATH.FILE) && lowerMain.includes(PATH.APP_DATA_MATCH);

      let targetPath!: string;
      let createdFileName: string | null = null;
      let createNewFile = !fromFile;

      if (fromFile) {
        const rel = this.mainPath.slice(PATH.FILE.length + 1);
        const firstDot = rel.indexOf('.');
        const existingTarget = (firstDot > 0) ? `${rel.slice(0, firstDot)}:${rel.slice(firstDot + 1)}` : rel;
        if (await this.isPathInLibraryManifest(existingTarget)) {
          if (!(await this.confirmSaveDuplicateInLibrary())) {
            this.updateSaveToModelCatalogWidget(true);
            return;
          }
          createNewFile = true;
        } else
          targetPath = existingTarget;
      }

      // Visible "I'm working" feedback starts only after the optional confirm
      // dialog is resolved — we don't want the top-bar progress running while
      // we wait on the user to click Yes/Cancel.
      progress = DG.TaskBarProgressIndicator.create('Saving to Library...');

      if (createNewFile) {
        const folder = PATH.LIBRARY_FOLDER;
        const baseName = sanitizeModelFileName(ivp.name ?? '');
        let existingNames: string[] = [];
        try {
          const list = await grok.dapi.files.list(folder, false, MISC.MODEL_FILE_EXT);
          existingNames = list.map((f) => f.fileName);
        } catch {
          existingNames = [];
        }
        const freeName = unusedFileName(baseName, existingNames);
        createdFileName = `${freeName}.${MISC.MODEL_FILE_EXT}`;
        targetPath = `${folder}/${createdFileName}`;
        await grok.dapi.files.writeAsText(targetPath, model);
        setCachedModelContent(targetPath, model);
      }

      const manifestPath = `${PATH.LIBRARY_FOLDER}/${PATH.EXTERNAL_MODELS_JSON}`;
      const manifest: {models: {path: string, icon: string}[]} = {models: []};

      if (await grok.dapi.files.exists(manifestPath)) {
        try {
          const text = await grok.dapi.files.readAsText(manifestPath);
          const parsed = JSON.parse(text);
          if (Array.isArray(parsed?.models))
            manifest.models = parsed.models;
        } catch {
          // keep default empty
        }
      }

      const alreadyListed = manifest.models.some((m) => m?.path === targetPath);
      if (!alreadyListed)
        manifest.models.push({path: targetPath, icon: 'default.png'});

      await grok.dapi.files.writeAsText(manifestPath, JSON.stringify(manifest, null, 2));
      invalidateFolderListing(`${PATH.LIBRARY_FOLDER}/`);

      // A new file was created — rebind the editor to work with it (mirrors saveToMyFiles):
      // Update button writes back to this path, the URL points at the new file, and a
      // Recent entry is added so subsequent reopens are one click away.
      if (createdFileName !== null) {
        await this.saveModelToRecent(targetPath, true);
        this.mainPath = `${PATH.FILE}/${targetPath.replace(':', '.')}`;
        this.entityPath = '';
        this.toChangePath = true;
        this.solverView.path = `${this.mainPath}${this.entityPath}`;
        this.updateBtnFilePath = targetPath;
        this.updateBtn.hidden = true;
        grok.shell.info(`Saved to Library as ${createdFileName}`);
      } else
        grok.shell.info('Registered in Library');

      grok.events.fireCustomEvent(LIBRARY_CHANGED_EVENT, null);
    } catch (err) {
      this.processError(err);
    } finally {
      progress?.close();
      this.isSavingToLibrary = false;
    }
  } // saveModelToLibrary

  /** Set multi-axis line chart with the solution */
  private setSolutionViewer(): void {
    this.solutionViewer = DG.Viewer.lineChart(this.solutionTable,
      getLineChartOptions(this.solutionTable.columns.names()));

    this.viewerDockNode = this.solverView.dockManager.dock(
      this.solutionViewer,
      DG.DOCK_TYPE.TOP,
      this.solverView.dockManager.findNode(this.solverView.grid.root),
      TITLE.MULTI_AXIS,
      this.uiOpts.graphsDockRatio,
    );

    removeTitle(this.viewerDockNode);
  } // setSolutionViewer

  /** Check that the main line chart in the valid position */
  private isSolutionViewerPositionValid(): boolean {
    if (this.solutionViewer == null)
      return false;

    if (this.viewerDockNode == null)
      return false;

    return (this.viewerDockNode.parent != null);
  }

  /** Solve IVP */
  private async solve(ivp: IVP, inputsPath: string): Promise<void> {
    if (this.toPreventSolving)
      return;

    const customSettings = (ivp.solverSettings !== DEFAULT_SOLVER_SETTINGS);

    try {
      const start = ivp.arg.initial.value;
      const finish = ivp.arg.final.value;
      const step = ivp.arg.step.value;

      if (start >= finish)
        return;

      if ((step <= 0) || (step > finish - start))
        return;

      // Only after the checks: a shared link must not carry inputs that were not solved
      if (this.toChangePath)
        this.solverView.path = `${this.mainPath}${this.entityPath}${PATH.PARAM}${inputsPath}`;

      if (this.toCheckPerformance && !customSettings)
        ivp.solverSettings = `{maxTimeMs: ${this.secondsLimit * 1000}}`;

      const params = getScriptParams(ivp);
      const ivpWW = getIvp2WebWorker(ivp);
      const inputVector = getInputVector(params, ivp);
      const pipeline = getPipelineCreator(ivp).getPipeline(inputVector);
      const solutionArrs = applyPipeline(pipeline, ivpWW, inputVector);

      if (!customSettings)
        ivp.solverSettings = DEFAULT_SOLVER_SETTINGS;

      if (this.solutionViewer) {
        const options = this.solutionViewer.getOptions().look;

        if (Object.keys(options).includes('segmentColumnName')) {
          this.solutionViewer.setOptions({
            segmentColumnName: '',
          });
        }
      }

      const outputNames = getOutputNames(ivp);
      this.solutionTable = DG.DataFrame.fromColumns(
        outputNames.map((n, i) => DG.Column.fromFloat64Array(n, solutionArrs[i])),
      );
      this.solutionTable.name = ivp.name;

      if (ivp.updates !== null) {
        const argArr = solutionArrs[0];
        const rowCount = argArr.length;
        const step = argArr[1] - argArr[0];
        const boundaryThreshold = step * 0.6;
        const stageNames = [ivp.arg.updateName ?? INCEPTION, ...ivp.updates.map((u) => u.name)];
        const stageCol = new Array<string>(rowCount);
        let stageIdx = 0;
        stageCol[0] = stageNames[0];
        for (let i = 1; i < rowCount; ++i) {
          if (argArr[i] - argArr[i - 1] < boundaryThreshold && stageIdx < stageNames.length - 1)
            ++stageIdx;
          stageCol[i] = stageNames[stageIdx];
        }
        this.solutionTable.columns.add(DG.Column.fromStrings(STAGE_COL_NAME, stageCol));
      }

      if (hasNaN(this.solutionTable)) {
        grok.shell.warning(ERROR_MSG.NANS_OBTAINED);
        this.solutionTable = getReducedTable(this.solutionTable);
      }

      this.solverView.dataFrame = this.solutionTable;
      this.solverView.name = this.solutionTable.name;

      if (ivp.updates) {
        this.solverView.grid.columns.setVisible([this.solutionTable.columns.names()[0]]);
        this.solverView.grid.columns.setVisible(this.solutionTable.columns.names()
          .filter((name) => name !== STAGE_COL_NAME));
      }

      // Update the main graph
      if (!this.solutionViewer)
        this.setSolutionViewer();
      else {
        this.solutionViewer.dataFrame = this.solutionTable;

        if (ivp.updates) {
          this.solutionViewer.setOptions({
            segmentColumnName: STAGE_COL_NAME,
          });
        }

        if (this.toChangeSolutionViewerProps) {
          this.solutionViewer.setOptions(getLineChartOptions(this.solutionTable.columns.names()));
          this.toChangeSolutionViewerProps = false;
        }
      }

      // Update the facet grid plot
      if (this.solutionTable.columns.length > MAX_LINE_CHART) {
        if (!this.facetGridDiv && this.solutionViewer) {
          this.facetGridDiv = this.getFacetPlot();

          if (this.facetDockTimer !== null)
            clearTimeout(this.facetDockTimer);
          this.facetReadyPromise = new Promise<void>((resolve) => {
            this.facetDockTimer = window.setTimeout( () => {
              this.facetDockTimer = null;
              try {
                if (!this.isSolutionViewerPositionValid()) {
                  this.solutionViewer.close();
                  this.viewerDockNode.container.destroy();
                  this.setSolutionViewer();
                }

                this.facetGridNode = this.solverView.dockManager.dock(
                  this.facetGridDiv,
                  DG.DOCK_TYPE.FILL,
                  this.viewerDockNode,
                  TITLE.FACET,
                );
              } catch (err) {}
              resolve();
            }, UI_TIME.FACET_DOCKING);
          });
        } else
          this.facetPlots.forEach((plot) => plot.dataFrame = this.solutionTable);
      } else
        this.removeFacetGrid();

      this.isSolvingSuccess = true;
      this.solvePane.header.hidden = false;
      this.toSwitchToModelTab = false;
    } catch (error) {
      if (error instanceof CallbackAction) {
        this.isSolvingSuccess = true;
        this.solvePane.header.hidden = false;

        if (this.toShowPerformanceDlg && !customSettings) {
          ivp.solverSettings = DEFAULT_SOLVER_SETTINGS;
          this.showPerformanceDlg(ivp, inputsPath);
        } else
          grok.shell.warning(error.message);
      } else {
        this.clearSolution();
        this.isSolvingSuccess = false;

        if (error instanceof Error) {
          if (error.message.includes(MISC.IS_NOT_DEF))
            throw getIsNotDefined(error.message);
          else if (error.message.includes(MISC.UNEXPECTED))
            throw getUnexpected(error.message);
          else if (error.message.includes(MISC.PROP_OF_NULL))
            throw getNullOutput();
          else
            grok.shell.error(error.message);
        } else
          grok.shell.error(ERROR_MSG.SCRIPTING_ISSUE);
      }
    }
  }; // solve

  /** Return inputs form */
  private getInputsForm() {
    const form = ui.form([]);
    const miscInputs = this.inputsByCategories.get(TITLE.MISC);

    if (this.inputsByCategories.size === 1)
      miscInputs.forEach((input) => form.append(input.root));
    else {
      if (this.topCategory !== null) {
        form.append(ui.h2(this.topCategory));

        this.inputsByCategories.get(this.topCategory).forEach((inp) => {form.append(inp.root);});
      }

      this.inputsByCategories.forEach((inputs, category) => {
        if ((category !== TITLE.MISC) && (category !== this.topCategory)) {
          form.append(getCategoryWidget(category, inputs));
          inputs.forEach((inp) => {form.append(inp.root);});
        }
      });

      if ((miscInputs.length > 0) && (this.topCategory !== TITLE.MISC)) {
        form.append(getCategoryWidget(TITLE.MISC, miscInputs));
        miscInputs.forEach((inp) => {form.append(inp.root);});
      }
    }

    form.style.height = '100%';

    return form;
  } // getInputsForm

  /** Run solving the current IVP */
  private async runSolving(): Promise<void> {
    this.isModelChanged = false;

    try {
      const ivp = getIVP(this.editorView!.state.doc.toString());
      this.removeFacetGrid();
      await this.generateInputs(ivp);

      if (this.isSolvingSuccess) {
        this.toChangeInputs = false;
        this.tabControl.currentPane = this.solvePane;

        if (this.prevInputsNode !== null)
          this.inputsPanel.removeChild(this.prevInputsNode);

        const form = this.getInputsForm();
        this.prevInputsNode = this.inputsPanel.appendChild(form);

        if (this.isEditState)
          setTimeout(() => this.tabControl.currentPane = this.editPane, 5);
      }
    } catch (error) {
      if (error instanceof CallbackAction)
        grok.shell.warning(error.message);
      else
        this.processError(error);
    }
  }; // runSolving

  /** Clear solution table & viewer */
  private clearSolution() {
    this.solutionTable = DG.DataFrame.create();
    this.solverView.dataFrame = this.solutionTable;
    //this.setCallWidgetsVisibility(false);

    if (this.toSwitchToModelTab) {
      //this.tabControl.currentPane = this.editPane;

      if (this.prevInputsNode !== null)
        this.inputsPanel.removeChild(this.prevInputsNode);
      this.prevInputsNode = null;
    }

    if (this.solutionViewer && this.viewerDockNode) {
      this.removeFacetGrid();
      this.solverView.dockManager.close(this.viewerDockNode);
      this.solutionViewer = null;
      this.solverView.path = PATH.EMPTY;
    }
  } // clearSolution

  /** Generate model inputs */
  private async generateInputs(ivp: IVP): Promise<void> {
    /** Return options with respect to the model input specification */
    const getOptions = (name: string, modelInput: Input, modelBlock: string) => {
      const options: DG.IProperty = {
        name: name,
        defaultValue: modelInput.value,
        type: DG.TYPE.FLOAT,
        inputType: INPUT_TYPE.FLOAT,
      };

      if (modelInput.annot !== null) {
        let annot = modelInput.annot;
        let descr: string | undefined = undefined;

        let posOpen = annot.indexOf(BRACKET_OPEN);
        let posClose = annot.indexOf(BRACKET_CLOSE);

        if (posOpen !== -1) {
          if (posClose === -1) {
            throw new ModelError(
              `${ERROR_MSG.MISSING_CLOSING_BRACKET}. Correct annotation in the **${modelBlock}** block.`,
              LINK.INTERFACE,
              annot,
            );
          }

          descr = annot.slice(posOpen + 1, posClose);

          annot = annot.slice(0, posOpen);
        }

        posOpen = annot.indexOf(BRACE_OPEN);
        posClose = annot.indexOf(BRACE_CLOSE);

        if (posOpen >= posClose) {
          throw new ModelError(
            `${ERROR_MSG.INCORRECT_BRACES_USE}. Correct annotation in the ***${modelBlock}** block.`,
            LINK.INTERFACE,
            annot,
          );
        }

        let pos: number;
        let key: string;
        let val;

        annot.slice(posOpen + 1, posClose).split(ANNOT_SEPAR).forEach((str) => {
          pos = str.indexOf(CONTROL_SEP);

          if (pos === -1) {
            throw new ModelError(
              `${ERROR_MSG.MISSING_COLON}. Correct annotation in the **${modelBlock}** block.`,
              LINK.INTERFACE,
              annot,
            );
          }

          key = str.slice(0, pos).trim();
          val = str.slice(pos + 1).trim();

          // @ts-ignore
          options[key !== 'caption' ? key : 'friendlyName'] = strToVal(val);
        });

        options.description = descr ?? '';
        options.name = options.friendlyName ?? options.name;
        options.friendlyName = options.name;
      }

      if (this.startingInputs) {
        options.defaultValue = this.startingInputs
          .get(options.name!.replace(' ', '').toLowerCase()) ?? options.defaultValue;
        modelInput.value = options.defaultValue;
      }

      return options;
    }; // getOptions

    const inputsByCategories = new Map<string, DG.InputBase[]>();
    const toSaveInputs = ivp.inputsLookup !== null;
    this.topCategory = null;
    this.inputByName = toSaveInputs ? new Map<string, DG.InputBase>() : null;
    inputsByCategories.set(TITLE.MISC, []);
    let options: DG.IProperty;

    /** Pull input to appropriate category & add tooltip */
    const categorizeInput = (options: DG.IProperty, input: DG.InputBase) => {
      const category = options.category;

      if (category === undefined)
        inputsByCategories.get(TITLE.MISC)?.push(input);
      else if (inputsByCategories.has(category))
        inputsByCategories.get(category)!.push(input);
      else
        inputsByCategories.set(category, [input]);

      input.setTooltip(options.description!);
    };

    /** Save input */
    const saveInput = (name: string, input: DG.InputBase) => {
      if (toSaveInputs)
        this.inputByName.set(name, input);
    };

    /** Return line with inputs names & values */
    const getInputsPath = () => {
      let line = '';

      inputsByCategories.forEach((inputs, cat) => {
        if (cat !== TITLE.MISC)
          inputs.forEach((input) => {line += `${PATH.AND}${input.caption.replace(' ', '')}${PATH.EQ}${input.value}`;});
      });

      inputsByCategories.get(TITLE.MISC)!.forEach((input) => {
        line += `${PATH.AND}${input.caption.replace(' ', '')}${PATH.EQ}${input.value}`;
      });

      return line.slice(1); // we ignore 1-st '&'
    };

    // Inputs for argument. Lookup keys use the script-form names (`_t0`/`_t1`/`_h`) so the values
    // lookup matches the dataframe columns by the same names the model and RFV use.
    const argLookupKey: ArgSpec<string> = {
      initial: `_${ivp.arg.name}0`, final: `_${ivp.arg.name}1`, step: '_h',
    };
    const argKeys = ARG_INPUT_KEYS as (keyof ArgSpec<unknown>)[];
    const argDefaults: ArgSpec<number> = {
      initial: ivp.arg.initial.value, final: ivp.arg.final.value, step: ivp.arg.step.value,
    };
    const argOptions = {} as ArgSpec<DG.IProperty>;
    const argCaptions = {} as ArgSpec<string>;
    const argInputs = {} as ArgSpec<DG.InputBase>;

    for (const key of argKeys) {
      argOptions[key] = getOptions(key, ivp.arg[key], CONTROL_EXPR.ARG);
      argCaptions[key] = argOptions[key].friendlyName ?? argOptions[key].name!;
    }

    /** Return the current argument range of the model */
    const getArgValues = (): ArgSpec<number> => ({
      initial: ivp.arg.initial.value, final: ivp.arg.final.value, step: ivp.arg.step.value,
    });

    // The parser rejects an invalid range in the model text, so here it can only come from the link
    const linkIssue = getArgIssue(getArgValues(), argCaptions);
    if (linkIssue !== null) {
      for (const key of argKeys) {
        ivp.arg[key].value = argDefaults[key];
        argOptions[key].defaultValue = argDefaults[key];
      }
      grok.shell.warning(`Invalid ${linkIssue.culprit} in the link (${linkIssue.shortRule}). ` +
        ERROR_MSG.LINK_DEFAULTS_USED);
    }

    /** Solve the model; with an invalid argument range, keep the previous solution and say why */
    const trySolve = () => {
      const issue = getArgIssue(getArgValues(), argCaptions);
      if (issue !== null)
        grok.shell.warning(`${issue.rule}. ${ERROR_MSG.PREV_SOLUTION_SHOWN}`);
      else
        this.solve(ivp, getInputsPath());
    };

    for (const key of argKeys) {
      options = argOptions[key];
      const input = ui.input.forProperty(DG.Property.fromOptions(options));
      input.caption = argCaptions[key];
      argInputs[key] = input;

      DG.debounce(input.onChanged, UI_TIME.SOLVE_DEBOUNCE_MS).subscribe((value) => {
        if (value !== null) {
          ivp.arg[key].value = value;
          // The range constraints involve all three inputs, so a change may set or clear the others' marks
          argKeys.forEach((k) => argInputs[k].validate());
          trySolve();
        }
      });

      categorizeInput(options, input);
      saveInput(argLookupKey[key], input);
    }

    for (const key of argKeys) {
      argInputs[key].addValidator((value) => {
        const values: ArgSpec<number> = {
          initial: argInputs.initial.value, final: argInputs.final.value, step: argInputs.step.value,
        };
        values[key] = Number(value); // the edited value may not be committed to the input yet
        const issue = getArgIssue(values, argCaptions);
        return (issue !== null) && issue.keys.includes(key) ? issue.rule : null;
      });
    }

    // Inputs for initial values
    ivp.inits.forEach((val, key) => {
      options = getOptions(key, val, CONTROL_EXPR.INITS);
      const input = ui.input.forProperty(DG.Property.fromOptions(options));
      input.caption = options.friendlyName ?? options.name;

      DG.debounce(input.onChanged, UI_TIME.SOLVE_DEBOUNCE_MS).subscribe((value) => {
        if (value !== null) {
          ivp.inits.get(key)!.value = value;
          trySolve();
        }
      });

      categorizeInput(options, input);
      saveInput(key, input);
    });

    // Inputs for parameters
    if (ivp.params !== null) {
      ivp.params.forEach((val, key) => {
        options = getOptions(key, val, CONTROL_EXPR.PARAMS);
        const input = ui.input.forProperty(DG.Property.fromOptions(options));
        input.caption = options.friendlyName ?? options.name;

        DG.debounce(input.onChanged, UI_TIME.SOLVE_DEBOUNCE_MS).subscribe((value) => {
          if (value !== null) {
            ivp.params!.get(key)!.value = value;
            trySolve();
          }
        });

        categorizeInput(options, input);
        saveInput(key, input);
      });
    }

    // Inputs for loop
    if (ivp.loop !== null) {
      options = getOptions(SCRIPTING.COUNT, ivp.loop.count, CONTROL_EXPR.LOOP);
      options.inputType = INPUT_TYPE.INT; // since it's an integer
      options.type = DG.TYPE.INT; // since it's an integer
      const input = ui.input.forProperty(DG.Property.fromOptions(options));
      input.caption = options.friendlyName ?? options.name;

      DG.debounce(input.onChanged, UI_TIME.SOLVE_DEBOUNCE_MS).subscribe((value) => {
        if (value !== null) {
          ivp.loop!.count.value = value;
          trySolve();
        }
      });

      categorizeInput(options, input);
      saveInput(LOOP.COUNT_NAME, input);
    }

    if (this.toRunWhenFormCreated)
      await this.solve(ivp, getInputsPath());

    this.inputsByCategories = inputsByCategories;

    if (toSaveInputs)
      await this.setLookupChoiceInput(ivp.inputsLookup);
  } // getInputsUI

  /** Set behavior of the values lookup input */
  private async setLookupChoiceInput(inputsLookup: string) {
    const lookupInfo = getLookupsInfo(inputsLookup);

    if (lookupInfo === null)
      return;

    const inputsDf = await getInputsTable(lookupInfo.choices);

    if (inputsDf === null)
      return;

    const cols = inputsDf.columns;
    const rowCount = inputsDf.rowCount;

    const inpSetsNames = cols.byIndex(INPUTS_DF.INPUT_SETS_COL_IDX).toList();
    const choices = [MISC.DEFAULT as string].concat(inpSetsNames);

    const defaultInputs = new Map<string, number>();
    let firstInput: DG.InputBase | null = null;

    this.inputByName.forEach((input, name) => {
      if (firstInput === null)
        firstInput = input;

      defaultInputs.set(name, input.value);
    });

    const tableInputs = new Map<string, Map<string, number>>(); // set <-> {(input <-> value)}
    const colsRaw = new Map<string, LookupData>();

    for (const col of cols) {
      if (col.isNumerical) {
        colsRaw.set(col.name, {
          arr: col.getRawData(),
          format: col.meta.format,
        });
      }
    }

    for (let row = 0; row < rowCount; ++row) {
      const inputs = new Map<string, number>();
      colsRaw.forEach((info, name) => inputs.set(name, getFormatted(info.arr[row], info.format)));
      tableInputs.set(inpSetsNames[row], inputs);
    }

    const applyLookup = (value: string) => {
      this.toPreventSolving = true;

      if (value === MISC.DEFAULT)
        this.inputByName.forEach((input, name) => input.value = defaultInputs.get(name));
      else {
        const colInputs = tableInputs.get(value);
        // Match by exact name, then `_`-flexibly so a `_t0` input also accepts a legacy `t0` column.
        this.inputByName.forEach((input, name) =>
          input.value = colInputs.get(name) ?? colInputs.get(name.replace(/^_/, '')) ?? input.value);
      }

      this.toPreventSolving = false;
      firstInput.value = firstInput.value;
    };

    // create input for lookup table use
    const lookupChoiceInput = ui.input.choice<string>(lookupInfo.caption, {
      items: choices,
      nullable: false,
      value: choices[0],
      tooltipText: lookupInfo.tooltip,
      onValueChanged: (value) => applyLookup(value),
    });

    const initialValue = lookupChoiceInput.value;
    if (this.startingInputs === null && initialValue !== null && initialValue !== MISC.DEFAULT)
      applyLookup(initialValue);

    this.topCategory = lookupInfo.category;
    const catorizedInputs = this.inputsByCategories.get(lookupInfo.category);

    if (catorizedInputs !== undefined)
      this.inputsByCategories.set(lookupInfo.category, [lookupChoiceInput as DG.InputBase].concat(catorizedInputs));
    else
      this.inputsByCategories.set(lookupInfo.category, [lookupChoiceInput]);
  } // setLookupChoiceInput

  /** Run sensitivity analysis */
  private async runSensitivityAnalysis(): Promise<void> {
    try {
      const ivp = getIVP(this.editorView!.state.doc.toString());
      await this.tryToSolve(ivp);
      const scriptText = getScriptLines(ivp, true, true).join('\n');
      const script = DG.Script.create(scriptText);
      await SensitivityAnalysisView.fromEmpty(script, {
        inputsLookup: ivp.inputsLookup !== null ? ivp.inputsLookup : undefined,
        diffGrok: {
          ivp: ivp,
          ivpWW: getIvp2WebWorker(ivp),
          pipelineCreator: getPipelineCreator(ivp),
        },
      });
    } catch (err) {
      this.processError(err);
    }
  }

  /** Run fitting */
  private async runFitting(): Promise<void> {
    try {
      const ivp = getIVP(this.editorView!.state.doc.toString());
      await this.tryToSolve(ivp);
      const scriptText = getScriptLines(ivp, true, true).join('\n');
      const script = DG.Script.create(scriptText);

      await FittingView.fromEmpty(script, {
        inputsLookup: ivp.inputsLookup !== null ? ivp.inputsLookup : undefined,
        diffGrok: {
          ivp: ivp,
          ivpWW: getIvp2WebWorker(ivp),
          pipelineCreator: getPipelineCreator(ivp),
        },
      });
    } catch (err) {
      this.processError(err);
    }
  }

  /** Try to solve IVP */
  private async tryToSolve(ivp: IVP): Promise<void> {
    const optionsBuf = ivp.solverSettings;
    ivp.solverSettings = getTryRunOptions(ivp.solverSettings);

    try {
      const scriptText = getScriptLines(ivp, true, true).join('\n');
      ivp.solverSettings = optionsBuf;
      const script = DG.Script.create(scriptText);

      // try to call computations - correctness check
      const params = getScriptParams(ivp);
      const call = script.prepare(params);
      await call.call();
    } catch (error) {
      if (!(error instanceof CallbackAction)) {
        this.clearSolution();
        this.isSolvingSuccess = false;

        if (error instanceof Error) {
          if (error.message.includes(MISC.IS_NOT_DEF))
            throw getIsNotDefined(error.message);
          else if (error.message.includes(MISC.UNEXPECTED))
            throw getUnexpected(error.message);
          else
            grok.shell.error(error.message);
        } else
          grok.shell.error(ERROR_MSG.SCRIPTING_ISSUE);
      }
    }
  }

  /** Close previously opened performance dialog */
  private closePerformanceDlg(): void {
    this.performanceDlg?.close();
    this.performanceDlg = null;
  }

  /** Show performance dialog */
  private showPerformanceDlg(ivp: IVP, inputsPath: string): DG.Dialog {
    this.closePerformanceDlg();
    this.performanceDlg = ui.dialog({title: WARNING.TITLE, helpUrl: LINK.DIF_STUDIO_REL});
    this.solverView.append(this.performanceDlg);

    const opts = {
      name: WARNING.TIME_LIM,
      defaultValue: this.secondsLimit,
      inputType: INPUT_TYPE.INT,
      min: UI_TIME.SOLV_TIME_MIN_SEC,
      description: HINT.MAX_TIME,
      showPlusMinus: true,
      units: WARNING.UNITS,
    };
    const maxTimeInput = ui.input.forProperty(DG.Property.fromOptions(opts));

    maxTimeInput.onInput.subscribe(() => {
      if (maxTimeInput.value >= UI_TIME.SOLV_TIME_MIN_SEC)
        this.secondsLimit = maxTimeInput.value;
      else maxTimeInput.value = this.secondsLimit;
    });

    this.performanceDlg.add(ui.label(`Max time exceeded (${this.secondsLimit} sec.). ${WARNING.CONTINUE}`))
      .onCancel(() => this.performanceDlg!.close())
      .onOK(async () => {
        ivp.solverSettings = DEFAULT_SOLVER_SETTINGS;
        this.performanceDlg!.close();
        setTimeout(async () => await this.solve(ivp, inputsPath), 20);
        ;
      })
      .show();

    this.performanceDlg.add(ui.form([maxTimeInput]));
    ui.tooltip.bind(this.performanceDlg.getButton('OK'), HINT.CONTINUE);
    ui.tooltip.bind(this.performanceDlg.getButton('CANCEL'), HINT.ABORT);

    return this.performanceDlg;
  } // showPerformanceDlg

  /** Browse tree */
  private async createTree(browsing?: Browsing) {
    if (browsing) {
      this.browsePanel = browsing.browsePanel;
      this.appTreeResolver = () => browsing.treeNode;
    } else {
      this.browsePanel = grok.shell.browsePanel;
      this.appTreeResolver = () => {
        const bp = grok.shell.browsePanel;
        const appsGroup = bp.mainTree.getOrCreateGroup(TITLE.APPS, null, false);
        const computeGroup = appsGroup.getOrCreateGroup(TITLE.COMP, null, false);
        return computeGroup.getOrCreateGroup(TITLE.DIF_ST);
      };
    }
    this.appTree = this.appTreeResolver();

    if (this.appTree.items.length > 0)
      this.recentFolder = this.appTree.getOrCreateGroup(TITLE.RECENT, null, false);
    else {
      const templatesFolder = this.getFolderWithBultInModels(TEMPLATE_TITLES, TITLE.TEMPL);
      const examplesFolder = this.getLibraryFolder();
      this.librarySub?.unsubscribe();
      // Stay subscribed across browse-panel rebuilds (e.g. toolbox toggled, layout
      // reset). refreshLibraryFolder() re-resolves the tree on each fire, so we
      // never bail out on a transient disconnect — the previous bail-out caused
      // saves to silently skip the refresh once the user toggled the toolbox.
      this.librarySub = grok.events.onCustomEvent(LIBRARY_CHANGED_EVENT).subscribe(() => {
        void this.refreshLibraryFolder();
        DiffStudio.notifyDataChanged('library');
      });

      const putModelsToFolder = (models: TITLE[], folder: DG.TreeViewGroup, section: TITLE) => {
        models.forEach((name) => this.putBuiltInModelToFolder(name, folder, section));
      };

      putModelsToFolder(TEMPLATE_TITLES, templatesFolder, TITLE.TEMPL);
      putModelsToFolder(EXAMPLE_TITLES, examplesFolder, TITLE.LIBRARY);
      await this.addExternalModelsToFolder(examplesFolder);

      this.recentFolder = this.getFolderWithRecentModels();

      // Add recent models to the Recent folder
      try {
        const recentDf = await getCachedRecentModelsTable();
        const size = recentDf.rowCount;
        if (size > 0) {
          const infoCol = recentDf.col(TITLE.INFO);
          const isCustomCol = recentDf.col(TITLE.IS_CUST);

          if ((infoCol === null) || (isCustomCol === null))
            throw new Error('corrupted data file');

          const uniqueFolders = new Set<string>();
          for (let i = 0; i < size; ++i) {
            if (isCustomCol.get(i)) {
              const p: string = infoCol.get(i);
              const idx = p.lastIndexOf('/');
              if (idx >= 0)
                uniqueFolders.add(p.slice(0, idx + 1));
            }
          }
          for (const f of uniqueFolders)
            prefetchFolderListing(f);

          // Prewarm content cache for custom recent paths so tree-clicks open instantly
          for (let i = 0; i < size; ++i) {
            if (isCustomCol.get(i))
              void loadModelContent(infoCol.get(i));
          }

          for (let i = 0; i < size; ++i) {
            if (isCustomCol.get(i))
              await this.putCustomModelToRecents(infoCol.get(i));
            else
              this.putBuiltInModelToFolder(infoCol.get(i), this.recentFolder, TITLE.RECENT);
          }
        }
      } catch (err) {
        grok.shell.warning(`Failed to open recents: ${(err instanceof Error) ? err.message : 'platfrom issue'}`);
      };

      this.setupTreeItemSelection();
    }

    this.setupTreeContextMenu();
  } // createTree

  /** Wire the Browse-tree context menu for Diff Studio model items. Tree items are platform
   *  `d4-tree-view` nodes, so a raw DOM `contextmenu` listener never surfaces (the platform's own
   *  right-click flow suppresses it). Instead we add our items to the menu the platform is about to
   *  show via `grok.events.onContextMenu`, keyed on the item's `ItemPreviewMeta` (`node.value`). */
  private setupTreeContextMenu(): void {
    DiffStudio.ctxMenuSub?.unsubscribe();
    DiffStudio.ctxMenuSub = grok.events.onContextMenu.subscribe((e: any) => {
      const meta = e?.args?.item?.value as ItemPreviewMeta | undefined;
      const menu = e?.args?.menu as DG.Menu | undefined;
      if (!menu || !meta || !meta.kind)
        return;
      this.populateModelMenu(menu, meta);
    });
  } // setupTreeContextMenu

  /** Populate a context menu for a model item. Shared shape for every folder, consistent with the
   *  model cards: Run and Copy link always; Help for built-in (outside Recent) and external models;
   *  Settings… for external models. */
  private populateModelMenu(menu: DG.Menu, meta: ItemPreviewMeta): void {
    menu.item('Run', async () => {
      if (meta.kind === 'builtin') {
        DiffStudio.releaseSharedPreview();
        const solver = new DiffStudio(false);
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        grok.shell.addView(await solver.runSolverApp(undefined, meta.state) as DG.View, undefined, null, null);
      } else {
        const file = await getCachedFileInfo(meta.path);
        if (!file) {
          grok.shell.warning(`File not found: ${meta.path}`);
          return;
        }
        DiffStudio.releaseSharedPreview();
        const solver = new DiffStudio(false, true, true);
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        grok.shell.addView(await solver.getFilePreview(file, meta.path));
      }
    }, null, {description: 'Run model'});

    menu.item('Copy link', async () => {
      let url: string;
      if (meta.kind === 'builtin') {
        const linkSection = (meta.section === TITLE.RECENT) ?
          (TEMPLATE_TITLES.includes(meta.name) ? TITLE.TEMPL : TITLE.LIBRARY) :
          meta.section;
        url = `${window.location.origin}${PATH.APPS_DS}/${linkSection}/${meta.state}${PATH.PARAM}`;
      } else
        url = `${window.location.origin}/${PATH.FILE}/${meta.path.replace(':', '.')}`;
      await navigator.clipboard.writeText(url);
      grok.shell.info('Model link copied to clipboard');
    }, null, {description: 'Copy the model link to clipboard'});

    if (meta.kind === 'builtin' && meta.section !== TITLE.RECENT) {
      menu.item('Help', () => {
        grok.shell.windows.help.visible = true;
        grok.shell.windows.help.showHelp(getLink(meta.state));
      }, null, {description: 'Open help for this model'});
    } else if (meta.kind === 'external') {
      menu.item('Help', () => {
        if (meta.helpUrl)
          window.open(meta.helpUrl, '_blank');
        else
          grok.shell.warning('Help link is not defined. To set help, right click the model and select "Settings..."');
      }, null, {description: 'Open help in a new tab'});
      menu.item('Settings...', () => this.openExternalModelSettings(meta.path, meta.helpUrl), null,
        {description: 'Configure model properties'});
    }
  } // populateModelMenu

  /** Single, debounced subscription that opens the preview for the selected tree item.
   *  Replaces per-item `item.onSelected` handlers so that arrow-key navigation is not
   *  broken by focus-stealing previews fired on every node. The per-selection timer
   *  is cancellable by a following dblclick so that dblclick opens the full view
   *  without first racing against a preview. Focus restoration is armed for both
   *  items and folders so that the subsequent preview (item or folder gallery) does
   *  not trap focus in the preview view and break keyboard navigation. */
  private setupTreeItemSelection(): void {
    this.treeSelSub?.unsubscribe();
    this.treeSelSub = this.appTree!.rootNode.onSelectedNodeChanged.subscribe((node: any) => {
      if (!this.appTree?.root.isConnected) {
        this.treeSelSub?.unsubscribe();
        this.treeSelSub = null;
        return;
      }
      this.cancelPendingItemPreview();
      if (!node || !this.appTree.root.contains(node.root))
        return;

      this.armTreeFocusRestore();

      if (!node.root.classList?.contains('d4-tree-view-item'))
        return;
      const meta = node.value as ItemPreviewMeta | undefined;
      if (!meta || !meta.kind)
        return;
      this.pendingItemPreviewTimer = window.setTimeout(async () => {
        this.pendingItemPreviewTimer = null;
        await this.openItemPreview(meta);
      }, UI_TIME.DBL_CLICK_DELAY);
    });
  }

  /** Capture tree scroll position and arm a one-shot focus restore for the next view change. */
  private armTreeFocusRestore(): void {
    const panelRoot = this.appTree?.rootNode.root.parentElement;
    if (!panelRoot)
      return;
    this.restoreTreeFocus(panelRoot, panelRoot.scrollTop);
  }

  /** Cancel any preview that was scheduled by the centralized selection handler. */
  private cancelPendingItemPreview(): void {
    if (this.pendingItemPreviewTimer !== null) {
      clearTimeout(this.pendingItemPreviewTimer);
      this.pendingItemPreviewTimer = null;
    }
  }

  /** Open the preview for a tree item based on its `value` metadata. Focus restore
   *  is armed by the caller in `setupTreeItemSelection`, so no focus handling here. */
  private async openItemPreview(meta: ItemPreviewMeta): Promise<void> {
    // For file kinds, fetch the FileInfo before deciding cold/warm — both paths need it.
    let file: DG.FileInfo | null = null;
    if (meta.kind !== 'builtin') {
      file = await getCachedFileInfo(meta.path);
      if (!file)
        return;
    }

    // Reuse the shared preview if it's still attached to the DOM. A disconnected
    // root means the platform reclaimed the preview slot (e.g. full-view took over),
    // and we must rebuild from scratch.
    const existing = DiffStudio.sharedPreview;
    const isWarm = existing !== null && existing.solverView.root.isConnected;

    // Tree-click previews never write to Recent — that slot is reserved for
    // intentional opens (dblclick, Run, deep-link). Pass `addToRecent: false`.
    if (isWarm) {
      if (meta.kind === 'builtin')
        await existing!.applyState(meta.state);
      else
        await existing!.applyFile(file!, meta.path, false);
    } else {
      DiffStudio.releaseSharedPreview();
      const solver = new DiffStudio(false, true, true);
      const preview = meta.kind === 'builtin' ?
        await solver.applyState(meta.state) :
        await solver.applyFile(file!, meta.path, false);
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addPreview(preview);
      DiffStudio.sharedPreview = solver;
    }
  } // openItemPreview

  /** Return focus to the browse tree once the preview view takes over, and keep it
   *  there while the preview grid/renderer finishes loading (otherwise arrow keys
   *  would target the preview). */
  private restoreTreeFocus(panelRoot: HTMLElement, treeNodeY: number): void {
    this.treeFocusSub?.unsubscribe();
    this.treeFocusSub = grok.events.onCurrentViewChanged.subscribe(() => {
      this.treeFocusSub?.unsubscribe();
      this.treeFocusSub = null;
      panelRoot.scrollTo(0, treeNodeY);
      this.appTree?.rootNode.root.focus();
      this.guardTreeFocus();
    });
  }

  /** Redirect focus back to the tree if anything steals it during the next
   *  1.5 seconds (e.g. grid auto-focus after data loads). Cleared on first
   *  user mousedown or after the timeout, whichever comes first. */
  private guardTreeFocus(): void {
    this.treeFocusGuardCleanup?.();
    const treeRoot = this.appTree?.rootNode.root;
    if (!treeRoot)
      return;
    const onFocusIn = (e: FocusEvent) => {
      if (!treeRoot.contains(e.target as Node))
        treeRoot.focus();
    };
    const clear = () => {
      document.removeEventListener('focusin', onFocusIn, true);
      document.removeEventListener('mousedown', clear, true);
      clearTimeout(timer);
      this.treeFocusGuardCleanup = null;
    };
    const timer = setTimeout(clear, 1500);
    this.treeFocusGuardCleanup = clear;
    document.addEventListener('focusin', onFocusIn, true);
    document.addEventListener('mousedown', clear, true);
  }

  /** Add template/example model to browse tree folder */
  private putBuiltInModelToFolder(name: TITLE, folder: DG.TreeViewGroup, section: TITLE): void {
    const state = STATE_BY_TITLE.get(name) ?? EDITOR_STATE.BASIC_TEMPLATE;
    const meta: ItemPreviewMeta = {kind: 'builtin', state, name, section};
    const item = folder.item(name, meta);
    const description = MODEL_HINT.get(name) ?? '';
    const iconUrl = getModelIconUrl(name);
    ui.tooltip.bind(item.root, () => buildModelTooltip(name, description, iconUrl));

    item.root.addEventListener('dblclick', async (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();
      this.cancelPendingItemPreview();

      const solver = new DiffStudio(false);
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(
        await solver.runSolverApp(undefined, state) as DG.View,
        undefined, null, null,
      );
    });
  }

  /** Add model from ivp-file to browse tree folder */
  private async putCustomModelToRecents(path: string) {
    try {
      const file = await getCachedFileInfo(path);
      if (!file)
        return;

      const idx = path.lastIndexOf('/');
      const name = path.slice(idx + 1, path.length);
      const meta: ItemPreviewMeta = {kind: 'custom', path, name};
      const item = this.recentFolder.item(name, meta);
      const iconUrl = `${_package.webRoot}/files/icons/default.png`;
      ui.tooltip.bind(item.root, () => buildModelTooltip(name, path, iconUrl));

      item.root.addEventListener('dblclick', async (e) => {
        e.stopImmediatePropagation();
        e.preventDefault();
        this.cancelPendingItemPreview();

        const equations = await readAndCacheModelContent(file);
        const solver = new DiffStudio();
        await solver.runSolverApp(equations);
      });
    } catch (e) {
      grok.shell.warning(`Failed to add ivp-file to recents: ${(e instanceof Error) ? e.message : 'platfrom issue'}`);
    }
  } // putCustomModelToRecents

  /** Read external-models.json and add each registered model to the Library tree folder */
  private async addExternalModelsToFolder(folder: DG.TreeViewGroup): Promise<void> {
    const entries = await getCachedExternalLibraryEntries(_package.webRoot);
    for (const e of entries)
      this.addExternalModelToFolder(folder, e.modelPath, e.displayName, e.description, e.iconUrl, e.helpUrl);
  }

  /** Add a single external (custom) model entry to the Library tree folder */
  private addExternalModelToFolder(folder: DG.TreeViewGroup, modelPath: string, displayName: string,
    description: string, iconUrl: string, helpUrl: string | undefined): void {
    const meta: ItemPreviewMeta = {kind: 'external', path: modelPath, name: displayName, helpUrl};
    const item = folder.item(displayName, meta);
    ui.tooltip.bind(item.root, () => buildModelTooltip(displayName, description, iconUrl));

    const openFullView = async () => {
      const file = await getCachedFileInfo(modelPath);
      if (!file) {
        grok.shell.warning(`File not found: ${modelPath}`);
        return;
      }
      const solver = new DiffStudio(false, true, true);
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(await solver.getFilePreview(file, modelPath));
    };

    item.root.addEventListener('dblclick', async (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();
      this.cancelPendingItemPreview();
      await openFullView();
    });
  }

  /** Attach Run/Copy link/Help/Settings context menu to an external (custom) model element */
  private attachExternalContextMenu(target: HTMLElement, modelPath: string, helpUrl: string | undefined,
    run: () => void | Promise<void>): void {
    target.addEventListener('contextmenu', (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
      DG.Menu.popup()
        .item('Run', run, null, {description: 'Run model'})
        .item('Copy link', async () => {
          const url = `${window.location.origin}/${PATH.FILE}/${modelPath.replace(':', '.')}`;
          await navigator.clipboard.writeText(url);
          grok.shell.info('Model link copied to clipboard');
        }, null, {description: 'Copy the model link to clipboard'})
        .item('Help', () => {
          if (helpUrl)
            window.open(helpUrl, '_blank');
          else
            grok.shell.warning('Help link is not defined. To set help, right click the model and select "Settings..."');
        }, null, {description: 'Open help in a new tab'})
        .item('Settings...', () => this.openExternalModelSettings(modelPath, helpUrl), null,
          {description: 'Configure model properties'})
        .show({x: ev.clientX, y: ev.clientY, causedBy: ev});
    });
  }

  /** Rebuild Library tree folder: remove all items, then re-populate with built-in + external models.
   *  Re-resolves the folder from the current browse panel each call so that toolbox toggles or
   *  any other browse-panel rebuilds (which detach the previously cached node) don't break the
   *  refresh — we always operate on the live tree. */
  private async refreshLibraryFolder(): Promise<void> {
    const tree = this.resolveAppTree();
    if (!tree)
      return;
    const folder = tree.getOrCreateGroup(TITLE.LIBRARY, null, false);
    folder.removeChildrenWhere(() => true);
    EXAMPLE_TITLES.forEach((name) => this.putBuiltInModelToFolder(name, folder, TITLE.LIBRARY));
    await this.addExternalModelsToFolder(folder);
  }

  /** Return the current Diff Studio tree group, re-resolving via the saved resolver if the
   *  cached reference has been detached from the DOM (browse-panel rebuild, toolbox toggle, etc.). */
  private resolveAppTree(): DG.TreeViewGroup | null {
    if (!this.appTreeResolver)
      return this.appTree;
    if (!this.appTree || !this.appTree.root.isConnected)
      this.appTree = this.appTreeResolver();
    return this.appTree;
  }

  /** Show settings dialog for an external model entry */
  private openExternalModelSettings(modelPath: string, currentHelpUrl: string | undefined): void {
    const linkInput = ui.input.string('Help link', {
      value: currentHelpUrl ?? '',
      nullable: true,
      tooltipText: 'Set the link to the help page',
    });

    const dlg = ui.dialog({title: 'Model settings'})
      .add(linkInput)
      .addButton('Save', async () => {
        const value = linkInput.value?.trim();
        try {
          const manifestPath = `${PATH.LIBRARY_FOLDER}/${PATH.EXTERNAL_MODELS_JSON}`;
          const text = await grok.dapi.files.readAsText(manifestPath);
          const parsed = JSON.parse(text);
          const entry = parsed?.models?.find?.((m: {path?: string}) => m?.path === modelPath);
          if (!entry) {
            grok.shell.error('Model entry not found in external-models.json');
            return;
          }
          entry.help = value;
          await grok.dapi.files.writeAsText(manifestPath, JSON.stringify(parsed, null, 2));
          invalidateFolderListing(`${PATH.LIBRARY_FOLDER}/`);
          dlg.close();
          grok.events.fireCustomEvent(LIBRARY_CHANGED_EVENT, null);
        } catch (e) {
          grok.shell.error(`Failed to save settings: ${e instanceof Error ? e.message : 'platform issue'}`);
        }
      }, undefined, 'Save settings')
      .show();
  }

  /** Save model to recent models file */
  private async saveModelToRecent(modelSpecification: string, isCustom: boolean) {
    const folder = `${grok.shell.user.project.name}:${PATH.HOME}/`;
    const files = await grok.dapi.files.list(folder);
    const names = files.map((file) => file.name);
    const info = isCustom ? modelSpecification : TITLE_BY_STATE.get(modelSpecification);

    try {
      if (names.includes(PATH.RECENT)) { // a file with recent models exists
        const dfs = await grok.dapi.files.readBinaryDataFrames(`${folder}${PATH.RECENT}`);
        const recentDf = dfs[0];

        const recentInfo = recentDf.col(TITLE.INFO).toList() as string[];
        const recentIsCust = recentDf.col(TITLE.IS_CUST).toList() as boolean[];

        const newIsCust: boolean[] = [];
        const newInfo: string[] = [];
        const items = this.recentFolder.items;
        let removed = false;

        recentInfo.forEach((val, idx) => {
          if (val !== info) {
            newIsCust.push(recentIsCust[idx]);
            newInfo.push(val);
          } else {
            items[idx]?.remove();
            removed = true;
          }
        });

        if (!removed && items.length >= MAX_RECENT_COUNT)
          items[0]?.remove();

        newInfo.push(info);
        newIsCust.push(isCustom);

        await grok.dapi.files.writeBinaryDataFrames(`${folder}${PATH.RECENT}`, [
          getTableFromLastRows(DG.DataFrame.fromColumns([
            DG.Column.fromStrings(TITLE.INFO, newInfo),
            DG.Column.fromList(DG.COLUMN_TYPE.BOOL, TITLE.IS_CUST, newIsCust),
          ]), MAX_RECENT_COUNT),
        ]);

        if (isCustom)
          this.putCustomModelToRecents(info);
        else
          this.putBuiltInModelToFolder(info, this.recentFolder, TITLE.RECENT);
      } else { // a file with reccent models doesn't exist
        await grok.dapi.files.writeBinaryDataFrames(`${folder}${PATH.RECENT}`, [
          DG.DataFrame.fromColumns([
            DG.Column.fromStrings(TITLE.INFO, [info]),
            DG.Column.fromList(DG.COLUMN_TYPE.BOOL, TITLE.IS_CUST, [isCustom]),
          ]),
        ]);
      }

      invalidateRecentCache();
      prefetchRecentModelsTable();
      invalidateFolderListing(folder);
      DiffStudio.notifyDataChanged('recent');
    } catch (err) {
      grok.shell.warning(`Failed to save recent models: ${(err instanceof Error) ? err.message : 'platfrom issue'}`);
    }
  } // saveModelToRecent

  /** Return view with model cards */
  private getBuiltInModelsCardsView(models: TITLE[]): DG.View {
    const view = DG.View.create();
    const root = ui.div([]);

    for (const name of models)
      root.append(this.getCardWithBuiltInModel(name));

    root.classList.add('grok-gallery-grid');
    view.root.append(root);

    return view;
  } // getBuiltInModelsCardsView

  /** Return folder with built-in models (examples/templates) */
  private getFolderWithBultInModels(models: TITLE[], title: string): DG.TreeViewGroup {
    const folder = this.appTree.getOrCreateGroup(title, null, false);
    let previewTimer: number | null = null;

    const buildView = (): DG.View => {
      const view = this.getBuiltInModelsCardsView(models);
      view.name = title;
      view.basePath = 'apps/DiffStudio/';
      view.path = `${title}`;
      return view;
    };

    folder.onSelected.subscribe(() => {
      if (previewTimer !== null)
        return;
      previewTimer = window.setTimeout(() => {
        previewTimer = null;
        const key = title as TITLE;
        const existing = DiffStudio.findGalleryView(key);
        if (existing) {
          grok.shell.v = existing;
          grok.shell.windows.showToolbox = false;
          grok.shell.windows.showBrowse = true;
          return;
        }
        // Already showing in the preview slot — nothing to do, no rebuild.
        if (DiffStudio.findGalleryPreview(key)) return;
        DiffStudio.releaseSharedPreview();
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        const view = buildView();
        DiffStudio.stampGalleryView(view, key);
        grok.shell.addPreview(view);
      }, UI_TIME.DBL_CLICK_DELAY);
    });

    folder.root.addEventListener('dblclick', async (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();
      if (previewTimer !== null) {
        clearTimeout(previewTimer);
        previewTimer = null;
      }
      await DiffStudio.openOrFocusGallery(title as TITLE, async () => buildView());
    });

    return folder;
  }

  /** Return Library folder: built-in examples + external (custom) models from external-models.json */
  private getLibraryFolder(): DG.TreeViewGroup {
    const folder = this.appTree.getOrCreateGroup(TITLE.LIBRARY, null, false);
    let previewTimer: number | null = null;

    const buildView = async (): Promise<DG.View> => {
      const view = DG.View.create();
      const root = ui.div([]);

      for (const name of EXAMPLE_TITLES)
        root.append(this.getCardWithBuiltInModel(name));

      const entries = await getCachedExternalLibraryEntries(_package.webRoot);
      for (const entry of entries)
        root.append(this.getCardWithExternalModel(entry));

      root.classList.add('grok-gallery-grid');
      view.root.append(root);
      view.name = TITLE.LIBRARY;
      view.basePath = 'apps/DiffStudio/';
      view.path = TITLE.LIBRARY;
      return view;
    };

    folder.onSelected.subscribe(() => {
      if (previewTimer !== null)
        return;
      previewTimer = window.setTimeout(async () => {
        previewTimer = null;
        const existing = DiffStudio.findGalleryView(TITLE.LIBRARY);
        if (existing) {
          grok.shell.v = existing;
          grok.shell.windows.showToolbox = false;
          grok.shell.windows.showBrowse = true;
          return;
        }
        if (DiffStudio.findGalleryPreview(TITLE.LIBRARY)) return;
        DiffStudio.releaseSharedPreview();
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        const view = await buildView();
        DiffStudio.stampGalleryView(view, TITLE.LIBRARY);
        grok.shell.addPreview(view);
      }, UI_TIME.DBL_CLICK_DELAY);
    });

    folder.root.addEventListener('dblclick', async (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();
      if (previewTimer !== null) {
        clearTimeout(previewTimer);
        previewTimer = null;
      }
      await DiffStudio.openOrFocusGallery(TITLE.LIBRARY, () => buildView());
    });

    return folder;
  }

  /** Return folder with recent models */
  private getFolderWithRecentModels(): DG.TreeViewGroup {
    const folder = this.appTree.getOrCreateGroup(TITLE.RECENT, null, false);
    let previewTimer: number | null = null;

    const buildView = async (): Promise<DG.View> => {
      const view = DG.View.create();

      try {
        const recentDf = await getCachedRecentModelsTable();
        const size = recentDf.rowCount;

        if (size > 0) {
          const root = ui.div([]);
          const infoCol = recentDf.col(TITLE.INFO);
          const isCustomCol = recentDf.col(TITLE.IS_CUST);

          if ((infoCol === null) || (isCustomCol === null))
            throw new Error('corrupted data file');

          const uniqueFolders = new Set<string>();
          for (let i = 0; i < size; ++i) {
            if (isCustomCol.get(i)) {
              const p: string = infoCol.get(i);
              const idx = p.lastIndexOf('/');
              if (idx >= 0)
                uniqueFolders.add(p.slice(0, idx + 1));
            }
          }
          for (const f of uniqueFolders)
            prefetchFolderListing(f);

          for (let i = 0; i < size; ++i) {
            if (isCustomCol.get(i)) {
              const path: string = infoCol.get(i);
              if (!(await getCachedFileInfo(path)))
                continue;
              root.append(await this.getCardWithCustomModel(path));
            } else
              root.append(this.getCardWithBuiltInModel(infoCol.get(i)));
          }

          root.classList.add('grok-gallery-grid');
          view.root.append(root);
        } else
          view.append(ui.h2('No recent models'));

        view.name = TITLE.RECENT;
        view.basePath = 'apps/DiffStudio/';
        view.path = TITLE.RECENT;
      } catch (err) {
        grok.shell.warning(`Failed to open recents: ${(err instanceof Error) ? err.message : 'platfrom issue'}`);
      }

      return view;
    };

    folder.onSelected.subscribe(() => {
      if (previewTimer !== null)
        return;
      previewTimer = window.setTimeout(async () => {
        previewTimer = null;
        const existing = DiffStudio.findGalleryView(TITLE.RECENT);
        if (existing) {
          grok.shell.v = existing;
          grok.shell.windows.showToolbox = false;
          grok.shell.windows.showBrowse = true;
          return;
        }
        if (DiffStudio.findGalleryPreview(TITLE.RECENT)) return;
        DiffStudio.releaseSharedPreview();
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        const view = await buildView();
        DiffStudio.stampGalleryView(view, TITLE.RECENT);
        grok.shell.addPreview(view);
      }, UI_TIME.DBL_CLICK_DELAY);
    });

    folder.root.addEventListener('dblclick', async (e) => {
      e.stopImmediatePropagation();
      e.preventDefault();
      if (previewTimer !== null) {
        clearTimeout(previewTimer);
        previewTimer = null;
      }
      await DiffStudio.openOrFocusGallery(TITLE.RECENT, () => buildView());
    });

    return folder;
  } // getFolderWithRecentModels

  /** Return card with model */
  private getCard(title: string, text: string, imgPath: string): HTMLDivElement {
    const defaultLink = `${_package.webRoot}${CUSTOM_MODEL_IMAGE_LINK}`;

    const img = ui.div([ui.wait(async () => {
      const imgRoot = ui.div('', 'img');
      imgRoot.className = 'diff-studio-ui-image';
      await fetch(`${_package.webRoot}${imgPath}`)
        .then((response) => {
          if (response.ok)
            return Promise.resolve(response.url);
          else if (response.status === 404)
            return Promise.reject(defaultLink);
        })
        .then((data) => imgRoot.style.backgroundImage = `url(${data})`)
        .catch((data) => imgRoot.style.backgroundImage = `url(${data})`);
      return imgRoot;
    }),
    ]);

    const card = ui.card(ui.divV([
      img,
      ui.div([title], 'diff-studio-card-title'),
      ui.div([text], 'diff-studio-card-description'),
    ], 'diff-studio-app-card'));

    return card;
  } // getCard

  /** Return card with built-in model*/
  private getCardWithBuiltInModel(name: TITLE): HTMLDivElement {
    const card = this.getCard(name, MODEL_HINT.get(name) ?? '', modelImageLink.get(name));
    const state = STATE_BY_TITLE.get(name) ?? EDITOR_STATE.BASIC_TEMPLATE;
    const linkSection = TEMPLATE_TITLES.includes(name) ? TITLE.TEMPL : TITLE.LIBRARY;

    const run = async () => {
      setTimeout(async () => {
        const solver = new DiffStudio();
        const v = await solver.runSolverApp(undefined, state) as DG.TableView;
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        grok.shell.v = v;
      }, UI_TIME.BROWSING);
    };

    card.ondblclick = run;

    card.addEventListener('contextmenu', (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
      DG.Menu.popup()
        .item('Run', run, null, {description: 'Run model'})
        .item('Copy link', async () => {
          const url = `${window.location.origin}${PATH.APPS_DS}/${linkSection}/${state}${PATH.PARAM}`;
          await navigator.clipboard.writeText(url);
          grok.shell.info('Model link copied to clipboard');
        }, null, {description: 'Copy the model link to clipboard'})
        .item('Help', () => {
          grok.shell.windows.help.visible = true;
          grok.shell.windows.help.showHelp(getLink(state));
        }, null, {description: 'Open help for this model'})
        .show({x: ev.clientX, y: ev.clientY, causedBy: ev});
    });

    ui.tooltip.bind(card, HINT.DBL_CLICK_RUN);

    return card;
  } // getCardWithBuiltInModel

  /** Return card with custom model*/
  private async getCardWithCustomModel(path: string): Promise<HTMLDivElement> {
    try {
      const idx = path.lastIndexOf('/');
      const name = path.slice(idx + 1, path.length);

      const card = this.getCard(name, 'Custom model', CUSTOM_MODEL_IMAGE_LINK);
      ui.tooltip.bind(card, () => ui.divV([
        ui.divText(path),
        ui.divText(HINT.DBL_CLICK_RUN),
      ]));

      const file = await getCachedFileInfo(path);

      const run = async () => {
        const solver = new DiffStudio(false, true, true);
        grok.shell.windows.showToolbox = false;
        grok.shell.windows.showBrowse = true;
        grok.shell.addView(await solver.getFilePreview(file, path));

        await this.saveModelToRecent(path, true);
      };

      card.ondblclick = run;

      card.addEventListener('contextmenu', (ev) => {
        ev.preventDefault();
        ev.stopPropagation();
        DG.Menu.popup()
          .item('Run', run, null, {description: 'Run model'})
          .item('Copy link', async () => {
            const url = `${window.location.origin}/${PATH.FILE}/${path.replace(':', '.')}`;
            await navigator.clipboard.writeText(url);
            grok.shell.info('Model link copied to clipboard');
          }, null, {description: 'Copy the model link to clipboard'})
          .show({x: ev.clientX, y: ev.clientY, causedBy: ev});
      });

      return card;
    } catch (e) {
      grok.shell.warning(`Failed to add ivp-file to recents: ${(e instanceof Error) ? e.message : 'platfrom issue'}`);
    }
  } // getCardWithCustomModel

  /** Return card with external (custom Library) model — matches the hub's Library cards */
  private getCardWithExternalModel(entry: ExternalLibraryEntry): HTMLDivElement {
    const {modelPath, displayName, description, iconUrl, helpUrl} = entry;
    const card = this.getCard(displayName, description, CUSTOM_MODEL_IMAGE_LINK);
    ui.tooltip.bind(card, () => buildModelTooltip(displayName, description, iconUrl));

    const run = async () => {
      const file = await getCachedFileInfo(modelPath);
      if (!file) {
        grok.shell.warning(`File not found: ${modelPath}`);
        return;
      }
      const solver = new DiffStudio(false, true, true);
      grok.shell.windows.showToolbox = false;
      grok.shell.windows.showBrowse = true;
      grok.shell.addView(await solver.getFilePreview(file, modelPath));
    };

    card.ondblclick = run;
    this.attachExternalContextMenu(card, modelPath, helpUrl, run);

    return card;
  } // getCardWithExternalModel

  /** Return last called model */
  private async getLastCalledModel(): Promise<LastModel> {
    const lastModel: LastModel = {info: TITLE.BASIC, isCustom: false};

    try {
      const recentDf = await getCachedRecentModelsTable();
      const size = recentDf.rowCount;

      if (size > 0) {
        const infoCol = recentDf.col(TITLE.INFO);
        const isCustomCol = recentDf.col(TITLE.IS_CUST);

        if ((infoCol !== null) && (isCustomCol !== null)) {
          lastModel.info = infoCol.get(size - 1);
          lastModel.isCustom = isCustomCol.get(size - 1);
        }
      }
    } catch (err) {};

    return lastModel;
  }

  /** Build the Open model combo as a ui.dropDown. The builder runs on every
   *  click and reads from sync cache snapshots (see utils.ts), so the popup is
   *  always rebuilt from the latest resolved state without an async wait. */
  private getOpenComboMenu(): HTMLElement {
    const dd = ui.dropDown(
      ui.iconFA('folder-open', () => {}, HINT.OPEN),
      (menu) => this.populateOpenMenu(menu),
    );
    dd.root.classList.add('diff-studio-ribbon-widget');
    ui.tooltip.bind(dd.root, HINT.OPEN);
    return dd.root;
  }

  /** Synchronously populate the Open model menu from cache snapshots.
   *  Each section degrades to a disabled placeholder when its snapshot is
   *  pending (Loading…), missing (No …), or failed (Failed to load …). */
  private populateOpenMenu(menu: DG.Menu): void {
    menu.item(TITLE.IMPORT, () => void this.overwrite(),
      undefined, {description: HINT.LOAD}).separator();

    this.appendMyModelsSync(menu);
    this.appendRecentModelsSync(menu);
    menu.separator();

    this.appendTemplatesGroup(menu);
    this.appendLibraryGroup(menu);
  } // populateOpenMenu

  /** Append the Templates submenu (Basic / Advanced / Extended). */
  private appendTemplatesGroup(menu: DG.Menu): void {
    menu.group(TITLE.TEMPL)
      .item(TITLE.BASIC, async () =>
        await this.overwrite(EDITOR_STATE.BASIC_TEMPLATE), undefined, {description: HINT.BASIC},
      )
      .item(TITLE.ADV, async () =>
        await this.overwrite(EDITOR_STATE.ADVANCED_TEMPLATE), undefined, {description: HINT.ADV},
      )
      .item(TITLE.EXT, async () =>
        await this.overwrite(EDITOR_STATE.EXTENDED_TEMPLATE), undefined, {description: HINT.EXT})
      .endGroup();
  }

  /** Append the Library submenu: built-in examples plus any external models
   *  registered via external-models.json (eventually consistent — new entries
   *  appear after LIBRARY_CHANGED_EVENT triggers a fresh prefetch). */
  private appendLibraryGroup(menu: DG.Menu): void {
    const libraryGroup = menu.group(TITLE.LIBRARY)
      .item(TITLE.CHEM, async () => await this.overwrite(EDITOR_STATE.CHEM_REACT), undefined, {description: HINT.CHEM})
      .item(TITLE.ROB, async () => await this.overwrite(EDITOR_STATE.ROBERT), undefined, {description: HINT.ROB})
      .item(TITLE.LV, async () => await this.overwrite(EDITOR_STATE.LOTKA_VOLT), undefined, {description: HINT.LV})
      .item(TITLE.FERM, async () => await this.overwrite(EDITOR_STATE.FERM), undefined, {description: HINT.FERM})
      .item(TITLE.PK, async () => await this.overwrite(EDITOR_STATE.PK), undefined, {description: HINT.PK})
      .item(TITLE.PKPD, async () => await this.overwrite(EDITOR_STATE.PKPD), undefined, {description: HINT.PKPD})
      .item(TITLE.ACID, async () => await this.overwrite(EDITOR_STATE.ACID_PROD), undefined, {description: HINT.ACID})
      .item(TITLE.NIM, async () => await this.overwrite(EDITOR_STATE.NIMOTUZUMAB), undefined, {description: HINT.NIM})
      .item(TITLE.BIO, async () => await this.overwrite(EDITOR_STATE.BIOREACTOR), undefined, {description: HINT.BIO})
      .item(TITLE.POLL, async () => await this.overwrite(EDITOR_STATE.POLLUTION), undefined, {description: HINT.POLL});

    this.appendExternalLibraryModelsSync(libraryGroup);
    libraryGroup.endGroup();
  } // appendLibraryGroup

  /** Append external (manifest-registered) library models to the Library menu group.
   *  Reads from the sync snapshot — if the prefetch has not resolved yet, only
   *  built-in examples are shown until the next click. */
  private appendExternalLibraryModelsSync(menu: DG.Menu): void {
    const entries = getCachedExternalLibraryEntriesSync();
    if (entries === null)
      return;
    for (const entry of entries) {
      menu.item(entry.displayName, async () => {
        try {
          const equations = await loadModelContent(entry.modelPath);
          if (equations === null) {
            grok.shell.warning(`Failed to read model: ${entry.modelPath}`);
            return;
          }
          this.mainPath = `${PATH.FILE}/${entry.modelPath}`;
          this.entityPath = '';
          await this.setState(EDITOR_STATE.FROM_FILE, true, equations);
          await this.saveModelToRecent(entry.modelPath, true);
        } catch (err) {
          grok.shell.warning(`Failed to open model: ${entry.modelPath}`);
        }
      }, null, {description: entry.description});
    }
  } // appendExternalLibraryModelsSync

  /** Append the Recent submenu using the sync snapshot of the recent-models
   *  dataframe. Also kicks off folder-listing prefetches for any custom-model
   *  paths so subsequent clicks can resolve FileInfos synchronously via
   *  getCachedFileInfoSync. */
  private appendRecentModelsSync(menu: DG.Menu): void {
    if (isCachedRecentModelsFailed()) {
      menu.item(TITLE.RECENT, () => {}, null, {isEnabled: () => HINT.FAILED_TO_LOAD_RECENT_MODELS});
      return;
    }
    const recentDf = getCachedRecentModelsTableSync();
    if (recentDf === null) {
      menu.item(TITLE.RECENT, () => {}, null, {isEnabled: () => HINT.LOADING});
      return;
    }
    const size = recentDf.rowCount;
    if (size === 0) {
      menu.item(TITLE.RECENT, () => {}, null, {isEnabled: () => HINT.NO_RECENT_MODELS});
      return;
    }
    const infoCol = recentDf.col(TITLE.INFO);
    const isCustomCol = recentDf.col(TITLE.IS_CUST);
    if ((infoCol === null) || (isCustomCol === null)) {
      menu.item(TITLE.RECENT, () => {}, null, {isEnabled: () => HINT.CORRUPTED_DATA_FILE});
      return;
    }

    const uniqueFolders = new Set<string>();
    for (let i = 0; i < size; ++i) {
      if (isCustomCol.get(i)) {
        const p: string = infoCol.get(i);
        const idx = p.lastIndexOf('/');
        if (idx >= 0)
          uniqueFolders.add(p.slice(0, idx + 1));
      }
    }
    for (const f of uniqueFolders)
      prefetchFolderListing(f);

    const submenu = menu.group(TITLE.RECENT);
    for (let i = 0; i < size; ++i) {
      const name = infoCol.get(i);
      if (isCustomCol.get(i))
        this.appendCustomModelSync(submenu, name);
      else
        this.appendBuiltInModel(submenu, name);
    }
    submenu.endGroup();
  } // appendRecentModelsSync

  /** Append a built-in model entry that opens it in a fresh DiffStudio view. */
  private appendBuiltInModel(menu: DG.Menu, name: TITLE) {
    menu.item(name, async () => {
      const solver = new DiffStudio();
      await solver.runSolverApp(
        undefined,
        STATE_BY_TITLE.get(name) ?? EDITOR_STATE.BASIC_TEMPLATE,
      ) as DG.View;
    }, null, {description: MODEL_HINT.get(name) ?? ''});
  }

  /** Sync variant of the custom-model appender: looks the FileInfo up in the
   *  pre-snapshotted folder listing. If the folder hasn't been listed yet OR
   *  the file is genuinely missing, the entry is silently skipped — the next
   *  click will see it once the prefetch resolves. */
  private appendCustomModelSync(menu: DG.Menu, path: TITLE) {
    const file = getCachedFileInfoSync(path);
    if (!file)
      return;
    this.appendCustomModelByFile(menu, file);
  }

  /** Append a menu item for a custom model using an already-resolved FileInfo
   *  (no extra I/O at build time). */
  private appendCustomModelByFile(menu: DG.Menu, file: DG.FileInfo) {
    const path = file.fullPath;
    menu.item(file.name, async () => {
      try {
        const equations = await readAndCacheModelContent(file);
        this.mainPath = `${PATH.FILE}/${path}`;
        this.entityPath = '';
        await this.setState(EDITOR_STATE.FROM_FILE, true, equations);
        await this.saveModelToRecent(path, true);
      } catch (err) {
        grok.shell.warning(`File not found: ${path}`);
      }
    }, null, {description: path});
  }

  /** Append the My Models submenu using the sync snapshot of the user's
   *  model-files listing. Same three-state pattern as Recent: failed / pending
   *  / empty / non-empty. */
  private appendMyModelsSync(menu: DG.Menu): void {
    if (isCachedMyModelFilesFailed()) {
      menu.item(TITLE.MY_MODELS, noModels, null, {isEnabled: () => HINT.FAILED_TO_LOAD_MY_MODELS});
      return;
    }
    const myModelFiles = getCachedMyModelFilesSync();
    if (myModelFiles === null) {
      menu.item(TITLE.MY_MODELS, () => {}, null, {isEnabled: () => HINT.LOADING});
      return;
    }
    if (myModelFiles.length < 1) {
      menu.item(TITLE.MY_MODELS, noModels, null, {isEnabled: () => HINT.NO_MY_MODELS});
      return;
    }
    const submenu = menu.group(TITLE.MY_MODELS);
    for (const file of myModelFiles)
      this.appendCustomModelByFile(submenu, file);
    submenu.endGroup();
  } // appendMyModelsSync

  /** Run last called model */
  private async runLastCalledModel() {
    const lastModel = await this.getLastCalledModel();

    if (lastModel.isCustom) {
      const equations = await loadModelContent(lastModel.info);

      if (equations !== null) {
        const {basicSetup, EditorState, python, autocompletion} = await getCM();
        const newState = EditorState.create({
          doc: equations,
          extensions: [basicSetup, python(), autocompletion({override: [contrCompletions]})],
        });

        this.editorView!.setState(newState);
        this.entityPath = PATH.CUSTOM;
        await this.runSolving();
      } else
        await this.setState(EDITOR_STATE.BASIC_TEMPLATE);
    } else
      await this.setState(STATE_BY_TITLE.get(lastModel.info as TITLE) ?? EDITOR_STATE.BASIC_TEMPLATE);
  }

  /** Show model error */
  private showModelError(err: ModelError) {
    if (!this.isEditState) {
      setTimeout(() => {
        this.appStateInputWgt.click();
        showModelErrorHint(err, this.tabControl);
      }, UI_TIME.WGT_CLICK);
    } else
      showModelErrorHint(err, this.tabControl);
  }

  /** Process error */
  private processError(error: any) {
    this.clearSolution();
    if (error instanceof ModelError)
      this.showModelError(error);
    else
      grok.shell.error(error instanceof Error ? error.message : ERROR_MSG.SCRIPTING_ISSUE);

    this.isModelChanged = false;
    this.updateRefreshWidget(false);
    this.updateExportToJsWidget(false);
    this.updateSaveToModelCatalogWidget(false);
  }

  /** Remove FacetGrid visualization */
  private removeFacetGrid() {
    if (this.facetGridNode && this.facetGridDiv) {
      if (this.facetGridNode.parent)
        this.solverView.dockManager.close(this.facetGridNode);
      else {
        this.facetGridNode.container.float();
        this.facetGridDiv.remove();
        this.facetGridNode.container.destroy();
      }

      this.facetGridDiv = null;
    }
  }

  /** Return div with facet grid plot */
  private getFacetPlot(): HTMLDivElement {
    const {root, plots} = buildFacetGrid(this.solutionTable);
    this.facetPlots = plots;
    return root;
  } // getFacetPlot
}; // DiffStudio
