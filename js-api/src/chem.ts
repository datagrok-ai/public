/**
 * Cheminformatics support
 * @module chem
 * */
import {BitSet, Column, DataFrame} from './dataframe';
import {SEMTYPE, UNITS} from './const';
import {Subject, Subscription} from 'rxjs';
import {InputBase, Menu, Widget} from './widgets';
import {Func} from './entities';
import * as ui from '../ui';
import {SemanticValue} from './grid';
import $ from 'cash-dom';
import { FuncCall } from '../dg';
import {FUNC_TYPES} from './const';
import '../css/styles.css';
import { MolfileHandler } from "@datagrok-libraries/chem-meta/src/parsing-utils/molfile-handler";
import {IDartApi} from "./api/grok_api.g";

const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

declare let grok: any;

/** The sketcher a molecule editor uses before Chem's init sets the session's ({@link chem.currentSketcherType}), and
 * when the one asked for has no function: Crux (Chem's), as Chem's Sketcher setting's default. */
export const DEFAULT_SKETCHER = 'Crux';
export const WHITE_MOLBLOCK = `
  Datagrok empty molecule

  0  0  0  0  0  0  0  0  0  0999 V2000
M  END
`;
export const WHITE_MOLBLOCK_V_3000 = `Datagrok macromolecule handler
0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 0 0 0 0 0
M  V30 END CTAB
M  END
$$$$`

let extractors: Func[];  // id => molecule

function getExtractors(): Func[] {
  if (extractors == null) {
    try {
      extractors = Func.find({meta: {role: FUNC_TYPES.CONVERTER}}).filter(it => it.outputs.filter(o => o.semType == SEMTYPE.MOLECULE).length);
    } catch {
      extractors = [];
    }
    // nameToSmiles matches almost any text, so the specific converters are tried first
    const index = extractors.map(it => it.name.toLowerCase()).indexOf('nametosmiles');
    if (index >= 0)
      extractors.push(extractors.splice(index, 1)[0]);
  }
  return extractors;
}

/** Cheminformatics-related routines */
export namespace chem {

  export let SKETCHER_LOCAL_STORAGE = 'sketcher';
  export const STORAGE_NAME = 'sketcher';
  export const KEY = 'selected';
  export const FILTER_KEY = 'chem-filter';
  export const CHEM_FILTER_ALIGN = 'align';
  export const CHEM_FILTER_HIGHLIGHT = 'highlight';
  export const CHEM_FILTER_ON_CHANGE = 'filterOnChange';

  export enum Notation {
    Smiles = 'smiles',
    CxSmiles = 'cxsmiles', // extended smiles
    CxSmarts = 'cxsmarts', // extended smarts
    Smarts = 'smarts',
    MolBlock = 'molblock', // molblock V2000
    V3KMolBlock = 'v3Kmolblock', // molblock V3000
    Unknown = 'unknown',
  }

  export enum SKETCHER_MODE {
    INPLACE = 'Inplace',
    EXTERNAL = 'External'
  }

  export let currentSketcherType = DEFAULT_SKETCHER;

  export function isMolBlock(s: string | null) {
    return s != null && s.includes('M  END');
  }

  /** A common interface that all sketchers should implement */
  export abstract class SketcherBase extends Widget {
    onChanged: Subject<any> = new Subject<any>();
    /** Fires each time a drawing the implementation shows has landed on the page, as a viewer's `onViewerRendered`
     * does: with {@link isRenderPending}, what automated tests wait on instead of a timeout (the BDD library's settles
     * wait on both). An implementation that draws asynchronously fires it once per drawing; the base never does. */
    onRendered: Subject<void> = new Subject<void>();
    host?: Sketcher;
    _name: string = '';

    constructor() {
      super(ui.box());
    }

    /** True while a change is on its way to the page (a drawing, a held gesture), as a viewer's `isRenderPending`:
     * what a test waits on instead of a timeout, with {@link onRendered}. Undefined when the implementation does not
     * say, as the base does not. */
    get isRenderPending(): boolean | undefined {
      return undefined;
    }

    /**
     * This field is used in cases when smiles is set from column but actually molblock is set to keep same coordinates.
     * When this happens and user copies over the smiles from sketche, the sketcher returns transformed smiles.
    */
    explicitMol?: {notation: 'smiles' | 'molblock' | 'molblockV3000' | 'smarts'; value: string} | null = null;

    /** SMILES representation of the molecule */
    abstract get smiles(): string;

    abstract set smiles(s: string);

    /** MolFile representation of the molecule */
    abstract get molFile(): string;

    abstract get molV3000(): string;

    abstract set molV3000(s: string);

    abstract set molFile(s: string);

    /** SMARTS query */
    async getSmarts(): Promise<string> {
      return '';
    }

    abstract set smarts(s: string);

    abstract get isInitialized(): boolean;

    get supportedExportFormats(): string[] {
      return [];
    }

    get width(): number {
      return 500;
    }

    get height(): number {
      return 400;
    }

    /** Override to provide custom initialization. At this point, the root is already in the DOM. */
    async init(host: Sketcher) {
      this.host = host;
    }

    refresh(): void {}

    resize(): void {}
  }


  /** A molecule string and the notation it is in, as {@link SketcherBase.explicitMol} holds one. */
  type NotatedMolecule = NonNullable<SketcherBase['explicitMol']>;

  /** Options of a {@link Sketcher} host: its constructor's third argument. */
  export interface ISketcherOptions {
    /** The sketcher this host shows, by its friendly name or function name (`'Crux'`, `'OpenChemLib'`, `'Ketcher'`),
     * whatever the session's ({@link currentSketcherType}), which the host leaves as it is. A sketcher picked in the
     * host's ≡ menu, or set through {@link Sketcher.sketcherType}, is the host's from then on; the menu's pick is also
     * the session's, as in any host. Unset: the session's sketcher. */
    sketcherType?: string;
    /** Whether the host shows its input row above the sketcher: the molecule field (SMILES, MOLBLOCK, InChI, a ChEMBL
     * id) and its ≡ menu (copy as, recent and favorite molecules, the choice of sketcher). False leaves the row out, and
     * the sketcher takes the whole host. Default: true. */
    showInput?: boolean;
  }

  /** Molecule sketcher with pluggable implementations (OpenChemLib, Ketcher, Marvin, ...), inplace or as a
   * thumbnail that opens the sketcher in a dialog. Read the molecule with {@link getSmiles}, {@link getMolFile}
   * or {@link getSmarts}, set it with {@link setMolecule}, listen on {@link onChanged}.
   * @example
   * const sketcher = new DG.chem.Sketcher();
   * sketcher.setMolecule('c1ccccc1');
   * sketcher.onChanged.subscribe(() => grok.shell.info(sketcher.getSmiles()));
   * ui.dialog('Sketch').add(sketcher.root).show(); */
  export class Sketcher extends Widget {

    molInput: HTMLInputElement = ui.element('input');
    invalidMoleculeWarning = ui.div('', 'chem-invalid-molecule-warning');
    host: HTMLDivElement = ui.box(null, 'grok-sketcher chem-sketcher-host');
    changedSub: Subscription | null = null;
    sketcher: SketcherBase | null = null;
    /** Fires on every change of the sketched molecule. */
    onChanged: Subject<any> = new Subject<any>();
    /** Fires when the "align" substructure-filter option is toggled. */
    onAlignedChanged: Subject<boolean> = new Subject<boolean>();
    /** Fires when the "highlight" substructure-filter option is toggled. */
    onHighlightChanged: Subject<boolean> = new Subject<boolean>();
    /** Fires when an implementation is ready: initialized, listened to, and showing the molecule the host holds. It fires
     * once for every implementation that becomes ready, so a switch of sketcher (the ≡ menu) fires it again; and it
     * fires synchronously at that moment, so a subscriber acts before any user input reaches the implementation.
     * See {@link sketcherReady}. */
    onSketcherReady: Subject<SketcherBase> = new Subject<SketcherBase>();
    /** The implementation announced ready by {@link onSketcherReady}, until the next switch of sketcher begins. */
    private _readySketcher: SketcherBase | null = null;
    /** Counts the switches of sketcher begun, so that only the latest one announces its implementation. */
    private _switches = 0;
    /** The switch in progress when the host was detached: the implementation it brings is let go once ready. */
    private _detachedSwitch = -1;
    /** True once {@link createSketcher} has built the DOM. */
    private _created = false;
    sketcherFunctions: Func[] = [];
    sketcherDialogOpened = false;

    /** Whether the currently drawn molecule becomes the current object as you sketch it; never in the context panel
     * ({@link isInContextPanel}) */
    syncCurrentObject: boolean = true;

    listeners: (() => void)[] = [];
    _mode = SKETCHER_MODE.INPLACE;
    _smiles: string | null = null;
    _molfile: string | null = null;
    _smarts: string | null = null;
    /** Molblock notation of the last value set: V2000 or V3000. */
    molFileUnits = Notation.MolBlock;
    /** Counts the values set, so that one set while an implementation initializes is shown once it is ready. */
    private _valuesSet = 0;

    loader: HTMLDivElement = ui.loader();
    extSketcherDiv = ui.div([], {style: {cursor: 'pointer'}});
    extSketcherCanvas = ui.canvas();
    filterOptionsDiv = ui.divH([], 'chem-sketcher-filter-options');
    inplaceSketcherDiv: HTMLDivElement | null = null;
    clearSketcherButton: HTMLButtonElement;
    emptySketcherLink: HTMLDivElement;
    resized = false;
    _sketcherTypeChanged = false;
    _autoResized = true;
    _validationFunc: ((molecule: string) => string | null) = (s) => null;
    _isSubstructureFilter = false;
    _align = true;
    _highlight = true;
    /** Message from the validation function for the last value set, or null. */
    error: string | null = null;
    /** Numbers the molecule lookups {@link setValue} starts: only the latest one's answer is applied. */
    private _lookup = 0;
    errorDiv = ui.divText('Malformed molecule');
    alighInput: InputBase;
    highlightInput: InputBase;
    filterOnChangeInput: InputBase;

    /** Switches the sketcher implementation by name (one of the registered sketcher functions). A host given its own
     * sketcher ({@link ISketcherOptions.sketcherType}) keeps this one from then on. */
    set sketcherType(type: string) {
      if (this._ownSketcherType !== null)
        this._ownSketcherType = type;
      this._setSketcherType(type);
    }

    /** Width of the current implementation in pixels (500 before one is initialized). */
    get width(): number {
      return this.sketcher ? this.sketcher.width : 500;
    }

    /** Height of the current implementation in pixels (400 before one is initialized). */
    get height(): number {
      return this.sketcher ? this.sketcher.height : 400;
    }

    /** True once {@link resize} has been applied to an initialized implementation. */
    get isResizing(): boolean {
      return this.resized;
    }

    /** Whether the sketcher sizes itself to its host. */
    get autoResized(): boolean {
      return this._autoResized;
    }

    /** True after the user switched the implementation. */
    get sketcherTypeChanged(): boolean {
      return this._sketcherTypeChanged;
    }

    /** Shows the loader while a value is being resolved (e.g. a compound name to a structure). */
    get calculating(): boolean {return this.loader.classList.contains('chem-sketcher-loader-show');}
    set calculating(value: boolean) {
      if (value) {
        this.loader.classList.add('chem-sketcher-loader-show');
        this.loader.classList.remove('chem-sketcher-loader-hide');
      } else {
        this.loader.classList.add('chem-sketcher-loader-hide');
        this.loader.classList.remove('chem-sketcher-loader-show');
      }
    }

    /** When true, the sketcher acts as a substructure filter and shows the align/highlight options. */
    get isSubstructureFilter(): boolean {return this._isSubstructureFilter;}
    set isSubstructureFilter(value: boolean) {
      this._isSubstructureFilter = value;
      if (value) {
        this.filterOptionsDiv.append(this.alighInput!.root);
        this.filterOptionsDiv.append(this.highlightInput!.root);
      } else
        ui.empty(this.filterOptionsDiv);
    }
    /** Substructure-filter option: align matched molecules to the pattern. */
    get align(): boolean {return this.alighInput!.value!;}
    set align(value: boolean) {this.alighInput!.value = value;}
    /** Substructure-filter option: highlight the matched substructure. */
    get highlight(): boolean {return this.highlightInput!.value!;}
    set highlight(value: boolean) {this.highlightInput!.value = value;}
    /** Substructure-filter option: re-filter on every change instead of on demand. */
    get filterOnChange(): boolean {return this.filterOnChangeInput!.value!;}
    set filterOnChange(value: boolean) {this.filterOnChangeInput!.value = value;}
    /** Host element of the substructure-filter options. */
    get filterOptions(): HTMLElement {return this.filterOptionsDiv;}

    /** Current molecule as SMILES, converted from the stored molblock or SMARTS when needed. */
    getSmiles(): string {
      return this.sketcher?.isInitialized ? this.sketcher.smiles : this._smiles === null ?
        this._molfile !== null ? convert(this._molfile, Notation.MolBlock, Notation.Smiles) :
        this._smarts !== null ? smilesFromSmartsWarning() : '' : this._smiles;
    }

    /** Sets the molecule from SMILES; runs validation. */
    setSmiles(x: string): void {
      this._valuesSet++;
      this.validate(x);
      this._smiles = x;
      this._molfile = null;
      this._smarts = null;
      this.molFileUnits = Notation.MolBlock;
      if (this.sketcher?.isInitialized)
        this.sketcher!.smiles = x;
    }

    /** Current molecule as a molblock: V2000, or V3000 when the last value set was V3000. */
    getMolFile(): string {
      if (this.sketcher?.isInitialized) {
        return this.molFileUnits === Notation.MolBlock ? this.sketcher.molFile : this.sketcher.molV3000;
      } else {
        if (this._molfile === null) {
          return this._smiles !== null ? convert(this._smiles, Notation.Smiles, Notation.MolBlock) :
            this._smarts !== null ? convert(this._smarts, Notation.Smarts, Notation.MolBlock) : '';
        } else
          return this._molfile;
      }
    }

    /** Sets the molecule from a molblock, V2000 or V3000; runs validation. */
    setMolFile(x: string): void {
      this._valuesSet++;
      this.validate(x);
      this._molfile = x;
      this._smiles = null;
      this._smarts = null;
      this.molFileUnits = x && x.includes('V3000') ? Notation.V3KMolBlock : Notation.MolBlock;
      if (this.sketcher?.isInitialized) {
        this.molFileUnits === Notation.MolBlock ? this.sketcher!.molFile = x : this.sketcher!.molV3000 = x;
      }
    }

    /** Current molecule as SMARTS; async because some implementations compute it on demand. */
    async getSmarts(): Promise<string | null> {
      return this.sketcher?.isInitialized ? await this.sketcher.getSmarts() : this._smarts === null ?
        this._smiles !== null ? convert(this._smiles, Notation.Smiles, Notation.Smarts) :
        this._molfile !== null ? convert(this._molfile, Notation.MolBlock, Notation.Smarts) : '' : this._smarts;
    }

    /** Sets the query pattern from SMARTS; runs validation. */
    setSmarts(x: string): void {
      this._valuesSet++;
      this.validate(x);
      this._smarts = x;
      this._molfile = null;
      this._smiles = null;
      this.molFileUnits = Notation.MolBlock;
      if (this.sketcher?.isInitialized)
        this.sketcher!.smarts = x;
    }

    /** Export formats of the current implementation; empty before one is initialized. */
    get supportedExportFormats(): string[] {
      return this.sketcher ? this.sketcher.supportedExportFormats : [];
    }

    /** True when nothing is drawn. */
    isEmpty(): boolean {
      return Sketcher.isEmptyMolfile(this.sketcher?.explicitMol?.value ?? this.getMolFile());
    }

    /** Sets the molecule, supports either SMILES, SMARTS or MOLBLOCK formats. A substructure filter's sketcher takes a
     * SMILES with a bracket H count only a query writes (`[NH2]c1ccccc1`, `[CH3]c`) as SMARTS, so that the H count stays
     * the query's: set as SMILES it was dropped, and the filter searched any N on benzene (264 of mol1K's rows where
     * `[NH2]c1ccccc1` finds 11). A SMILES whose brackets the notation needs (`[C@@H]`, `[nH]`, `[NH3+]`) stays a SMILES,
     * as it is when pasted on the canvas. */
    setMolecule(molString: string, substructure: boolean = false): void {
      if (substructure || isSmarts(molString) || (this._isSubstructureFilter && hasBracketHCount(molString)))
        this.setSmarts(molString);
      else if (isMolBlock(molString))
        this.setMolFile(molString);
      else {
        this.setSmiles(molString);
      }
    }

    /** Registers a change callback; only the latest one is wired to the current implementation. Prefer {@link onChanged}. */
    setChangeListenerCallback(callback: () => void) {
      this.changedSub?.unsubscribe();
      this.listeners.push(callback);
      if (this.sketcher)
        this.changedSub = this.sketcher.onChanged.subscribe((_: any) => callback());
    }

    /** Sets SMILES, MOLBLOCK, or any other molecule representation */
    setValue(x: string) {
      const extractor = getExtractors()
        .find((f) => new RegExp(f.options['inputRegexp']).test(x));

      const lookup = ++this._lookup;
      if (extractor != null && !checkSmiles(x) && !isMolBlock(x)) {
        this.calculating = true;
        // a lookup answered after a newer value was set is dropped; one that finds nothing keeps the drawing
        const recognized = (mol: string | null | undefined) => {
          if (lookup !== this._lookup)
            return;
          if (mol)
            this.setMolecule(mol);
          else {
            this.error = `Could not recognize "${x}"`;
            this.updateInvalidMoleculeWarning();
          }
        };
        extractor
          .apply([new RegExp(extractor.options['inputRegexp']).exec(x)![1]])
          .then(recognized, () => recognized(null))
          .finally(() => {
            if (lookup === this._lookup)
              this.calculating = false;
          });
      }
      else {
        this.calculating = false;
        this.setMolecule(x);
      }
    }

    /** Runs the validation function from the constructor, sets {@link error} and toggles the warning. */
    validate(x: string): void {
      if (Sketcher.isEmptyMolfile(x))
        this.molInput.value = '';
      this.error = this._validationFunc(x);
      this.updateInvalidMoleculeWarning();
    }

    /** Creates a sketcher host.
     * @param mode  Inplace (default), or external: a thumbnail that opens the sketcher in a dialog.
     * @param validationFunc  Returns an error message for a molecule set, or null; the host shows "Malformed molecule".
     * @param options  The sketcher this host shows instead of the session's, and whether it shows its input row.
     * @example
     * // Crux, and nothing but Crux, filling the view, whatever sketcher the session uses
     * const sketcher = new DG.chem.Sketcher(DG.chem.SKETCHER_MODE.INPLACE, undefined, {sketcherType: 'Crux', showInput: false});
     * sketcher.setMolecule('c1ccccc1');
     * grok.shell.newView('Crux', [sketcher.root]); */
    constructor(mode?: SKETCHER_MODE, validationFunc?: (s: string) => string | null, options?: ISketcherOptions) {
      super(ui.div());
      if (mode)
        this._mode = mode;
      this._ownSketcherType = options?.sketcherType ?? null;
      this._showInput = options?.showInput ?? true;
      this.root.style.height = '100%';
      this.extSketcherCanvas.classList.add('chem-external-sketcher-canvas');
      this.clearSketcherButton = this.createClearSketcherButton(this.extSketcherCanvas);
      this.emptySketcherLink = ui.divText('Sketch', 'chem-sketch-link sketch-link');
      this.calculating = false;
      ui.tooltip.bind(this.emptySketcherLink, 'Click to edit');
      ui.tooltip.bind(this.errorDiv, () => this.error);
      this.attachMolInputListeners();
      if (validationFunc)
        this._validationFunc = validationFunc;
      this.alighInput = this.createAlignHighlightInputs(CHEM_FILTER_ALIGN, 'Align', () => {
        grok.userSettings.add(FILTER_KEY, CHEM_FILTER_ALIGN, this.alighInput!.value ? 'true' : 'false');
        this.onAlignedChanged.next(this.alighInput!.value);
      });
      this.highlightInput = this.createAlignHighlightInputs(CHEM_FILTER_HIGHLIGHT, 'Highlight', () => {
        grok.userSettings.add(FILTER_KEY, CHEM_FILTER_HIGHLIGHT, this.highlightInput!.value ? 'true' : 'false');
        this.onHighlightChanged.next(this.highlightInput!.value);
      });
      this.filterOnChangeInput = this.createAlignHighlightInputs(CHEM_FILTER_ON_CHANGE, 'Filter as you draw', () => {
        grok.userSettings.add(FILTER_KEY, CHEM_FILTER_ON_CHANGE, this.filterOnChangeInput!.value ? 'true' : 'false');
        if (this.filterOnChangeInput!.value)
          this.onChanged.next(null);
      });
      ui.tooltip.bind(this.filterOnChangeInput.root, 'Uncheck to apply the filter only when you click OK');
      setTimeout(() => this.createSketcher(), 100);
    }

    createAlignHighlightInputs(key: string, inputName: string, callback: () => void) {
      const value: string = grok.userSettings.getValue(FILTER_KEY, key);
      return ui.input.bool(inputName, {value: !value || value === 'true', onValueChanged: callback});
    }

    /** Attaches listeners once on the persistent molInput element to avoid duplicate
     * subscriptions when the dialog is reopened (each open used to stack new handlers). */
    private attachMolInputListeners() {
      this.molInput.addEventListener('keydown', (e) => {
        if (e.key == 'Enter') {
          const newSmilesValue: string = (e?.target as HTMLTextAreaElement).value;
          // A text the sketcher shows as it was set changes nothing; any other is set. Compared with that string, not with
          // the drawing's SMILES: a query has none, and reading it warned that SMARTS cannot be converted to SMILES each
          // time a text was entered over a query drawn
          if (this.sketcher?.explicitMol?.value !== newSmilesValue)
            this.setValue(newSmilesValue);
          e.stopImmediatePropagation();
        }
      });

      this.molInput.addEventListener('paste', (e) => {
        const text = e.clipboardData?.getData('text/plain');
        if (text != null && (isMolBlock(text) || checkSmiles(text))) {
          if (isMolBlock(text))
            e.preventDefault();
          this.setValue(text);
        }
      });
    }

    /** In case sketcher is opened in filter panel use EXTERNAL mode*/
    setExternalModeForSubstrFilter() {
      if (this.root.closest('.d4-filter'))
        this._mode = SKETCHER_MODE.EXTERNAL;
    }

    /** Resolves to the implementation once it is ready ({@link onSketcherReady}): at once when the current one is ready
     * and no switch of sketcher is under way, else at the next announcement. A switch begun before the call (the ≡ menu,
     * a thumbnail's dialog opening) is waited for. Await it instead of polling `sketcher.isInitialized`. */
    sketcherReady(): Promise<SketcherBase> {
      if (this._readySketcher !== null && this._readySketcher === this.sketcher)
        return Promise.resolve(this._readySketcher);
      return new Promise((resolve) => {
        const sub = this.onSketcherReady.subscribe((sketcher) => {
          sub.unsubscribe();
          resolve(sketcher);
        });
      });
    }

    /** True when the implementation is shown in a popup (not in the dialog a thumbnail in a popup opens). */
    isInPopupContainer(): boolean {
      return !!this.host.closest('.d4-popup-host');
    }

    /** True when the sketcher is in the context panel (a column's Filter pane, say). There a drawing is not made the
     * current object (see {@link syncCurrentObject}): the panel would show the molecule instead of what holds the
     * sketcher, and the sketcher would go with it at the first edit. */
    isInContextPanel(): boolean {
      return !!this.root.closest('.grok-prop-panel');
    }

    /** Resizes the current implementation to its host. */
    resize() {
      if (this.sketcher?.isInitialized) {
        this.sketcher?.resize();
        this.resized = true;
      }
    }

    /** Builds the sketcher's DOM, inplace or external, once: 100 ms after construction, or earlier when a host that needs
     * it now calls it (the substructure filter, once its card is in the page: the mode is then known). */
    createSketcher() {
      if (this._created)
        return;
      this._created = true;
      this.sketcherFunctions = Func.find({meta: {role: FUNC_TYPES.MOLECULE_SKETCHER}});
      this.setExternalModeForSubstrFilter();
      if (this._mode === SKETCHER_MODE.INPLACE)
        this.root.appendChild(this.createInplaceModeSketcher());
      else
        this.root.appendChild(this.createExternalModeSketcher());
    }

    updateExtSketcherContent() {
      ui.tools.waitForElementInDom(this.extSketcherDiv).then((_) => {
        const width = this.extSketcherDiv.parentElement!.clientWidth < 100 ? 100 : this.extSketcherDiv.parentElement!.clientWidth;
        const height = width / 2;
        if (!(this.isEmpty()) && this.extSketcherDiv.parentElement) {
          ui.empty(this.extSketcherDiv);
          const currentMolfile = this.sketcher?.explicitMol?.value ?? this.getMolFile();
          ui.tooltip.bind(this.extSketcherCanvas, () => this.createMoleculeTooltip(currentMolfile));
          const r = window.devicePixelRatio;
          canvasMol(0, 0, width * r, height * r, this.extSketcherCanvas, currentMolfile!, null, { normalizeDepiction: true, straightenDepiction: true })
            .then((_) => {
              ui.empty(this.extSketcherDiv);
              this.extSketcherDiv.append(this.extSketcherCanvas);
              this.extSketcherDiv.append(this.clearSketcherButton);
            });
        } else {
          ui.empty(this.extSketcherDiv);
          this.extSketcherDiv.append(this.emptySketcherLink);
        }
      });
    };

    createMoleculeTooltip(currentMolfile: string): HTMLElement{
      // a molecule typed as SMILES is held as it was typed, and the handler reads molblocks only
      const molfile = isMolBlock(currentMolfile) ? currentMolfile : convert(currentMolfile, Notation.Smiles, Notation.MolBlock);
      const molfileHandler = MolfileHandler.getInstance(molfile);
      const maxDelta = 10; // in case deltaX or deltaY exceeds maxDelata we assume molecule is large one and draw it in a tooltip
      const zoom = 20; // coefficient we use to calculate size of canvas to feet molecule
      const xCoords = molfileHandler.x;
      const yCoords = molfileHandler.y;
      const bondedAtoms = molfileHandler.pairsOfBondedAtoms;
      let tooltip: HTMLElement;
      if (xCoords.length > 1 && yCoords.length > 1 && bondedAtoms.length) {
        const distance = Math.sqrt(Math.pow((xCoords[bondedAtoms[0][0] - 1] - xCoords[bondedAtoms[0][1] - 1]), 2) +
          Math.pow((yCoords[bondedAtoms[0][0] - 1] - yCoords[bondedAtoms[0][1] - 1]), 2));
        const deltaX = (Math.max(...xCoords) - Math.min(...xCoords))/distance;
        const deltaY = (Math.max(...yCoords) - Math.min(...yCoords))/distance;
        tooltip = (deltaX > maxDelta || deltaY > maxDelta) ? this.drawToCanvas(deltaX*zoom, deltaY*zoom, molfile) : ui.divText('Click to edit');
      } else {
        tooltip = ui.divText('Click to edit');
      }
      return tooltip;
    }

    createClearSketcherButton(canvas: HTMLCanvasElement): HTMLButtonElement {
      const clearButton = ui.button('Clear', () => {
        this.setMolecule('');
        if (!this.sketcher || this.sketcher.isDetached) {
          this.onChanged.next(null);
        }
        this.updateExtSketcherContent();
      });
      ui.tooltip.bind(clearButton, 'Clear sketcher');
      clearButton.classList.add('chem-clear-sketcher-button');
      clearButton.onmouseover = () => {clearButton.style.visibility = 'visible';};
      canvas.onmouseenter = () => {clearButton.style.visibility = 'visible';};
      canvas.onmouseout = () => {clearButton.style.visibility = 'hidden';};
      return clearButton;
    }

    updateInvalidMoleculeWarning() {
      ui.empty(this.invalidMoleculeWarning);
      if (this.error) {
        this.invalidMoleculeWarning.append(this.errorDiv);
      }
    }

    createExternalModeSketcher(): HTMLElement {
      let sizeChangedSub: Subscription | null = null;
      const closeDlg = () => {
        this.sketcherDialogOpened = false;
        this.resized = false;
        this._autoResized = true;
        sizeChangedSub?.unsubscribe();
        sizeChangedSub = null;
      }

      this.extSketcherDiv = ui.div([], {style: {cursor: 'pointer'}});

      this.extSketcherDiv.onclick = () => {
        if (!this.sketcherDialogOpened) {
          this.sketcherDialogOpened = true;
          // The molecule Cancel goes back to, in its notation: the caller's string while the implementation shows it as it
          // was set (a SMARTS or a SMILES entered, which set as a molblock no implementation read: the sketcher reopened
          // empty after a Cancel), else the molecule held, as stored or as drawn
          const saved = this._heldNotated();

          const hostDlg = ui.dialog();
          hostDlg.add(this.createInplaceModeSketcher())
            .onOK(() => {
              this.updateExtSketcherContent(); //in case explicit mol has been set and hasn't been changed - add it to recent
              Sketcher.addToCollection(Sketcher.RECENT_KEY, this.sketcher?.explicitMol?.value ?? this.getMolFile());
              closeDlg();
              if (this._isSubstructureFilter && !this.filterOnChange)
                this.onChanged.next(null);
            })
            .onCancel(() => {
              closeDlg();
              this._setNotated(saved);
            })
            .show({ resizable: true });
          // deferred apply relies on the OK button, so the checkbox is only shown in the dialog
          if (this._isSubstructureFilter)
            this.filterOptionsDiv.append(this.filterOnChangeInput.root);
          hostDlg.root.append(this.filterOptionsDiv);
          sizeChangedSub = ui.onSizeChanged(hostDlg.root).subscribe((_) => {
            if (this.sketcherDialogOpened)
              if (!this.sketcher?.isInitialized)
                return;
              else
                //for some sketchers onSizeChanged is called once after dialog is just opened. We call resize() only when resized manually
                this._autoResized ? this._autoResized = false : this.resize();
          });
        }
      };


      this.updateExtSketcherContent();
      return this.extSketcherDiv;
    }

    createInplaceModeSketcher(): HTMLElement {
      const molInputDiv = ui.div();
      $(this.molInput).attr('placeholder', 'SMILES, MOLBLOCK, Inchi, ChEMBL id, etc');

      let optionsIcon = ui.iconFA('bars', (event: MouseEvent) => {
        const menuHost = ui.div([], {style: {position: 'fixed', zIndex: '100'}});
        this.host.parentElement?.prepend(menuHost);
        
        // Calculate optimal popup position to ensure it fits on screen
        const calculatePopupPosition = (element: HTMLElement, menuWidth: number = 160) => {
          const viewportWidth = window.innerWidth;
          let x = element.offsetWidth + 10;
                 
          // Adjust horizontal position if menu would go off-screen to the right
          if (element.getBoundingClientRect().left + x + menuWidth > viewportWidth)
            x -= menuWidth;
          
          // Ensure x is not negative (menu goes off-screen to the left)
          if (x < 0)
            x = 0;
          return x;
        };
        
        Menu.popup()
          .item('Copy as SMILES', () => navigator.clipboard.writeText(this.getSmiles()))
          .item('Copy as CXSMILES', () => navigator.clipboard.writeText(convert(this.getMolFile(), Notation.Unknown, Notation.CxSmiles)))
          .item('Copy as MOLBLOCK', () => navigator.clipboard.writeText(this.getMolFile()))
          .group('Recent')
          .items(Sketcher.getCollection(Sketcher.RECENT_KEY).map((m) => ui.tools.click(this.drawToCanvas(150, 60, m), () => this.setMolecule(m))), () => { })
          .endGroup()
          .group('Favorites') //in case explicit mol has been set and hasn't been changed - add it to favorites
          .item('Add to Favorites', () => Sketcher.addToCollection(Sketcher.FAVORITES_KEY, this.sketcher?.explicitMol?.value ?? this.getMolFile())) 
          .separator()
          .items(Sketcher.getCollection(Sketcher.FAVORITES_KEY).map((m) => ui.tools.click(this.drawToCanvas(150, 60, m), () => this.setMolecule(m))), () => { })
          .endGroup()
          .separator()
          .items(this.sketcherFunctions.map((f) => f.friendlyName), (friendlyName: string) => {
            // The pick is the session's sketcher, and the account's from now on, sent to the server at once (a page
            // reloaded right after keeps it); and this host's, which may hold another than the session's (a host made
            // before the session's last switch): it switches unless it holds the pick already.
            currentSketcherType = friendlyName;
            if (grok.userSettings.getValue(STORAGE_NAME, KEY) !== friendlyName) {
              grok.userSettings.add(STORAGE_NAME, KEY, friendlyName);
              grok.userSettings.flush();
            }
            if (this._sketcherType === friendlyName)
              return;
            this.sketcherType = friendlyName;
            if (!this.resized)
              this._autoResized = true;
          },
            {
              isChecked: (item) => item === this._sketcherType, toString: item => item,
              radioGroup: 'sketcher type'
            })
          .show({element: menuHost, x: this.host.parentElement ? calculatePopupPosition(this.host.parentElement) : 10, y: 10});
      }, 'Options');
      $(optionsIcon).addClass('d4-input-options');
      molInputDiv.append(ui.div([this.molInput, optionsIcon], 'grok-sketcher-input'));
      this.calculating = false;
      this.sketcherType = this._ownSketcherType ?? currentSketcherType;

      // A column that fills its parent: the input row takes its own height, the host what is left, and the
      // invalid-molecule warning, drawn over the sketcher, none (css/styles.css, .chem-inplace-sketcher). It replaces a
      // height of 90%, a fudge for the input row: in a box sized from outside (a resized dialog, a dialog shown with a
      // size) it left a margin under the sketcher, a tenth of the box less the row, and at 100% the row pushed the
      // sketcher's bottom under the footer. Without the input row (showInput: false) the host takes it all.
      this.inplaceSketcherDiv = ui.div([
        ...(this._showInput ? [molInputDiv] : []),
        this.loader,
        this.host,
        this.invalidMoleculeWarning], 'chem-inplace-sketcher');

      return this.inplaceSketcherDiv;
    }

    // id that tracks id of changing sketcher type, so that multiple waitfordoms do not accumulate.
    private _sketcherChangeId = 0; 
    /** The sketcher this host shows, or is switching to: its options menu checks it. */
    private _sketcherType: string | null = null;
    /** The sketcher this host shows whatever the session's ({@link ISketcherOptions.sketcherType}); null: the session's. */
    private _ownSketcherType: string | null = null;
    /** Whether the input row is shown ({@link ISketcherOptions.showInput}). */
    private readonly _showInput: boolean = true;
    private _setSketcherType(sketcherType: string): void {
      this._sketcherType = sketcherType;
      const valuesSet = this._valuesSet;
      // a switch begins: sketcherReady() waits for the implementation it brings
      const switchId = ++this._switches;
      this._readySketcher = null;
      // The molecule the implementation this switch brings is to show, in its notation. While the implementation shows
      // the caller's string as it was set (its explicitMol), that string. Once the user has drawn on it, its drawing, which
      // the value last set no longer describes: as SMARTS when that value was a query given as SMARTS, else as a molblock,
      // which holds whatever was drawn (a query's atom lists, its coordinates) where SMILES holds no query (a query drawn
      // over a SMILES typed in the field came back empty, or without its query). Else, none initialized, the value stored.
      const getMolecule = async (): Promise<NotatedMolecule | null> => {
        const shown = this.sketcher?.explicitMol;
        if (shown)
          return {notation: shown.notation, value: shown.value};
        const molblock = this.molFileUnits === Notation.MolBlock ? 'molblock' : 'molblockV3000';
        if (this.sketcher?.isInitialized) {
          return this._smarts !== null ? {notation: 'smarts', value: (await this.getSmarts()) ?? ''} :
            {notation: molblock, value: this.getMolFile()};
        }
        return this._molfile !== null ? {notation: molblock, value: this._molfile} :
          this._smarts !== null ? {notation: 'smarts', value: this._smarts} :
          this._smiles !== null ? {notation: 'smiles', value: this._smiles} : null;
      };
      getMolecule().then(async (molecule) => {
        // What the implementation shows is the host's molecule from here on, stored in its notation (unless a value was set
        // meanwhile): an implementation that reads the host's molecule as it initializes (Ketcher) reads the drawing, not
        // the value last set, which the drawing replaced
        if (molecule !== null && this._valuesSet === valuesSet)
          this._storeNotated(molecule);
        this._sketcherTypeChanged = true; //variable to check if refresh should be called on filter
        this._setSketcherSize(); //set default size to show update indicator
        ui.setUpdateIndicator(this.host, true);
        this.changedSub?.unsubscribe();
        const sketcherFunc = this.sketcherFunctions.find(e => e.friendlyName == sketcherType|| e.name === sketcherType) ?? this.sketcherFunctions.find(e => e.friendlyName == DEFAULT_SKETCHER);
        this._sketcherChangeId++;
        const localChangeId = this._sketcherChangeId;
        await ui.tools.waitForElementInDom(this.root);
        if (localChangeId !== this._sketcherChangeId)
          return;
        // in case sketcher type has been changed while previous sketcher was loading: the session's, or this host's own
        if ((this._ownSketcherType ?? currentSketcherType) !== sketcherType)
          return;
        const sketcher = await sketcherFunc!.apply();
        // A later switch began while the function applied (a package not in the browser's cache loads for seconds): the
        // sketcher chosen then is the host's, and this one, never shown, is let go
        if (switchId !== this._switches || localChangeId !== this._sketcherChangeId) {
          sketcher?.detach();
          return;
        }
        this.sketcher = sketcher; //setting this.sketcher only after ensuring that this is last selected sketcher
        ui.empty(this.host);
        this.host.appendChild(this.sketcher!.root);
        this._setSketcherSize(); //update sketcher size according to base sketcher width and height
        if (this.isInPopupContainer()) //workaround for sketcher not to be truncated when showed in a popup menu in the end of the screen (on last dataframe column)
          this.host.style.minWidth = `0px`;
        await sketcher.init(this);
        // A later switch began while this one initialized: the host, its change subscription and its molecule are that
        // switch's now
        if (switchId !== this._switches || this.sketcher !== sketcher)
          return;
        ui.setUpdateIndicator(this.host, false);
        this._sketcherTypeChanged = false;
        this.changedSub = this.sketcher!.onChanged.subscribe((_: any) => {
          // read before the listeners run: a filter's listener filters the table, and the context panel, rebuilt, takes
          // the sketcher out of it; a sketcher out of the page is no one drawing
          const sync = this.syncCurrentObject && this.root.isConnected && !this.isInContextPanel();
          const molFile = this.getMolFile();
          this.validate(molFile);
          this.onChanged.next(null);
          for (let callback of this.listeners)
            callback();
          if (sync && !Sketcher.isEmptyMolfile(molFile))
            this._makeCurrent(molFile);
        });
        // a value set while the implementation initialized was only stored, and is newer than the one taken above, which
        // is set otherwise, as stored: with the setter of its notation, not guessed from the string; an empty one is not
        // loaded: the implementation starts empty, and Ketcher takes strokes before it is ready, which loading it would wipe
        if (this._valuesSet !== valuesSet ||
          (molecule !== null && molecule.value && !Sketcher.isEmptyMolfile(molecule.value)))
          this._setStoredMolecule();
        // Ready: initialized, listened to, showing the host's molecule. Announced here, synchronously, so a subscriber
        // acts before any user input; unless a later switch has begun, whose implementation will be announced instead.
        if (switchId === this._switches && this.sketcher === sketcher) {
          this._readySketcher = sketcher;
          this.onSketcherReady.next(sketcher);
        }
        if (switchId === this._detachedSwitch) {
          this.changedSub?.unsubscribe();
          if (!sketcher.isDetached)
            sketcher.detach();
        }
      });
    }

    /** The molecule the host holds, in its notation, unconverted: the caller's string while the implementation shows it
     * as it was set; else, none initialized, the value stored (a SMARTS or a SMILES as it is); else the drawing, as a
     * molblock (V3000 when the value last set was). */
    private _heldNotated(): NotatedMolecule {
      const shown = this.sketcher?.explicitMol;
      if (shown)
        return {notation: shown.notation, value: shown.value};
      if (!this.sketcher?.isInitialized) {
        if (this._smarts !== null)
          return {notation: 'smarts', value: this._smarts};
        if (this._smiles !== null)
          return {notation: 'smiles', value: this._smiles};
      }
      return {notation: this.molFileUnits === Notation.MolBlock ? 'molblock' : 'molblockV3000', value: this.getMolFile()};
    }

    /** The molblock this host last made the current object ({@link _makeCurrent}), or null. */
    private _currentMolFile: string | null = null;

    /** Makes the drawing `molFile` the current object. An object set as current is kept for a second against other
     * changes (`grok.shell.o` freezes it); the host's next drawing replaces its own last one all the same: a second
     * stroke within that second left the context panel on the drawing before it. Anything else made current since
     * (a cell, a column) is replaced only as `grok.shell.o` replaces it. */
    private _makeCurrent(molFile: string): void {
      const o = grok.shell.o;
      const own = this._currentMolFile !== null && o instanceof SemanticValue && o.semType === SEMTYPE.MOLECULE &&
        o.value === this._currentMolFile;
      if (own && o.value === molFile)
        return;
      grok.shell.setCurrentObject(SemanticValue.fromValueType(molFile, SEMTYPE.MOLECULE, UNITS.Molecule.MOLBLOCK),
        true, own);
      this._currentMolFile = molFile;
    }

    /** Sets a molecule with the setter of its notation. */
    private _setNotated({notation, value}: NotatedMolecule): void {
      if (notation === 'smarts')
        this.setSmarts(value);
      else if (notation === 'smiles')
        this.setSmiles(value);
      else
        this.setMolFile(value);
    }

    private _setStoredMolecule(): void {
      if (this._molfile !== null)
        this.setMolFile(this._molfile);
      else if (this._smarts !== null)
        this.setSmarts(this._smarts);
      else if (this._smiles !== null)
        this.setSmiles(this._smiles);
    }

    /** Stores a molecule as the host's, in its notation, as its setter stores it, without setting it on the
     * implementation or validating it again. */
    private _storeNotated({notation, value}: NotatedMolecule): void {
      this._smiles = notation === 'smiles' ? value : null;
      this._smarts = notation === 'smarts' ? value : null;
      this._molfile = notation === 'molblock' || notation === 'molblockV3000' ? value : null;
      this.molFileUnits = this._molfile !== null && value && value.includes('V3000') ? Notation.V3KMolBlock : Notation.MolBlock;
    }

    private _setSketcherSize() {
      this.host.style.minWidth = `${this.width}px`;
      this.host.style.minHeight = `${this.height}px`;
    }

    static readonly FAVORITES_KEY = 'chem-molecule-favorites';
    static readonly RECENT_KEY = 'chem-molecule-recent';

    static getCollection(key: string): string[] {
      return JSON.parse(localStorage.getItem(key) ?? '[]');
    }

    static addToCollection(key: string, molecule: string) {
      const molecules = Sketcher.getCollection(key);
      Sketcher.checkDuplicatesAndAddToStorage(molecules, molecule, key);
    }

    static checkDuplicatesAndAddToStorage(storage: string[], molecule: string, localStorageKey: string) {
      if (!Sketcher.isEmptyMolfile(molecule)) {
        storage.length ?
        grok.functions
          .call('Chem:removeDuplicates', { molecules: storage, molecule: molecule })
          .then((array: any) => localStorage.setItem(localStorageKey, JSON.stringify([molecule, ...array.slice(0, 9)]))) :
        localStorage.setItem(localStorageKey, JSON.stringify([molecule]));
      }
    }

    /** True for an empty value: '' or a molblock with no atoms, V2000 or V3000 (WHITE_MOLBLOCK_V_3000 included, whose
     * header is two lines, not three). */
    static isEmptyMolfile(molFile: string): boolean {
      const rowWithAtomsAndNotation = molFile && molFile.split("\n").length >= 4 ? molFile.split("\n")[3] : '';
      return (molFile == null || molFile == '' ||
       (rowWithAtomsAndNotation.trimStart()[0] === '0' && rowWithAtomsAndNotation.trimEnd().endsWith('V2000')) ||
       (molFile.includes('V3000') && /^M  V30 COUNTS 0 /m.test(molFile)));
    }


    detach() {
      this._detachedSwitch = this._switches;
      this.changedSub?.unsubscribe();
      this.sketcher?.detach();
      super.detach();
    }

    drawToCanvas(w: number, h: number, molecule: string): HTMLElement{
      const imageHost = ui.canvas();
      canvasMol(0, 0, w, h, imageHost, molecule, null, {normalizeDepiction: true, straightenDepiction: true});
      return imageHost;
    }

  }

  /**
   * Computes similarity scores for molecules in the input vector based on a preferred similarity score.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/similarity-scoring-scores}
   * @param column - Column with molecules to search in
   * @param molecule - Reference molecule in one of formats supported by RDKit:
   *   smiles, cxsmiles, molblock, v3Kmolblock, and inchi
   * @param settings - Properties for the similarity function (type, parameters, etc.)
   * @returns Column of corresponding similarity scores */
  export async function getSimilarities(column: Column, molecule: string = '', settings: object = {}): Promise<Column | null> {

    const result = await grok.functions.call('Chem:getSimilarities', {
      'molStringsColumn': column,
      'molString': molecule
    });
    // TODO: figure out what's the state in returning columns from package functions
    return (molecule.length != 0) ? result.columns.byIndex(0) : null;

  }

  /**
   * Computes similarity scores for molecules in the input vector based on a preferred similarity score.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/similarity-scoring-sorted}
   * @param column - Column with molecules to search in
   * @param molecule - Reference molecule in one of formats supported by RDKit:
   *   smiles, cxsmiles, molblock, v3Kmolblock, and inchi
   * @param settings - Properties for the similarity function
   * @param settings.limit - Would return top limit molecules based on the score
   * @param settings.cutoff - Would drop molecules which score is lower than cutoff
   * @returns DataFrame with 3 columns:
   *   - molecule: original molecules string representation from the input column
   *   - score: similarity scores within the range from 0.0 to 1.0;
   *            DataFrame is sorted descending by this column
   *   - index: indices of the molecules in the original input column */
  export async function findSimilar(column: Column, molecule: string = '', settings = {
    limit: Number.MAX_VALUE,
    cutoff: 0.0
  }): Promise<DataFrame | null> {
    const result = await grok.functions.call('Chem:findSimilar', {
      'molStringsColumn': column,
      'molString': molecule,
      'limit': settings.limit,
      'cutoff': settings.cutoff
    });
    return (molecule.length != 0) ? result : null;
  }


  /**
   * Returns the specified number of most diverse molecules in the column.
   * See example: {@link https://datagrok.ai/help/datagrok/solutions/domains/chem/#similarity-and-diversity-search}
   * @param column - Column with molecules to search in
   * @param settings - Settings
   * @param settings.limit - Would return top limit molecules
   * @returns DataFrame with 1 column:
   *   - molecule: set of diverse structures */
  export async function diversitySearch(column: Column, settings = {limit: Number.MAX_VALUE}): Promise<DataFrame> {
    const result = await grok.functions.call('Chem:getDiversities', {
      'molStringsColumn': column,
      'limit': settings.limit
    });
    return result;
  }

  /**
   * Searches for a molecular pattern in a given column, returning a bitset with hits.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/substructure-search}
   * @param column - Column with molecules to search
   * @param pattern - Pattern, either one of which RDKit supports
   * @param settings */
  export async function searchSubstructure(column: Column, pattern: string = '', settings: {
    molBlockFailover?: string;
  } = {}): Promise<BitSet> {

    return (await grok.functions.call('Chem:searchSubstructure', {
      'molStringsColumn': column,
      'molString': pattern,
      'molBlockFailover': (settings.hasOwnProperty('molBlockFailover') ? settings.molBlockFailover : '') ?? ''
    })).get(0);
  }

  /**
   * Performs R-group analysis.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/descriptors}
   * @param table - Table.
   * @param column - Column name with molecules to analyze.
   * @param core - Core molecule. */
  export async function rGroup(table: DataFrame, column: string, core: string): Promise<DataFrame> {
    return await grok.functions.call('Chem:FindRGroups', {
      molecules: column, df: table, core: core, prefix: 'R'
    });
  }

  /**
   * Finds Most Common Substructure in the specified column.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/mcs}
   * @param column - Column with SMILES to analyze. */
  export async function mcs(table: DataFrame, column: string, returnSmarts: boolean = false,
    exactAtomSearch = true, exactBondSearch = true): Promise<string> {
    return await grok.functions.call('Chem:FindMCS', {
      'molecules': column,
      'df': table,
      'exactAtomSearch': exactAtomSearch,
      'exactBondSearch': exactBondSearch,
      'returnSmarts': returnSmarts
    });
  }

  /**
   * Calculates specified descriptors for the molecular column.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/descriptors}
   *
   * @param table - Table.
   * @param column - Column name with SMILES to calculate descriptors for.
   * @param descriptors - RDKit descriptors to calculate. */
  export async function descriptors(table: DataFrame, column: string, descriptors: string[]): Promise<DataFrame> {
    await grok.functions.call('Chem:chemDescriptors', {'table': table,
      'molecules': table.columns.byName(column), 'descriptors': descriptors});
    return table;
  }

  /**
   * Returns available descriptors tree.
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/descriptors}
   * */
  export async function descriptorsTree(): Promise<object> {
    return await grok.functions.call('Chem:chemDescriptorsTree');
  }

  /**
   * Renders a molecule to SVG
   * See example: {@link https://public.datagrok.ai/js/samples/domains/chem/mol-rendering}
   * @param smiles - accepts smiles/molfile format
   * @param options - OCL.IMoleculeToSVGOptions */
  export function svgMol(
    smiles: string, width: number = 300, height: number = 200,
    options?: { [key: string]: boolean | number | string }
  ): HTMLDivElement {
    let root = document.createElement('div');
    // @ts-ignore
    import('openchemlib/full.js').then((OCL) => {
      const isMolFile = smiles.includes('M  END');
      if (!isMolFile && smiles.length > 5000)
        return;
      let m = smiles.includes('M  END') ? OCL.Molecule.fromMolfile(smiles) : OCL.Molecule.fromSmiles(smiles);
      root.innerHTML = m.toSVG(width, height, undefined, options);
    });
    return root;
  }

  /**
   * Renders a molecule to canvas (Chem's `canvasMol`: by the Chemical Engine in effect, Crux or RDKit)
   * TODO: should NOT be async
   * See example: {@link }
   * */
  export async function canvasMol(
    x: number, y: number, w: number, h: number,
    canvas: Object, molString: string, scaffoldMolString: string | null = null,
    options = {normalizeDepiction: true, straightenDepiction: true}
  ): Promise<void> {
    await grok.functions.call('Chem:canvasMol', {
      'x': x, 'y': y, 'w': w, 'h': h, 'canvas': canvas,
      'molString': molString, 'scaffoldMolString': scaffoldMolString ?? '',
      'options': options
    });
  }

  /** Draws a molecule (Chem's renderer). `cache: false` keeps no picture in the renderer's caches afterwards: for
   * very large one-off drawings, such as a full-screen dialog's. */
  export function drawMolecule(molString: string, w?: number, h?: number, popupMenu: boolean = false,
    cache: boolean = true): HTMLDivElement {
    const molDiv = ui.div();
    // `cache` only when off: the call stays as it was for a Chem without the parameter
    grok.functions.call('Chem:drawMolecule', {
      'molStr': molString, 'w': w, 'h': h, 'popupMenu': popupMenu, ...(cache ? {} : {'cache': false}),
    })
      .then((res: HTMLElement) => molDiv.append(res));
    return molDiv;
  }

  /**
   * Sketches Molecule sketcher.
   * @param onChangedCallback - a function that accepts (smiles, molfile)
   * @param smiles - Initial molecule */
  export function sketcher(onChangedCallback: (smiles: string, molfile: string) => void, smiles: string = ''): HTMLElement {
    return api.grok_Chem_Sketcher(onChangedCallback, smiles);
  }

  export function convert(s: string, sourceFormat: Notation, targetFormat: Notation): string {
    const convertFunc = Func.find({package: 'Chem', name: 'convertMolNotation'})[0];
    const funcCall: FuncCall = convertFunc.prepare({molecule: s, sourceNotation: sourceFormat, targetNotation: targetFormat});
    funcCall.callSync();
    const resultMolecule = funcCall.getOutputParamValue();
    return resultMolecule;
  }

  export function checkSmiles(s: string): boolean {
    const isSmilesFunc = Func.find({package: 'Chem', name: 'isSmiles'})[0];
    const funcCall: FuncCall = isSmilesFunc.prepare({s});
    funcCall.callSync();
    const resultBool = funcCall.getOutputParamValue();
    return resultBool;
  }

  /** Whether a one-line text has a bracket atom whose H count only a query would write: an aliphatic organic-subset
   * element with an H count and nothing else (`[NH2]`, `[CH3]`, `[OH]`, `[NH]`), a bracket SMILES does not need. A bracket
   * SMILES needs is a molecule's, not a query's: a stereo centre (`[C@@H]`), an aromatic N-H (`[nH]`), a charge
   * (`[NH3+]`), an isotope (`[13CH3]`), an atom map (`[CH3:1]`); so is a bracket hydrogen (`[2H]`, `[H+]`) and an element
   * whose symbol starts with H (`[Hg]`). RDKit writes no bracket a SMILES does not need, so a canonical SMILES copied from
   * a table stays a molecule (pasted with its stereo it was read as SMARTS, every atom aromatic- or aliphatic-only, and
   * Similar found nothing; reported 2026-11-23). */
  function hasBracketHCount(s: string): boolean {
    const text = s.trim();
    return !/\s/.test(text) && /\[(?:Cl|Br|B|C|N|O|P|S|F|I)H\d*\]/.test(text);
  }

  export function isSmarts(s: string): boolean {
    const isSmartsFunc = Func.find({package: 'Chem', name: 'isSmarts'});
    if (isSmartsFunc.length) {
      const funcCall: FuncCall = isSmartsFunc[0].prepare({s});
      funcCall.callSync();
      const resultBool = funcCall.getOutputParamValue();
      return resultBool;
    }
    return false;
  }

  export function smilesFromSmartsWarning(): string {
    grok.shell.warning(`Smarts cannot be converted to smiles`);
    return '';
  }

}
