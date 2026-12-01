/** See {@link ../CLAUDE.md} for developer documentation. */
/* eslint-disable camelcase */
/* eslint-disable guard-for-in */
/* eslint-disable max-params */
/* eslint-disable max-len */
/* eslint-disable max-lines */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {Subscription} from 'rxjs';

import * as chemSearches from './chem-searches';
import {GridCellRendererProxy, RDKitCellRenderer} from './rendering/rdkit-cell-renderer';
import {assure} from '@datagrok-libraries/utils/src/test';
import {OpenChemLibSketcher} from './open-chem/ocl-sketcher';
import {CruxSketcher} from './crux/crux-sketcher';
import {_importSdf} from './open-chem/sdf-importer';
import Sketcher = DG.chem.Sketcher;
import {FuncCallParamsEditor, MessageFuncCallEditor} from '@datagrok-libraries/utils/src/func-call-params-editor';
import {runActivityCliffs, getActivityCliffsEmbeddings, ISequenceSpaceResult} from '@datagrok-libraries/ml/src/viewers/activity-cliffs';
import {ActivityCliffsEditor as ActivityCliffsFunctionEditor}
  from '@datagrok-libraries/ml/src/functionEditors/activity-cliffs-function-editor';
import {
  MAX_SUBSTRUCTURE_SEARCH_ROW_COUNT, elementsTable,
  CHEM_SPACE_EMBEDDING_COL,
  CHEM_SPACE_CLUSTER_COL,
  SubstructureSearchType,
  FilterOperatorSet,
} from './constants';
import {MAX_SMILES_LENGTH} from './utils/chem-constants';
import {similarityMetric} from '@datagrok-libraries/ml/src/distance-metrics-methods';
import {calculateDescriptors, getDescriptorsTree} from './descriptors/descriptors-engine';
import {addDescriptorsColsToDf, DescriptorsEditor, getDescriptorsSingle, getSelected} from './descriptors/descriptors-calculation';
import {identifiersWidget, getMapIdentifiers, MapIdentifiersEditor, textToSmiles} from './widgets/identifiers';

//widget imports
import {SubstructureFilter} from './widgets/chem-substructure-filter';
import {drugLikenessWidget} from './widgets/drug-likeness';
import {addPropertiesAsColumns, getChemPropertyFunc, getPropertiesAsColumns, propertiesWidget} from './widgets/properties';
import {structuralAlertsWidget} from './widgets/structural-alerts';
import {pharmacophoreFeaturesWidget} from './widgets/pharmacophore-features';
import {getPharmacophoreFeaturesByFamilies, PharmFamilySet} from './panels/pharmacophore-features';
import {structure2dWidget} from './widgets/structure2d';
import {getToxicityAlertsColumns, getToxicityRisksColumns, toxicityWidget} from './widgets/toxicity';
import {_synthonSubstructureSearchWidget, _synthonSimilaritySearchWidget, getSynthonSpaces, synthonSearch}
  from './widgets/synthon-search';

//panels imports
import {getInchiKeysImpl, getInchisImpl} from './panels/inchi';
import {getMolColumnPropertyPanel} from './panels/chem-column-property-panel';
import {ScaffoldTreeViewer} from './widgets/scaffold-tree';
import {ScaffoldTreeFilter} from './widgets/scaffold-tree-filter';
import {Fingerprint, hasNewLines} from './utils/chem-common';
import * as chemCommonRdKit from './utils/chem-common-rdkit';
import {getMolSafe, _isSmarts, getQueryMolSafe, readsAsQuery, isSmilesSyntax,
  withoutCxExtension, validationMessage, ValidationOptions} from './utils/mol-creation_rdkit';
import {canonicalWith} from './utils/chem-common-rdkit';
import {_convertMolNotation, convertNotationForColumn, molToMolblock, asSmiles} from './utils/convert-notation-utils';
import {getAtomsColumn, checkPackage} from './utils/elemental-analysis-utils';
import {getSdfString, saveAsSdfDialog} from './utils/sdf-utils';
import {getSimilaritiesMarix, similarityMatrix} from './utils/similarity-utils';

//analytical imports
import {ActivityCliffsParams, createPropPanelElement, createTooltipElement} from './analysis/activity-cliffs';
import {chemDiversitySearch, ChemDiversityViewer} from './analysis/chem-diversity-viewer';
import {chemSimilaritySearch, ChemSimilarityViewer} from './analysis/chem-similarity-viewer';
import {chemSpace, runChemSpace} from './analysis/chem-space';
import {RGroupDecompRes, RGroupParams, rGroupAnalysis, rGroupDecomp} from './analysis/r-group-analysis';
import {MatchedMolecularPairsViewer} from './analysis/molecular-matched-pairs/mmp-viewer/mmp-viewer';
import {SarMatrixEditor} from './analysis/sar-matrix/sar-matrix-editor';
import {dockSarMatrixTabs, SarMatrixViewer} from './analysis/sar-matrix/sar-matrix-viewer';

//file importers
import {_importTripos} from './file-importers/mol2-importer';
import {_importSmi} from './file-importers/smi-importer';

import {Chem} from './scripts-api';
import {renderMolecule} from './rendering/render-molecule';
import {RDKitReactionRenderer} from './rendering/rdkit-reaction-renderer';
import {cruxDrawsReactions, warmCruxReactionDrawing} from './rendering/crux-reaction-drawing';
import {detectCdxmlColumn} from './rendering/cdxml-reaction-cells';
import {reactionPanel} from './widgets/reaction-panel';
import {installReactionExportMenu} from './widgets/reaction-export';
import {checksPanel, checksShown} from './widgets/checks-panel';
import {moleculeEditorReadFailure, unchangedByEdit, watchMoleculeEditor} from './utils/footguns/editors';
import {embed3d, structure3dWidget} from './widgets/structure3d';
import {BitArrayMetrics, BitArrayMetricsNames} from '@datagrok-libraries/ml/src/typed-metrics';
import {
  _demoActivityCliffs, _demoActivityCliffsLayout, _demoChemicalSpace, _demoChemOverview, _demoMMPA, _demoSarMatrix,
  _demoSarMatrixProtac,
  _demoRgroupAnalysis, _demoRGroups, _demoScaffoldTree, _demoSimilarityDiversitySearch,
} from './demo/demo';
import {getStructuralAlertsByRules, RuleSet, STRUCT_ALERTS_RULES_NAMES} from './panels/structural-alerts';
import {getmolColumnHighlights} from './widgets/col-highlights';
import {RDModule} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import {malformedDataWarning} from './utils/malformed-data-utils';
import {moleculePanel} from './utils/ui-utils';
import {DimReductionBaseEditor} from '@datagrok-libraries/ml/src/functionEditors/dimensionality-reduction-editor';
import {getEmbeddingColsNames}
  from '@datagrok-libraries/ml/src/multi-column-dimensionality-reduction/reduce-dimensionality';
import {Options} from '@datagrok-libraries/utils/src/type-declarations';
import {ITSNEOptions, IUMAPOptions} from '@datagrok-libraries/ml/src/multi-column-dimensionality-reduction/multi-column-dim-reducer';
import {DimReductionMethods} from '@datagrok-libraries/ml/src/multi-column-dimensionality-reduction/types';
import {getMCS} from './utils/most-common-subs';
import JSZip from 'jszip';
import {MolfileHandler} from '@datagrok-libraries/chem-meta/src/parsing-utils/molfile-handler';
import {MolfileHandlerBase} from '@datagrok-libraries/chem-meta/src/parsing-utils/molfile-handler-base';
import {fetchWrapper} from '@datagrok-libraries/utils/src/fetch-utils';
import {CHEM_PROP_MAP} from './open-chem/ocl-service/calculations';
import {oclMol} from './utils/chem-common-ocl';
import {MpoProfileEditor} from '@datagrok-libraries/statistics/src/mpo/mpo-profile-editor';
import {OCLService} from './open-chem/ocl-service';
import {MpoProfileDialog} from './analysis/mpo';
import {MmmpFunctionEditor, MmpDiffTypes} from './analysis/molecular-matched-pairs/mmp-function-editor';
import {SCALING_METHODS} from './analysis/molecular-matched-pairs/mmp-viewer/mmp-constants';
import {scaleActivity} from './analysis/molecular-matched-pairs/mmp-viewer/mmpa-utils';
import {MixtureCellRenderer} from './rendering/mixture-cell-renderer';
import {createMixtureTreeWidget, createMixtureWidget, mixtureSmiles} from './utils/mixfile';
import {biochemicalPropertiesDialog} from './widgets/biochem-properties-widget';
import {checkCurrentView} from '@datagrok-libraries/utils/src/view-utils';
import {getMpoScoreColumnName, isDesirabilityProfile, mpo, PropertyDesirability, WEIGHTED_AGGREGATIONS_LIST, WeightedAggregation} from '@datagrok-libraries/statistics/src/mpo/mpo';
import {DESIRABILITY_PROFILE_TYPE} from '@datagrok-libraries/statistics/src/mpo/mpo-types';
//@ts-ignore
import '../css/chem.css';
import {addDeprotectedColumn, DeprotectEditor} from './analysis/deprotect';
import {MpoProfilesView} from './mpo/mpo-profiles-view';

import $ from 'cash-dom';
import {MpoProfileCreateView} from './mpo/mpo-create-profile';
import {mpoProfileStore, parseMpoProfile} from './mpo/mpo-profile-store';
import {MpoProfileHandler} from './mpo/mpo-profile-handler';
import {applyDesirabilityTags, collectMpoResultColumns, computeMpo, findSuitableProfiles, MPO_PROFILE_CHANGED_EVENT} from './mpo/utils';
import {removeWaterAndSalts, runTransformationReaction} from './utils/reactions/reactions';
import {transformationReactionsUI, transformationReactionsView, twoComponentReactionsView, twoComponentReactionUI} from './utils/reactions/ui';
import {byEngineAsync, byEngineModule, cruxModule, cruxReady, engineLoaded, engineModule, engineModuleSync,
  onEngineSwitch, rdkitModule, requestedEngine} from './engine/chem-engine';
import {convertMolNotationByCrux} from './engine/worker-jobs';
import {cruxRenewals, holdCruxForTests, noteCruxError} from './engine/crux-module';
import {getCruxService} from './crux/crux-searches';
import {clusterMcsByEngine, molzip as molzipOnCrux, MolzipParams} from './engine/analysis-jobs';
import {getMacromoleculeAssembler as cruxMacromoleculeAssembler} from './engine/biopolymer';
import type {IMacromoleculeAssembler} from '@datagrok-libraries/chem-meta/src/macromolecule-assembler';
import {atomsColumnByEngine, beautifyMolsByEngine, coordGenCoordsByEngine, flattenMoleculesByEngine,
  validationTextsByEngine} from './engine/molecule-jobs';
import * as pythonFree from './python-free';

export {getMCS};
export * from './package.g';

/** `validateMolecule` on Crux's main-thread module: a read Crux throws for, or a renewal of the module while it reads
 * (its log lost), is RDKit's (utils/mol-creation_rdkit.ts `validationMessage`). */
const CRUX_VALIDATION: ValidationOptions = {rethrow: true, renewals: cruxRenewals};

/** Temporary polyfill */

function getDecoratorFunc() {
  return function(_args: any) {
    return function(
      _target: any,
      _propertyKey: string,
      _descriptor: PropertyDescriptor,
    ) { };
  };
}

// Ensure decorators object exists and polyfill missing decorators
if (!grok.decorators)
  (grok as any).decorators = {};

const decorators = [
  'func', 'init', 'param', 'panel', 'editor', 'demo', 'app',
  'appTreeBrowser', 'fileHandler', 'fileExporter', 'model', 'viewer', 'filter', 'cellRenderer', 'autostart',
  'dashboard', 'folderViewer', 'semTypeDetector', 'packageSettingsEditor', 'functionAnalysis', 'converter',
  'fileViewer', 'model', 'treeBrowser', 'polyfill',
];

decorators.forEach((decorator) => {
  if (!(grok.decorators as any)[decorator])
    (grok.decorators as any)[decorator] = getDecoratorFunc();
});

/** End temporary polyfill */

const SKETCHER_FUNCS_FRIENDLY_NAMES: { [key: string]: string } = {
  OpenChemLib: 'OpenChemLib',
  Ketcher: 'Ketcher',
  Marvin: 'Marvin',
  ChemDraw: 'ChemDraw',
  Crux: 'Crux',
};

/** The sketcher of a user who never picked one (no `sketcher/selected` user setting) and whose groups set no
 * Sketcher setting: the Sketcher setting's default (package.json); also the fallback for a pick whose package is gone. */
const DEFAULT_CHEM_SKETCHER = 'Crux';

const PREVIOUS_SKETCHER_NAMES: { [key: string]: string } = {
  'Open Chem Sketcher': 'OpenChemLib',
  'ketcherSketcher': 'Ketcher',
  'Marvin JS': 'Marvin',
  'Chem Draw': 'ChemDraw',
};
let container: DG.DockerContainer;

export const _package: DG.Package = new DG.Package();

const MOLECULE_FILTER_OPERATORS: [SubstructureSearchType, string][] = [
  [SubstructureSearchType.CONTAINS, 'has substructure'],
  [SubstructureSearchType.INCLUDED_IN, 'is substructure of'],
  [SubstructureSearchType.EXACT_MATCH, 'matches exactly'],
  [SubstructureSearchType.STEREO_AGNOSTIC, 'matches ignoring stereo'],
  [SubstructureSearchType.IS_SIMILAR, 'is similar to'],
];
export let _properties: any;

let _rdRenderer: RDKitCellRenderer | undefined;
export let renderer: GridCellRendererProxy;

/** The one molecule renderer for every drawing: the platform's Molecule cells, `Chem:rdKitCellRenderer`
 *  (`drawMolecule`, the panels and dialogs), the SAR Matrix viewer: one set of caches and one subscription. Made by
 *  `initChemInt`, or on first use where the package's init has not run (the test bundle); making it reads no module,
 *  but its RDKit side draws only once RDKit's is loaded (engine/chem-engine.ts `rdkitModule`). */
export function getMoleculeRenderer(): RDKitCellRenderer {
  return _rdRenderer ??= new RDKitCellRenderer();
}
let _initChemPromise: Promise<void> | null = null;
/** Ends the hold `setCruxLoadHeldForTests(true)` started (null: none). */
let releaseCruxHold: (() => void) | null = null;
const CRUX_HOLD_LIMIT_MS = 120000;

let mpoTreeBrowserSub: Subscription | null = null;

async function initChemInt(): Promise<void> {
  chemCommonRdKit.setRdKitWebRoot(_package.webRoot);
  // when the engine in effect changes (Crux ready, a switch at run time): the renderers empty their caches on their
  // next call; repaint what shows
  onEngineSwitch(() => {
    for (const view of grok.shell.tableViews)
      view.grid?.invalidate();
  });
  // a reaction cell's menu: Edit reaction... and Export reaction... (the Export panel), in both modes
  installReactionExportMenu();
  // in Crux mode ("Chemical engine" setting) the Crux file starts loading beside RDKit, not awaited: RDKit draws until
  // it is ready; RDKit mode never fetches it. Once it is ready (Crux then draws reactions too), a first reaction is
  // drawn off screen, so that no cell pays for the first drawing's setup
  cruxReady().then((ready) => {
    if (ready && cruxDrawsReactions())
      warmCruxReactionDrawing();
  });
  await chemCommonRdKit.initRdKitModuleLocal();
  _properties = _package.settings;
  renderer = new GridCellRendererProxy(getMoleculeRenderer(), 'Molecule');
  let storedSketcherType = grok.userSettings.getValue(DG.chem.STORAGE_NAME, DG.chem.KEY) ?? '';
  if (PREVIOUS_SKETCHER_NAMES[storedSketcherType])
    storedSketcherType = PREVIOUS_SKETCHER_NAMES[storedSketcherType];
  if (!storedSketcherType && _properties.Sketcher)
    storedSketcherType = SKETCHER_FUNCS_FRIENDLY_NAMES[_properties.Sketcher];

  const sketcherFunctions = DG.Func.find({meta: {role: DG.FUNC_TYPES.MOLECULE_SKETCHER}});
  const sketcherFunc = sketcherFunctions.find((e) => e.name === storedSketcherType || e.friendlyName === storedSketcherType);
  if (sketcherFunc)
    DG.chem.currentSketcherType = sketcherFunc.friendlyName;
  else {
    // Chem's own default (the Sketcher setting's), Crux, which Chem always registers: the API's DG.DEFAULT_SKETCHER is
    // Crux too since datagrok-api 1.27.13's next release, and an older API's (OpenChemLib) is not taken
    if (!!storedSketcherType) {
      grok.shell.warning(
        `Package with ${storedSketcherType} function is not installed. Switching to ${DEFAULT_CHEM_SKETCHER}.`);
    }

    DG.chem.currentSketcherType = DEFAULT_CHEM_SKETCHER;
  }
  // here, not in init: other packages call Chem:init too (HitTriage), and each call would add another handler
  DG.ObjectHandler.register(new MpoProfileHandler());
}

export class PackageFunctions {
  /**
   * Usage:
   * let a = await grok.functions.call('Chem:getRdKitModule');
   * let b = a.get_mol('C1=CC=CC=C1');
   * alert(b.get_pattern_fp());
   **/

  @grok.decorators.func({outputs: [{type: 'object', name: 'module'}]})
  static getRdKitModule(): RDModule {
    return rdkitModule();
  }

  /**
   * The module of the chemical engine in effect, RDKit.js's shape (`RDModule`): Crux's in Crux mode, once it has
   * loaded (this waits for it; RDKit's when it fails to load), RDKit's in RDKit mode. Crux's is the recovering module:
   * after a wasm trap the objects made from it are rebuilt, wherever they are held. Usage:
   * const module = await grok.functions.call('Chem:getChemModule');
   * const mol = module.get_mol('c1ccccc1'); ... mol.delete();
   */
  @grok.decorators.func({outputs: [{type: 'object', name: 'module'}]})
  static async getChemModule(): Promise<RDModule> {
    return engineModule();
  }

  /**
   * The synchronous twin of `getChemModule`, for callers that cannot wait (`DG.Func...prepare().callSync()`): the
   * module in effect now, so RDKit's in Crux mode until Crux has loaded (Chem's init starts that load). Before Chem's
   * init has loaded RDKit's module, a call that would give it throws ('RdKit Module is not initialized'). Ask again
   * rather than keep the result from before Crux was ready.
   */
  @grok.decorators.func({outputs: [{type: 'object', name: 'module'}]})
  static getChemModuleSync(): RDModule {
    return engineModuleSync();
  }

  /**
   * Crux's module in both chemical engines, RDKit.js's shape (`RDModule`), for what runs on Crux whatever the setting,
   * as `molzip` and the macromolecule assembler do: the Markush Enumerator's (engine/chem-engine.ts `cruxModule`). It
   * waits for Crux to load (RDKit mode loads it for this) and throws when Crux does not load. The recovering module, as
   * `getChemModule`'s. Usage:
   * const module = await grok.functions.call('Chem:getCruxModule');
   */
  @grok.decorators.func({outputs: [{type: 'object', name: 'module'}]})
  static async getCruxModule(): Promise<RDModule> {
    return cruxModule();
  }

  /**
   * Tests (other packages' too): `held` true makes Chem's Crux module count as still loading, as in the window between
   * Chem's init and Crux's load in every Crux-mode session (the engine in effect is RDKit, `getChemModuleSync` gives
   * RDKit's module, `getChemModule` waits); false ends it (also ended after two minutes). Chem's own tests use
   * tests/engine-utils.ts `whileCruxLoads`.
   */
  @grok.decorators.func({description: 'Tests: holds (true) or ends (false) the window before Chem\'s Crux module has loaded'})
  static setCruxLoadHeldForTests(held: boolean): void {
    releaseCruxHold?.();
    releaseCruxHold = null;
    if (held) {
      const release = holdCruxForTests();
      const timer = setTimeout(() => release(), CRUX_HOLD_LIMIT_MS);
      releaseCruxHold = () => {
        clearTimeout(timer);
        release();
      };
    }
  }

  @grok.decorators.func({outputs: [{type: 'object', name: 'handler'}]})
  static getMolFileHandler(molString: string): MolfileHandlerBase {
    return MolfileHandler.getInstance(molString);
  }

  @grok.decorators.init()
  static async init(): Promise<void> {
    if (!_initChemPromise)
      _initChemPromise = initChemInt();
    await _initChemPromise;
  }

  @grok.decorators.autostart()
  static async initChemAutostart(): Promise<void> { }

  @grok.decorators.func({
    'top-menu': 'Chem | Transform | Recalculate Coordinates...', 'name': 'Recalculate Coordinates',
    'description': 'Recalculates 2D coordinates for molecules in the column using CoordGen (by the Chemical Engine setting: Crux or RDKit) or Open Chem Lib',
    'meta': {'role': 'transform'},
  })
  static async recalculateCoords(@grok.decorators.param({}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {choices: ['OCL', 'CoordGen']}, initialValue: 'OCL', nullable: false}) method: string = 'OCL',
    @grok.decorators.param({options: {initialValue: 'true'}}) join: boolean = true,
  ): Promise<DG.Column | void> {
    let newMols: string[] | null = null;
    if (method === 'OCL') {
      const oclService = new OCLService();
      newMols = await oclService.recalculateCoordinates(molecules.toList());
      oclService.terminate();
    } else // "Chemical engine": in Crux mode Crux's CoordGen on the Crux workers, the RDKit pool behind it
      newMols = await coordGenCoordsByEngine(molecules.toList());

    if (!newMols)
      throw new Error('Failed to recalculate coordinates with ' + method);
    const newCol = DG.Column.fromStrings(table.columns.getUnusedName(`${molecules.name}_recalcCoords`), newMols);
    newCol.semType = 'Molecule';
    if (!join)
      return newCol;
    table.columns.add(newCol);
  }

  @grok.decorators.func({
    name: 'Scaffold Tree',
    meta: {icon: 'files/icons/scaffold-tree-icon.svg', role: 'viewer'},
    outputs: [{name: 'result', type: 'viewer'}],
  })
  static scaffoldTreeViewer(): ScaffoldTreeViewer {
    return new ScaffoldTreeViewer();
  }

  @grok.decorators.func({
    name: 'Substructure Filter',
    description: 'Substructure filter, searching by the Chemical Engine setting (Crux, or RDKit)',
    meta: {semType: 'Molecule', primaryFilter: 'true', allowMultipleFiltersForColumn: 'false', role: 'filter'},
    outputs: [{name: 'result', type: 'filter'}],
  })
  static substructureFilter(): SubstructureFilter {
    return new SubstructureFilter();
  }

  @grok.decorators.func({
    description: 'Substructure, superstructure, exact, stereo-agnostic and similarity operators for Molecule columns in the filter builder',
    meta: {role: 'filterOperators', semType: 'Molecule'},
    outputs: [{name: 'result', type: 'object'}],
  })
  static moleculeFilterOperators(): FilterOperatorSet {
    const operators: FilterOperatorSet['operators'] = MOLECULE_FILTER_OPERATORS.map(([searchType, label]) => ({
      id: searchType, label, arity: 1,
      bitset: async (col, cond) => {
        const cutoff = searchType === SubstructureSearchType.IS_SIMILAR ? Number(cond.options?.threshold ?? 0.8) : undefined;
        const result = await chemSearches.chemSubstructureSearchLibrary(col, String(cond.value ?? ''), '',
          chemSearches.FILTER_TYPES.substructure, false, true, searchType, cutoff);
        return {bits: result.buffer, length: col.length};
      },
    }));
    return {semType: DG.SEMTYPE.MOLECULE, exclusive: true, operators};
  }

  @grok.decorators.func()
  static canvasMol(
    @grok.decorators.param({type: 'int'}) x: number,
    @grok.decorators.param({type: 'int'}) y: number,
    @grok.decorators.param({type: 'int'}) w: number,
    @grok.decorators.param({type: 'int'}) h: number,
    @grok.decorators.param({type: 'object'}) canvas: HTMLCanvasElement,
    @grok.decorators.param({type: 'string'}) molString: string,
    @grok.decorators.param({type: 'string'}) scaffoldMolString: string | null = null,
    @grok.decorators.param({type: 'object', options: {optional: true}}) options: any = {normalizeDepiction: true, straightenDepiction: true},
    @grok.decorators.param({type: 'object', options: {optional: true}}) renderingOptions: any = {},
  ): void {
    chemCommonRdKit.drawMoleculeToCanvas(x, y, w, h, canvas,
      molString, scaffoldMolString == '' ? null : scaffoldMolString,
      options, null, renderingOptions);
  }

  @grok.decorators.func({outputs: [{type: 'object', name: 'canvas'}]})
  static drawMolecule(
    @grok.decorators.param({type: 'string'}) molStr: string,
    @grok.decorators.param({type: 'int', options: {optional: true}}) w?: number,
    @grok.decorators.param({type: 'int', options: {optional: true}}) h?: number,
    @grok.decorators.param({type: 'bool', options: {optional: true}}) popupMenu?: boolean,
    @grok.decorators.param({type: 'bool', options: {optional: true, initialValue: 'true',
      description: 'Keep the drawing in the renderer\'s caches. False keeps nothing, for very large one-off drawings'}})
      cache?: boolean,
  ): HTMLElement {
    return renderMolecule(molStr, {width: w, height: h, popupMenu: popupMenu, cache: cache});
  }

  @grok.decorators.func()
  static getCLogP(
    @grok.decorators.param({type: 'string', options: {semType: 'Molecule'}}) smiles: string): number {
    if (!smiles || (!hasNewLines(smiles) && smiles.length > MAX_SMILES_LENGTH))
      return NaN; // do not attempt to parse very long SMILES, will cause MOB.
    // "Chemical engine": the main thread's module (Crux's in Crux mode: RDKit 2026.03's Crippen logP; RDKit's where
    // Crux reads no molecule)
    return byEngineModule<number>('getCLogP', (module, crux) => {
      const mol = module.get_mol(smiles);
      if (!mol && crux)
        return null;
      try {
        return JSON.parse(mol!.get_descriptors()).CrippenClogP; // RDKit: a molecule it does not read throws
      } finally {
        mol?.delete();
      }
    })!;
  }

  @grok.decorators.func({
    outputs: [{name: 'result', type: 'grid_cell_renderer'}],
    meta: {chemRendererName: 'RDKit'},
  })
  static async rdKitCellRenderer(): Promise<RDKitCellRenderer> {
    return getMoleculeRenderer();
  }

  @grok.decorators.func({
    name: 'chemCellRenderer',
    meta: {'cellType': 'ChemicalReaction', 'role': 'cellRenderer'},
    outputs: [{name: 'result', type: 'grid_cell_renderer'}],
  })
  static async rdKitReactionRenderer(): Promise<RDKitReactionRenderer> {
    return new RDKitReactionRenderer();
  }

  @grok.decorators.func({description: 'Whether the Reaction panel shows: Crux draws reactions (Crux mode)'})
  static reactionPanelShown(reaction: string): boolean {
    return !!reaction && cruxDrawsReactions();
  }

  @grok.decorators.panel({
    name: 'Reaction',
    description: 'The reaction drawn large, with a full-screen view, and a route\'s steps',
    condition: 'Chem:reactionPanelShown(reaction)',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static reactionPanel(
    @grok.decorators.param({options: {semType: 'ChemicalReaction'}}) reaction: string): DG.Widget {
    return reactionPanel(reaction);
  }

  @grok.decorators.func({description: 'Whether the Checks section shows for a molecule: Crux mode, and a flag to show'})
  static moleculeChecksShown(molecule: string): boolean {
    return checksShown(molecule, DG.SEMTYPE.MOLECULE);
  }

  @grok.decorators.panel({
    name: 'moleculeChecks',
    friendlyName: 'Checks',
    description: 'What this molecule breaks downstream, in Crux mode: what Chem cannot read, what changes meaning',
    condition: 'Chem:moleculeChecksShown(molecule)',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static moleculeChecksPanel(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: DG.SemanticValue): DG.Widget {
    return checksPanel(molecule);
  }

  @grok.decorators.func({description: 'Whether the Checks section shows for a reaction: Crux mode, and a flag to show'})
  static reactionChecksShown(reaction: string): boolean {
    return checksShown(reaction, DG.SEMTYPE.CHEMICAL_REACTION);
  }

  @grok.decorators.panel({
    name: 'reactionChecks',
    friendlyName: 'Checks',
    description: 'What this reaction or template breaks downstream, in Crux mode: what Chem cannot read, what a run gets wrong',
    condition: 'Chem:reactionChecksShown(reaction)',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static reactionChecksPanel(
    @grok.decorators.param({options: {semType: 'ChemicalReaction'}}) reaction: DG.SemanticValue): DG.Widget {
    return checksPanel(reaction);
  }

  @grok.decorators.func({
    name: 'chemMixtureRenderer',
    meta: {'cellType': 'ChemicalMixture', 'role': 'cellRenderer'},
    outputs: [{name: 'result', type: 'grid_cell_renderer'}],
  })
  static async rdKitMixtureRenderer(): Promise<MixtureCellRenderer> {
    return new MixtureCellRenderer();
  }

  @grok.decorators.func({
    name: 'chemCellRenderer',
    meta: {'cellType': 'Molecule', 'role': 'cellRenderer'},
    outputs: [{name: 'result', type: 'grid_cell_renderer'}],
  })
  static async chemCellRenderer(): Promise<DG.GridCellRenderer> {
    return renderer;
  }

  @grok.decorators.func({
    name: 'Morgan Fingerprints',
    description: 'Computes Morgan (circular) fingerprints for a column of molecules.',
    meta: {vectorFunc: 'true'},
  })
  static async getMorganFingerprints(
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Molecules'}}) molColumn: DG.Column): Promise<DG.Column> {
    assure.notNull(molColumn, 'molColumn');
    try {
      const fingerprints = await chemSearches.chemGetFingerprints(molColumn, Fingerprint.Morgan, false);
      const fingerprintsBitsets: (DG.BitSet | null)[] = [];
      for (let i = 0; i < fingerprints.length; ++i) {
        const fingerprint = fingerprints[i] ?
          DG.BitSet.fromBytes(fingerprints[i]!.getRawData().buffer as ArrayBuffer, fingerprints[i]!.length) : null;
        fingerprintsBitsets.push(fingerprint);
      }
      return DG.Column.fromList('object', 'fingerprints', fingerprintsBitsets);
    } catch (e: any) {
      console.error('Chem | Catch in getMorganFingerprints: ' + e.toString());
      throw e;
    }
  }

  @grok.decorators.func({
    outputs: [{type: 'object', name: 'fingerprintBitset', options: {description: 'Fingerprints'}}],
  })
  static getMorganFingerprint(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molString: string): DG.BitSet {
    const bitArray = chemSearches.chemGetFingerprint(molString, Fingerprint.Morgan);
    return DG.BitSet.fromBytes(bitArray.getRawData().buffer as ArrayBuffer, bitArray.length);
  }

  @grok.decorators.func({
    name: 'Similarities',
    description: 'Computes Tanimoto similarity scores between a query molecule and each molecule in a column.',
  })
  static async getSimilarities(
    @grok.decorators.param({options: {caption: 'Molecules'}}) molStringsColumn: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Query molecule'}}) molString: string): Promise<DG.DataFrame> {
    try {
      const result = await chemSearches.chemGetSimilarities(molStringsColumn, molString);
      return result ? DG.DataFrame.fromColumns([result]) : DG.DataFrame.create();
    } catch (e: any) {
      console.error('Chem | Catch in getSimilarities: ' + e.toString());
      throw e;
    }
  }

  @grok.decorators.func({
    name: 'Diversities',
    description: 'Selects a diverse representative subset of molecules from a column.',
  })
  static async getDiversities(
    @grok.decorators.param({options: {caption: 'Molecules'}}) molStringsColumn: DG.Column,
    @grok.decorators.param({type: 'int', options: {caption: 'Max molecules', description: 'Maximum number of diverse molecules to return'}}) limit: number = Number.MAX_VALUE): Promise<DG.DataFrame> {
    try {
      const result = await chemSearches.chemGetDiversities(molStringsColumn, limit);
      return result ? DG.DataFrame.fromColumns([result]) : DG.DataFrame.create();
    } catch (e: any) {
      console.error('Chem | Catch in getDiversities: ' + e.toString());
      throw e;
    }
  }

  @grok.decorators.func({
    name: 'Find Similar',
    description: 'Finds the molecules most similar to a query molecule ranked by Tanimoto similarity.',
  })
  static async findSimilar(
    @grok.decorators.param({options: {caption: 'Molecules'}}) molStringsColumn: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Query molecule'}}) molString: string,
    @grok.decorators.param({type: 'int', options: {caption: 'Max hits', initialValue: '100', description: 'Maximum number of hits to return'}}) limit: number = Number.MAX_VALUE,
    @grok.decorators.param({type: 'int', options: {caption: 'Min similarity', description: 'Minimum similarity score for a molecule to be returned'}}) cutoff: number = 0.0): Promise<DG.DataFrame> {
    assure.notNull(molStringsColumn, 'molStringsColumn');
    assure.notNull(molString, 'molString');
    assure.notNull(limit, 'limit');
    assure.notNull(cutoff, 'cutoff');
    try {
      const result = await chemSearches.chemFindSimilar(molStringsColumn, molString, {limit: limit, minScore: cutoff});
      return result ? result : DG.DataFrame.create();
    } catch (e: any) {
      console.error('Chem | In findSimilar: ' + e.toString());
      throw e;
    }
  }

  @grok.decorators.func({
    name: 'Substructure Search',
    description: 'Finds molecules that contain the query substructure.',
  })
  static async searchSubstructure(
    @grok.decorators.param({options: {caption: 'Molecules'}}) molStringsColumn: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Query substructure'}}) molString: string,
    @grok.decorators.param({options: {description: 'Molblock used as a fallback query when the SMILES/SMARTS query cannot be parsed'}}) molBlockFailover: string = ''): Promise<DG.Column<any>> {
    assure.notNull(molStringsColumn, 'molStringsColumn');
    assure.notNull(molString, 'molString');
    assure.notNull(molBlockFailover, 'molBlockFailover');
    try {
      const result = await chemSearches.chemSubstructureSearchLibrary(molStringsColumn, molString, molBlockFailover);
      const resBitset = DG.BitSet.fromBytes(result.buffer.buffer as ArrayBuffer, molStringsColumn.length);
      return DG.Column.fromList('object', 'bitset', [resBitset]); // TODO: should return a bitset itself
    } catch (e: any) {
      console.error('Chem | In substructureSearch: ' + e.toString());
      throw e;
    }
  }

  /* The three functions below are table-aware twins of `getSimilarities`,
   * `getDiversities` and `searchSubstructure`, which take a bare `column`. A
   * lone column has no table to resolve against on a pipeline canvas — no
   * column picker, no semantic-type filter, and a result frame that can't be
   * lined up with the rows it came from. These take (table, column) with the
   * semantic types declared, and return something a pipeline can carry on with. */

  @grok.decorators.func({
    name: 'Filter by Substructure',
    description: 'Returns the rows whose molecules contain the query substructure.',
    outputs: [{name: 'result', type: 'dataframe'}],
    meta: {role: 'transform'},
  })
  static async filterBySubstructure(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Substructure', nullable: false}}) substructure: string): Promise<DG.DataFrame> {
    const hits = await chemSearches.chemSubstructureSearchLibrary(molecules, substructure, '');
    const mask = DG.BitSet.fromBytes(hits.buffer.buffer as ArrayBuffer, molecules.length);
    return table.clone(mask);
  }

  @grok.decorators.func({
    name: 'Similarity To',
    description: 'Adds a column of Tanimoto similarity scores between each molecule and a query molecule.',
    outputs: [{name: 'result', type: 'column'}],
    meta: {role: 'transform'},
  })
  static async similarityTo(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Query molecule', nullable: false}}) query: string): Promise<DG.Column> {
    const scores = await chemSearches.chemGetSimilarities(molecules, query);
    if (!scores)
      throw new Error('Similarity To: could not compute similarities for the given query');
    scores.name = table.columns.getUnusedName(`Similarity to query (${molecules.name})`);
    table.columns.add(scores);
    return scores;
    // Note: the fingerprint cache may add a column of its own to `table` — the
    // contract here is only that the score column ends up in it under the name
    // the returned column reports.
  }

  @grok.decorators.func({
    name: 'Diverse Subset',
    description: 'Returns the rows holding a diverse representative subset of the molecules.',
    outputs: [{name: 'result', type: 'dataframe'}],
    meta: {role: 'transform'},
  })
  static async diverseSubset(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({type: 'int', options: {caption: 'Max molecules', nullable: false, initialValue: '10', description: 'How many diverse molecules to return'}}) limit: number = 10): Promise<DG.DataFrame> {
    // `callChemDiversitySearch` returns ROW INDICES, which is what lets the
    // result keep every other column of the table (`getDiversities` returns a
    // detached one-column frame instead).
    const indexes = await PackageFunctions.callChemDiversitySearch(
      molecules, BitArrayMetricsNames.Tanimoto, Fingerprint.Morgan, limit);
    const mask = DG.BitSet.create(table.rowCount);
    for (const i of indexes) mask.set(i, true, false);
    return table.clone(mask);
  }

  @grok.decorators.fileExporter({
    description: 'As SDF...',
  })
  static async saveAsSdf(): Promise<void> {
    saveAsSdfDialog();
  }

  //#region Top menu: Search, Calculate and Analyze, with their viewers, editors and transforms

  @grok.decorators.func({
    name: 'Chem Similarity Search',
    outputs: [{name: 'result', type: 'viewer'}],
    meta: {icon: 'files/icons/chem-similarity-search-viewer.svg', role: 'viewer'},
  })
  static similaritySearchViewer(): ChemSimilarityViewer {
    return new ChemSimilarityViewer();
  }

  @grok.decorators.func({
    'name': 'Similarity Search',
    'top-menu': 'Chem | Search | Similarity Search...',
    'requiresSemType': 'Molecule',
  })
  static similaritySearchTopMenu(): void {
    (grok.shell.v as DG.TableView).addViewer('Chem Similarity Search');
  }

  @grok.decorators.func({
    name: 'Chem Diversity Search',
    outputs: [{name: 'result', type: 'viewer'}],
    meta: {icon: 'files/icons/chem-diversity-search-viewer.svg', role: 'viewer'},
  })
  static diversitySearchViewer(): ChemDiversityViewer {
    return new ChemDiversityViewer();
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Search | Diversity Search...',
    'requiresSemType': 'Molecule',
    'name': 'Diversity Search',
  })
  static diversitySearchTopMenu(): void {
    (grok.shell.v as DG.TableView).addViewer('Chem Diversity Search');
  }


  @grok.decorators.func({
    'name': 'Similarity Matrix',
    'top-menu': 'Chem | Calculate | Similarity Matrix...',
    'description': 'Computes a full pairwise Tanimoto similarity matrix for the molecules, labeled by the symbol column.',
  })
  static async similarityMatrixTopMenu(
    table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', description: 'Molecules to build the similarity matrix from'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'column', options: {caption: 'Symbols', description: 'Column whose values label the matrix rows and columns'}}) symbols: DG.Column,
    @grok.decorators.param({
      type: 'string',
      options: {
        caption: 'Fingerprint type',
        choices: ['Morgan', 'RDKit', 'Pattern', 'AtomPair', 'MACCS', 'TopologicalTorsion'],
        initialValue: 'Morgan',
      },
    }) fingerprintType: string = 'Morgan',
  ): Promise<DG.DataFrame> {
    const result = await similarityMatrix(molecules, symbols, fingerprintType as Fingerprint);
    grok.shell.addTableView(result);
    return result;
  }


  @grok.decorators.func({
    'top-menu': 'Chem | Calculate | Descriptors (RDKit)...',
    'name': 'Chemical Descriptors',
    'description': 'Calculates RDKit\'s molecular descriptors for the molecules column: by Crux with the Chemical Engine setting on Crux, by RDKit in the chem-chem container with RDKit or where Crux fails',
    'editor': 'Chem:DescriptorsEditor',
  })
  static async descriptorsDocker(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>', options: {caption: 'Descriptors'}}) selected: string[],
  ): Promise<void> {
    const prog = DG.TaskBarProgressIndicator.create('Calculating descriptors...');
    try {
      await DG.Func.find({package: 'Chem', name: 'calculateDescriptorsTransform'})[0].prepare({
        table: table,
        molecules: molecules,
        selected: selected}).call(undefined, undefined, {processed: false});
    } finally {
      prog.close();
    }
  }

  @grok.decorators.editor({
    name: 'DescriptorsEditor',
    outputs: [{name: 'result', type: 'widget'}],
  })
  static descriptorsEditor(call: DG.FuncCall): DG.Widget {
    return new DescriptorsEditor(call);
  }

  //function with tranfrom tag to be able to run within data sync projects, adds column to dataframe
  @grok.decorators.func({
    name: 'calculateDescriptorsTransform',
    meta: {role: 'transform'},
  })
  static async calculateDescriptorsTransform(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>'}) selected: string[],
  ): Promise<void> {
    const cols = await calculateDescriptors(molecules, selected);
    addDescriptorsColsToDf(table, cols);
  }

  //vector function to run in add new column dialog
  @grok.decorators.func({
    name: 'Chemical Descriptors',
    description: 'Computes molecular descriptors for a column of molecules.',
    meta: {vectorFunc: 'true'},
  })
  static async getDescriptors(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>', options: {optional: true, description: 'Descriptors to compute. all are computed when empty'}}) selected?: string[],
  ): Promise<DG.DataFrame> {
    if (!selected || selected.length === 0)
      selected = await getSelected();
    const cols = (await calculateDescriptors(molecules, selected)).filter((col) => col != null);
    return DG.DataFrame.fromColumns(cols);
  }

  @grok.decorators.func({outputs: [{name: 'descriptors', type: 'object'}]})
  static async chemDescriptorsTree(): Promise<object> {
    return await fetchWrapper(() => getDescriptorsTree());
  }

  @grok.decorators.func({
    'name': 'Map Identifiers',
    'top-menu': 'Chem | Calculate | Map Identifiers...',
    'editor': 'Chem:MapIdentifiersEditor',
  })
  static async getMapIdentifiers(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'string'}) fromSource: string,
    @grok.decorators.param({type: 'string'}) toSource: string): Promise<void> {
    const prog = DG.TaskBarProgressIndicator.create('Receiving identifiers...');
    try {
      await DG.Func.find({package: 'Chem', name: 'mapIdentifiersTransform'})[0].prepare({
        table: table,
        molecules: molecules,
        fromSource: fromSource,
        toSource: toSource,
      }).call(undefined, undefined, {processed: false});
    } finally {
      prog.close();
    }
  }

  @grok.decorators.editor({
    name: 'MapIdentifiersEditor',
    outputs: [{name: 'result', type: 'widget'}],
  })
  static mapIdentifiersEditor(call: DG.FuncCall): DG.Widget {
    return new MapIdentifiersEditor(call);
  }

  @grok.decorators.func({
    name: 'mapIdentifiersTransform',
    meta: {role: 'transform'},
  })
  static async mapIdentifiersTransform(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    fromSource: string,
    toSource: string,
  ): Promise<void> {
    await getMapIdentifiers(table, molecules, fromSource, toSource);
  }

  @grok.decorators.func()
  static async freeTextToSmiles(molfile: string): Promise<string | null> {
    return await textToSmiles(molfile);
  }

  @grok.decorators.func()
  static async chemDescriptors(table: DG.DataFrame, molecules: DG.Column, descriptors: string[]): Promise<void> {
    const descCols = await fetchWrapper(() => calculateDescriptors(molecules, descriptors));
    addDescriptorsColsToDf(table, descCols);
  }

  @grok.decorators.editor({name: 'SearchSubstructureEditor'})
  static searchSubstructureEditor(call: DG.FuncCall): void {
    if (grok.shell.tv.dataFrame.rowCount > MAX_SUBSTRUCTURE_SEARCH_ROW_COUNT) {
      grok.shell.warning(`Too many rows, maximum for substructure search is ${MAX_SUBSTRUCTURE_SEARCH_ROW_COUNT}`);
      return;
    }
    // a search leaves a hidden (~) canonical SMILES column that is detected as molecules too
    const isMolecules = (col: DG.Column) => col.semType === DG.SEMTYPE.MOLECULE && !col.name.startsWith('~');
    const molColumns = grok.shell.tv.dataFrame.columns.toList().filter(isMolecules);
    if (!molColumns.length) {
      grok.shell.warning(`Data doesn't contain molecule columns`);
      return;
    } else if (molColumns.length === 1)
      call.func.prepare({molecules: molColumns[0]}).call(true);
    else {
      const colInput = ui.input.column('Molecules', {table: grok.shell.tv.dataFrame, value: molColumns[0],
        filter: isMolecules});
      ui.dialog({title: 'Substructure search'})
        .add(colInput)
        .onOK(async () => {
          call.func.prepare({molecules: colInput.value}).call(true);
        })
        .show();
    }
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Search | Substructure Search...',
    'name': 'Substructure Search',
    'editor': 'Chem:SearchSubstructureEditor',
  })
  static SubstructureSearchTopMenu(
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column): void {
    const fg = grok.shell.tv.getFiltersGroup({createDefaultFilters: false});
    grok.shell.tv.getFiltersGroup({createDefaultFilters: false}).updateOrAdd({
      type: DG.FILTER_TYPE.SUBSTRUCTURE,
      column: molecules.name,
      columnName: molecules.name,
      molBlock: DG.WHITE_MOLBLOCK,
    });
    grok.shell.tv.grid.scrollToCell(molecules, 0);
    const filterHeader = Array.from(fg.root!.getElementsByClassName('d4-filter-header'))
      .find((el) => Array.from(el!.getElementsByTagName('label')).find((it) => it.textContent === molecules.name));
    if (filterHeader) {
      // the filter builds its sketch link once it is attached; open it as soon as it is there
      const host = filterHeader.parentElement as HTMLElement;
      const target = () => (host.getElementsByClassName('sketch-link')[0] ??
        host.getElementsByClassName('chem-canvas')[0]) as HTMLElement | undefined;
      const existing = target();
      if (existing)
        existing.click();
      else {
        const observer = new MutationObserver(() => {
          const element = target();
          if (element) {
            observer.disconnect();
            element.click();
          }
        });
        observer.observe(host, {childList: true, subtree: true});
      }
    }
  }

  @grok.decorators.func({
    'name': 'BitBIRCH Clustering',
    'top-menu': 'Chem | Calculate | BitBIRCH Clustering...',
    'description': 'O(N) incremental clustering of molecules based on binary fingerprint similarity',
  })
  static async bitbirchClusteringTopMenu(
    table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'double', options: {initialValue: '0.55', caption: 'Threshold', min: '0', max: '1'}}) threshold: number = 0.65,
    @grok.decorators.param({
      type: 'string',
      options: {
        caption: 'Fingerprint type',
        choices: ['Morgan', 'RDKit', 'Pattern', 'AtomPair', 'MACCS', 'TopologicalTorsion'],
        initialValue: 'Morgan',
      },
    }) fingerprintType: string = 'Morgan',
  ): Promise<void> {
    try {
      const {bitbirchWorker} = await import('./analysis/bit-birch/bitbirch-clustering');
      const col = await bitbirchWorker(
        molecules, threshold, fingerprintType as Fingerprint);
      col.name = table.columns.getUnusedName(col.name);
      table.columns.add(col);
    } catch (e) {
      grok.shell.error('BitBIRCH Clustering Error');
      console.error(e);
    }
  }

  @grok.decorators.func({
    'name': 'Cluster MCS',
    'top-menu': 'Chem | Calculate | Cluster MCS...',
    'description': 'Calculates most common substructures for each cluster',
  })
  static async clusterMCSTopMenu(
    table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', caption: 'Molecules', description: 'Molecules to find common substructures in'}}) molCol: DG.Column,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', caption: 'Cluster', nullable: false, description: 'Column assigning each molecule to a cluster'}}) clusterCol: DG.Column): Promise<void> {
    const c = await PackageFunctions.performClusterMCS(molCol, clusterCol);
    c.name = table.columns.getUnusedName(c.name);
    table.columns.add(c);
  }

  @grok.decorators.func({
    name: 'clusterMCS',
    friendlyName: 'Cluster MCS',
    description: 'Calculates most common substructures for each cluster',
    meta: {vectorFunc: 'true'},
    outputs: [{name: 'result', type: 'column', options: {semType: 'Molecule'}}],
  })
  static async performClusterMCS(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molCol: DG.Column,
    @grok.decorators.param({options: {type: 'string'}}) clusterCol: DG.Column): Promise<DG.Column> {
    const PG = DG.TaskBarProgressIndicator.create('Most common substructures...');
    const mcsCol = DG.Column.string('Cluster MCS', molCol.length);
    try {
      const clusteredMols = new Array(clusterCol.categories.length).fill(null).map(() => [] as string[]);
      const indexes = clusterCol.getRawData();
      const mols = molCol.toList();
      //optimization to avoid pushing to arrays
      for (let i = 0; i < indexes.length; i++)
        clusteredMols[indexes[i]].push(mols[i]);

      const mcsResult = await clusterMcsByEngine(clusteredMols, true, true);
      mcsCol.semType = DG.SEMTYPE.MOLECULE;
      mcsCol.init((i) => mcsResult[indexes[i]]);
      mcsCol.setTag('.structure-filter-type', 'Categorical');
      mcsCol.setTag('.ignore-custom-filter', 'true');
    } catch (e) {
      grok.shell.error('Cluster MCS Error');
      console.error(e);
    }
    PG.close();
    return mcsCol;
  }

  @grok.decorators.func({
    name: 'molzip',
    description: 'Joins the pieces of each molecule at their matching attachment points (RDKit\'s molzip, by Crux in both chemical engines): SMILES such as C[*:1].N[*:1] or MOL blocks of several fragments. Returns the joined molecules\' canonical SMILES (an empty string for a molecule that is not joined)',
    outputs: [{name: 'result', type: 'list<string>'}],
  })
  static async molzip(
    @grok.decorators.param({type: 'list<string>', options: {description: 'Molecules that each hold their pieces'}}) molecules: string[],
    @grok.decorators.param({type: 'object', options: {optional: true, description: 'RDKit\'s MolzipParams by name (Label, AtomSymbols, AtomProperty, EnforceValenceRules)'}}) params?: MolzipParams): Promise<string[]> {
    return molzipOnCrux(molecules, params ?? {});
  }

  /**
   * Bio's macromolecule assembler (chem-meta's IMacromoleculeAssembler): sequences parsed by Datagrok assembled from a
   * monomer library's templates into V3000 MOL blocks, with monomer maps per row, by Crux in both chemical engines
   * (engine/biopolymer.ts); and molecules back to HELM with the same library (Bio's Molecules to HELM). Usage:
   * const assembler = await grok.functions.call('Chem:getMacromoleculeAssembler');
   * await assembler.setLibrary(key, json);
   * const {molblocks, layouts, errors} = await assembler.assemble(batch, key, {layout: 'linear'});
   * const {helms, errors: helmErrors} = await assembler.toHelm(molecules, key);
   */
  @grok.decorators.func({outputs: [{type: 'object', name: 'result'}]})
  static async getMacromoleculeAssembler(): Promise<IMacromoleculeAssembler> {
    return cruxMacromoleculeAssembler();
  }

  @grok.decorators.func({
    name: 'chemicalEngine',
    description: 'The Chemical Engine setting in effect for this user: RDKit or Crux',
    outputs: [{name: 'result', type: 'string'}],
  })
  static chemicalEngine(): string {
    return requestedEngine();
  }

  @grok.decorators.editor({outputs: [{name: 'result', type: 'widget'}]})
  static ChemSpaceEditor(
    @grok.decorators.param({type: 'funccall'}) call: DG.FuncCall): DG.Widget {
    const dataFrame = grok.shell.tv?.dataFrame;
    if (!dataFrame || !dataFrame.columns.bySemTypeAll(DG.SEMTYPE.MOLECULE).length)
      return new MessageFuncCallEditor(`Chemical Space requires an open table with a Molecule column`);
    const funcEditor = new DimReductionBaseEditor({semtype: DG.SEMTYPE.MOLECULE});
    const clusterMCS = ui.input.bool('Cluster MCS', {value: false, tooltipText: 'Perform MCS on clustered data'});
    return new FuncCallParamsEditor(call, {
      inner: funcEditor,
      extraInputs: [{name: 'clusterMCS', input: clusterMCS}],
      stableInputs: [funcEditor.tableInput, funcEditor.methodInput,
        funcEditor.plotEmbeddingsInput, funcEditor.clusterEmbeddingsInput],
      map: (p) => ({
        table: p.table,
        molecules: p.col,
        methodName: p.methodName,
        similarityMetric: p.similarityMetric,
        plotEmbeddings: p.plotEmbeddings,
        options: p.options,
        preprocessingFunction: p.preprocessingFunction,
        clusterEmbeddings: p.clusterEmbeddings,
      }),
      isValid: (p) => !!p.table && !!p.col,
      inputFor: {table: funcEditor.tableInput},
    });
  }

  @grok.decorators.func({
    name: 'Fingerprints',
    meta: {supportedSemTypes: 'Molecule', supportedDistanceFunctions: 'Tanimoto,Asymmetric,Cosine,Sokal', role: 'dim-red-preprocessing-function'},
    outputs: [{type: 'object', name: 'result'}],
  })
  static async getFingerprints(
    @grok.decorators.param({options: {semType: 'Molecule'}}) col: DG.Column,
    @grok.decorators.param({options: {optional: true}}) _metric: string | undefined = undefined,
    @grok.decorators.param({
      type: 'string', options: {
        caption: 'Fingerprint type', optional: true,
        choices: ['Morgan', 'RDKit', 'Pattern', 'AtomPair', 'MACCS', 'TopologicalTorsion'], initialValue: 'Morgan',
      },
    }) fingerprintType: Fingerprint = Fingerprint.Morgan,
    // the fingerprint options (utils/fingerprint-options.ts): optional, the default fingerprints when left out
    @grok.decorators.param({type: 'int', options: {caption: 'Radius', optional: true, initialValue: '2', min: '0',
      max: '10', description: 'Morgan only. The radius (2 for ECFP4, 3 for ECFP6)'}}) radius?: number,
    @grok.decorators.param({type: 'int', options: {caption: 'Size', optional: true, initialValue: '2048', min: '1',
      description: 'The number of bits (every type but MACCS, which has 167 keys)'}}) size?: number,
    @grok.decorators.param({options: {caption: 'Chirality', optional: true, initialValue: 'false',
      description: 'Stereocentres count (Morgan, AtomPair, TopologicalTorsion). Computed by Crux in both chemical engines as RDKit 2026.03 does (Chem\'s RDKit.js gives L- and D-alanine the same Morgan bits)'}}) useChirality?: boolean,
    @grok.decorators.param({options: {caption: 'Features (FCFP)', optional: true, initialValue: 'false',
      description: 'Morgan only. Feature invariants (FCFP) instead of atom invariants (ECFP). Computed by Crux in both chemical engines bit for bit as RDKit (Chem\'s RDKit.js has no FCFP)'}}) useFeatures?: boolean,
  ) {
    //TODO: get rid of fallback
    let fingerprintTypeStr = fingerprintType as string;
    if ((fingerprintTypeStr.startsWith('\'') || fingerprintTypeStr.startsWith('"')) &&
      (fingerprintTypeStr.endsWith('\'') || fingerprintTypeStr.endsWith('"')))
      fingerprintTypeStr = fingerprintTypeStr.slice(1, -1);

    const fpColumn = await chemSearches.chemGetFingerprints(col, fingerprintTypeStr as Fingerprint, false,
      {radius, size, useChirality, useFeatures});
    malformedDataWarning(fpColumn, col);
    return {entries: fpColumn, options: {}};
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Chemical Space...',
    'requiresTableView': true,
    'name': 'Chem Space',
    'description': 'Maps the dataset to 2D plot based on similarity',
    'editor': 'Chem:ChemSpaceEditor',
    'outputs': [{type: 'viewer', name: 'result'}],
  })
  static async chemSpaceTopMenu(
    @grok.decorators.param({type: 'dataframe'}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'string', options: {choices: ['UMAP', 't-SNE']}}) methodName: DimReductionMethods,
    @grok.decorators.param({type: 'string', options: {choices: ['Tanimoto', 'Asymmetric', 'Cosine', 'Sokal']}}) similarityMetric: BitArrayMetrics = BitArrayMetricsNames.Tanimoto,
    @grok.decorators.param({type: 'bool', options: {initialValue: 'true'}}) plotEmbeddings: boolean,
    @grok.decorators.param({type: 'object', options: {optional: true}}) options?: (IUMAPOptions | ITSNEOptions) & Options,
    @grok.decorators.param({type: 'func', options: {optional: true}}) preprocessingFunction?: DG.Func,
    @grok.decorators.param({type: 'bool', options: {optional: true}}) clusterEmbeddings?: boolean,
    @grok.decorators.param({type: 'bool', options: {optional: true}}) clusterMCS?: boolean): Promise<DG.Viewer | undefined> {
    //workaround for functions which add viewers to tableView (can be run only on active table view)
    checkCurrentView(table);
    // after this check we are sure that tableView is active
    let tv = grok.shell.tv;
    if (molecules.semType !== DG.SEMTYPE.MOLECULE) {
      grok.shell.error(`Column ${molecules.name} is not of Molecule semantic type`);
      return;
    }
    const clusterColName = table.columns.getUnusedName('Cluster (DBSCAN)');
    const embedColsNames: string[] = getEmbeddingColsNames(table);
    const funcCall = await DG.Func.find({name: 'chemSpaceTransform'})[0].prepare({
      table: table,
      molecules: molecules,
      methodName: methodName,
      similarityMetric: similarityMetric,
      plotEmbeddings: false,
      options: JSON.stringify(options),
      preprocessingFunction: preprocessingFunction,
      clusterEmbeddings: clusterEmbeddings,
      embedColsNames: embedColsNames,
      clusterColName: clusterColName,
    }).call(undefined, undefined, {processed: false});
    let res: DG.ScatterPlotViewer = funcCall.getOutputParamValue();

    if (plotEmbeddings) {
      checkCurrentView(table);
      tv = grok.shell.tv;
      res = tv.scatterPlot({x: embedColsNames[0], y: embedColsNames[1], title: 'Chemical space',
        markerType: DG.MARKER_TYPE.CIRCLE});
      const description = `Molecules column: ${molecules.name}, method: ${methodName}, ${options ? `options: ${JSON.stringify(options)},` : ``} similarity: ${similarityMetric}`;
      res.setOptions({description: description, descriptionVisibilityMode: 'Never'});
      //temporary fix (to save backward compatibility) since labels option type has been changed from string to array in 1.23 platform version
      if (table.rowCount < 20000 && Object.keys(res.props).includes('labelColumnNames')) { //@ts-ignore
        if (res.props['labelColumnNames'].constructor.name == 'Array')
          res.setOptions({labelColumnNames: [molecules.name]});
      }
      if (clusterEmbeddings) {
        res.props.colorColumnName = clusterColName;
        if (clusterMCS) {
          const clusterCol = table.col(clusterColName)!;
          const mcsCol = await PackageFunctions.performClusterMCS(molecules, clusterCol);
          mcsCol.name = table.columns.getUnusedName(mcsCol.name);
          table.columns.add(mcsCol);
        }
      }
    }
    return res;
  }

  @grok.decorators.func({
    outputs: [{type: 'viewer', name: 'result'}],
    meta: {role: 'transform'},
  })
  static async chemSpaceTransform(
    table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'string'}) methodName: DimReductionMethods,
    @grok.decorators.param({type: 'string'}) similarityMetric: BitArrayMetrics = BitArrayMetricsNames.Tanimoto,
    @grok.decorators.param({options: {initialValue: 'true'}}) plotEmbeddings: boolean,
    @grok.decorators.param({options: {optional: true}}) options?: string,
    @grok.decorators.param({options: {optional: true}}) clusterEmbeddings?: boolean,
    @grok.decorators.param({options: {optional: true}}) embedColsNames?: string[],
    @grok.decorators.param({options: {optional: true}}) clusterColName?: string,
  ): Promise<DG.Viewer | undefined> {
    const res = await runChemSpace(table, molecules, methodName, similarityMetric, plotEmbeddings, JSON.parse(options ?? '{}'),
      undefined, clusterEmbeddings, undefined, embedColsNames, clusterColName);
    //setting specific tags on columns added by dimentinality reduction - issue https://github.com/datagrok-ai/public/issues/3708 (client request)
    if (embedColsNames) {
      for (const colName of embedColsNames)
        table.col(colName)?.setTag(CHEM_SPACE_EMBEDDING_COL, 'true');
    }
    if (clusterColName)
      table.col(clusterColName)?.setTag(CHEM_SPACE_CLUSTER_COL, 'true');
    return res;
  }

  /** The pipeline-friendly Chemical Space: `chemSpaceTopMenu` / `chemSpaceTransform`
   *  return a `viewer` and take `object options`, so a pipeline can neither wire
   *  their inputs nor consume their result. This one takes typed, enumerated
   *  parameters, never plots, and hands back the columns it added. */
  @grok.decorators.func({
    name: 'Chemical Space',
    description: 'Reduces molecules to a 2D embedding (UMAP or t-SNE) and adds the coordinate — and, optionally, cluster and cluster-MCS — columns to the table.',
    outputs: [
      {name: 'x', type: 'column', options: {caption: 'X'}},
      {name: 'y', type: 'column', options: {caption: 'Y'}},
      {name: 'clusters', type: 'column', options: {caption: 'Cluster'}},
      {name: 'clusterMcs', type: 'column', options: {caption: 'Cluster MCS', semType: 'Molecule'}},
    ],
    meta: {role: 'transform'},
  })
  static async chemSpaceColumns(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({type: 'string', options: {caption: 'Method', nullable: false, initialValue: 'UMAP', choices: ['UMAP', 't-SNE']}}) methodName: DimReductionMethods = 'UMAP' as DimReductionMethods,
    @grok.decorators.param({type: 'string', options: {caption: 'Metric', nullable: false, initialValue: 'Tanimoto', choices: ['Tanimoto', 'Asymmetric', 'Cosine', 'Sokal']}}) similarityMetric: BitArrayMetrics = BitArrayMetricsNames.Tanimoto,
    @grok.decorators.param({options: {caption: 'Cluster', description: 'Also assign each molecule to a cluster'}}) clusterEmbeddings: boolean = false,
    @grok.decorators.param({options: {caption: 'Cluster MCS', description: 'Add the most common substructure of each cluster — requires Cluster'}}) clusterMCS: boolean = false,
  // The return type stays unannotated on purpose: the four outputs are declared
  // above, and a literal return type crashes the installed func generator.
  ) {
    const xName = table.columns.getUnusedName(`${methodName}_X`);
    const yName = table.columns.getUnusedName(`${methodName}_Y`);
    const clusterColName = clusterEmbeddings ? table.columns.getUnusedName('Cluster (chemical space)') : undefined;

    await runChemSpace(table, molecules, methodName, similarityMetric, false, {useWebGPU: true}, undefined,
      clusterEmbeddings, undefined, [xName, yName], clusterColName);

    const x = table.col(xName);
    const y = table.col(yName);
    for (const c of [x, y])
      c?.setTag(CHEM_SPACE_EMBEDDING_COL, 'true');
    const clusters = clusterColName ? table.col(clusterColName) : null;
    clusters?.setTag(CHEM_SPACE_CLUSTER_COL, 'true');

    let clusterMcs: DG.Column | null = null;
    if (clusterMCS && clusters) {
      clusterMcs = await PackageFunctions.performClusterMCS(molecules, clusters);
      clusterMcs.name = table.columns.getUnusedName(clusterMcs.name);
      table.columns.add(clusterMcs);
    } else if (clusterMCS)
      grok.shell.warning('Chemical Space: "Cluster MCS" needs "Cluster" turned on — skipped.');

    return {x, y, clusters, clusterMcs};
  }

  @grok.decorators.func({
    name: 'Chem Space Embeddings',
    outputs: [{type: 'object', name: 'result'}],
  })
  static async getChemSpaceEmbeddings(
    @grok.decorators.param({type: 'string'}) col: DG.Column,
    @grok.decorators.param({type: 'string'}) methodName: DimReductionMethods,
    @grok.decorators.param({type: 'string'}) similarityMetric: BitArrayMetrics = BitArrayMetricsNames.Tanimoto,
    xAxis: string,
    yAxis: string,
    @grok.decorators.param({type: 'object', options: {optional: true}}) options?: any): Promise<ISequenceSpaceResult> {
    //need to create dataframe to add fingerprints column
    if (!col.dataFrame) {
      const dfForFp = DG.DataFrame.create(col.length);
      dfForFp.columns.add(col);
    }
    const chemSpaceParams = {
      seqCol: col,
      methodName: methodName,
      similarityMetric: similarityMetric as BitArrayMetrics,
      embedAxesNames: [xAxis, yAxis],
      options: options,
    };
    const chemSpaceRes = await chemSpace(chemSpaceParams);
    return chemSpaceRes;
  }

  @grok.decorators.func({
    name: 'Chem Similarities Matrix',
    outputs: [{name: 'result', type: 'object'}],
  })
  static async getChemSimilaritiesMatrix(
    @grok.decorators.param({type: 'int'}) dim: number,
      col: DG.Column,
      df: DG.DataFrame,
      colName: string,
    @grok.decorators.param({type: 'object'}) simArr: DG.Column[]): Promise<(DG.Column | null)[]> {
    //need to create dataframe to add fingerprints column
    if (!col.dataFrame) {
      const dfForFp = DG.DataFrame.create(col.length);
      dfForFp.columns.add(col);
    }
    return await getSimilaritiesMarix(dim, col, df, colName, simArr);
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Elemental Analysis...',
    'name': 'Elemental Analysis',
  })
  static async elementalAnalysis(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {description: 'Add a standalone radar viewer', initialValue: 'false'}}) radarViewer: boolean,
    @grok.decorators.param({options: {description: 'Show radar in grid cells', initialValue: 'false'}}) radarGrid: boolean): Promise<void> {
    if (molecules.semType !== DG.SEMTYPE.MOLECULE) {
      grok.shell.info(`The column ${molecules.name} doesn't contain molecules`);
      return;
    }
    //workaround for functions which add viewers to tableView (can be run only on active table view)
    checkCurrentView(table);
    let view = grok.shell.tv;
    const funcCall = await DG.Func.find({name: 'runElementalAnalysis'})[0].prepare({
      table: table,
      molecules: molecules,
    }).call(undefined, undefined, {processed: false});
    const columnNames: string[] = funcCall.getOutputParamValue();

    checkCurrentView(table);
    view = grok.shell.tv;
    if (radarViewer) {
      let packageExists = checkPackage('Charts', 'radarViewerDemo');
      if (!packageExists) //for compatibility with previous versions of Charts
        packageExists = checkPackage('Charts', '_radarViewerDemo');
      if (packageExists) {
        const radarViewer = DG.Viewer.fromType('Radar', table, {
          valuesColumnNames: columnNames,
        });
        view.addViewer(radarViewer);
      } else
        grok.shell.warning('Charts package is not installed');
    }
    if (radarGrid) {
      const packageExists = checkPackage('PowerGrid', 'radarCellRenderer');
      if (packageExists) {
        const gc = view.grid.columns.add({gridColumnName: `elements (${molecules.name})`, cellType: 'radar'});
        gc.settings = {columnNames: columnNames};
        gc.width = 300;
      } else
        grok.shell.warning('PowerGrid package is not installed');
    }
  }

  @grok.decorators.func({
    name: 'Elemental Analysis',
    description: 'Counts atoms of each chemical element in the molecules and adds them as columns.',
    outputs: [{name: 'res', type: 'list'}],
    meta: {role: 'transform'},
  })
  static async runElementalAnalysis(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column): Promise<string[]> {
    // "Chemical engine": in Crux mode the Crux workers count the atoms (the main thread's RDKit loop froze the page on a
    // large column), getAtomsColumn the molecules they leave
    const [elements, invalid]: [Map<string, Int32Array>, number[]] = await atomsColumnByEngine(molecules, getAtomsColumn);
    const columnNames: string[] = [];
    if (invalid.filter((el) => el !== null).length > 0) {
      console.log(`Invalid rows ${invalid.map((i) => i.toString()).join(', ')}`);
      grok.shell.warning('Dataset contains malformed data!');
    }
    const extendedElementsTable = ['R'].concat(elementsTable).concat(['Molecule Charge']);
    for (const elName of extendedElementsTable) {
      const value = elements.get(elName);
      if (value) {
        const column = DG.Column.fromInt32Array(elName, value);
        column.name = table.columns.getUnusedName(column.name);
        invalid.map((i) => {
          column.set(i, null);
        });
        table.columns.add(column);
        columnNames.push(column.name);
      }
    }
    return columnNames;
  }

  @grok.decorators.func({
    'name': 'R-Groups Analysis',
    'top-menu': 'Chem | Analyze | R-Groups Analysis...',
    'requiresSemType': 'Molecule',
  })
  static rGroupsAnalysisMenu(): void {
    const col = grok.shell.t.columns.bySemType(DG.SEMTYPE.MOLECULE);
    if (col === null) {
      grok.shell.error('Current table does not contain molecules');
      return;
    }
    rGroupAnalysis(col);
  }


  @grok.decorators.func({
    name: 'R-Group Decomposition',
    description: 'Decomposes molecules into a common core and R-groups at the specified attachment points.',
    outputs: [{name: 'result', type: 'object'}],
    meta: {role: 'transform'},
  })
  static async rGroupDecomposition(
    df: DG.DataFrame,
    molColName: string,
    @grok.decorators.param({options: {description: 'Core scaffold (SMILES/SMARTS) with R-group attachment points'}}) core: string,
    @grok.decorators.param({options: {description: 'Prefix for the generated R-group column names'}}) rGroupName: string,
    rGroupMatchingStrategy: string,
    @grok.decorators.param({options: {optional: true, initialValue: 'false', description: 'Match R-groups only at the marked attachment points'}}) onlyMatchAtRGroups: boolean): Promise<RGroupDecompRes | undefined> {
    const params: RGroupParams = {
      molColName: molColName,
      core: core,
      rGroupName: rGroupName,
      rGroupMatchingStrategy: rGroupMatchingStrategy,
      onlyMatchAtRGroups: onlyMatchAtRGroups,
    };
    const col = df.col(molColName);
    if (col === null)
      throw new Error(`Current table does not contain ${params.molColName} column`); //exception
    return await rGroupDecomp(col, params);
  }

  @grok.decorators.editor({outputs: [{name: 'result', type: 'widget'}]})
  static ActivityCliffsEditor(
    call: DG.FuncCall): DG.Widget {
    const dataFrame = grok.shell.tv?.dataFrame;
    if (!dataFrame || !dataFrame.columns.bySemTypeAll(DG.SEMTYPE.MOLECULE).length)
      return new MessageFuncCallEditor(`Activity Cliffs requires an open table with a Molecule column`);
    const funcEditor = new ActivityCliffsFunctionEditor({semtype: DG.SEMTYPE.MOLECULE});
    return new FuncCallParamsEditor(call, {
      inner: funcEditor,
      stableInputs: [funcEditor.tableInput, funcEditor.methodInput, funcEditor.similarityInput,
        funcEditor.plotEmbeddingsInput, funcEditor.clusterEmbeddingsInput],
      map: (p) => ({
        table: p.table,
        molecules: p.col,
        activities: p.activities,
        similarity: p.similarityThreshold,
        methodName: p.methodName,
        similarityMetric: p.similarityMetric,
        preprocessingFunction: p.preprocessingFunction,
        options: p.options,
      }),
      isValid: (p) => !!p.table && !!p.col && !!p.activities,
      inputFor: {table: funcEditor.tableInput, molecules: funcEditor.colInput, activities: funcEditor.activitiesInput},
    });
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Activity Cliffs...',
    'requiresTableView': true,
    'name': 'Activity Cliffs',
    'description': 'Detects pairs of molecules with similar structure and significant difference in any given property',
    'editor': 'Chem:ActivityCliffsEditor',
  })
  static async activityCliffs(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'column', options: {type: 'numerical'}}) activities: DG.Column,
    @grok.decorators.param({options: {description: 'Similarity cutoff', initialValue: '80'}}) similarity: number,
    @grok.decorators.param({type: 'string', options: {choices: ['UMAP', 't-SNE']}}) methodName: DimReductionMethods,
    @grok.decorators.param({type: 'string', options: {choices: ['Tanimoto', 'Asymmetric', 'Cosine', 'Sokal']}}) similarityMetric: BitArrayMetrics,
    @grok.decorators.param({type: 'func', options: {optional: true}}) preprocessingFunction: DG.Func,
    @grok.decorators.param({type: 'object', options: {optional: true}}) options?: (IUMAPOptions | ITSNEOptions) & Options,
    @grok.decorators.param({options: {optional: true}}) isDemo?: boolean,
    @grok.decorators.param({options: {optional: true}}) isTest?: boolean): Promise<void> {
    if (molecules.semType !== DG.SEMTYPE.MOLECULE) {
      grok.shell.error(`Column ${molecules.name} is not of Molecule semantic type`);
      return;
    }
    if (activities.type !== DG.TYPE.INT && activities.type !== DG.TYPE.BIG_INT && activities.type !== DG.TYPE.FLOAT) {
      grok.shell.error(`Column ${activities.name} is not numeric`);
      return;
    }
    //workaround for functions which add viewers to tableView (can be run only on active table view)
    checkCurrentView(table);

    const allowedRowCount = 10000;
    const fastRowCount = methodName === DimReductionMethods.UMAP ? 5000 : 2000;
    if (table.rowCount > allowedRowCount) {
      grok.shell.warning(`Too many rows, maximum for activity cliffs is ${allowedRowCount}`);
      return;
    }

    const runActCliffs = async (): Promise<void> => {
      const axesNames = getEmbeddingColsNames(table);
      for (const name of axesNames)
        table.columns.addNewFloat(name);
      await DG.Func.find({name: 'activityCliffsTransform'})[0].prepare({
        table: table,
        molecules: molecules,
        activities: activities,
        similarity: similarity,
        methodName: methodName,
        similarityMetric: similarityMetric,
        options: JSON.stringify(options),
        isDemo: isDemo,
        axesNames: axesNames,
      }).call(undefined, undefined, {processed: false});

      checkCurrentView(table);
      const view = grok.shell.tv;

      const description = `Molecules: ${molecules.name}, activities: ${activities.name}, method: ${methodName}, ${options ? `options: ${JSON.stringify(options)},` : ``} similarity: ${similarityMetric}, similarity cutoff: ${similarity}`;
      view.addViewer(DG.VIEWER.SCATTER_PLOT, {
        xColumnName: axesNames[0],
        yColumnName: axesNames[1],
        color: activities.name,
        showXSelector: false,
        showYSelector: false,
        showSizeSelector: false,
        showColorSelector: false,
        markerMinSize: 5,
        markerMaxSize: 25,
        title: 'Activity cliffs',
        initializationFunction: 'activityCliffsInitFunction',
        description: description,
        descriptionVisibilityMode: 'Never',
      }) as DG.ScatterPlotViewer;
    };

    if (table.rowCount > fastRowCount && !isTest) {
      ui.dialog().add(ui.divText(`Activity cliffs analysis might take several minutes.
      Do you want to continue?`))
        .onOK(async () => {
          const progressBar = DG.TaskBarProgressIndicator.create(`Activity cliffs running...`);
          await runActCliffs();
          progressBar.close();
        })
        .show();
    } else
      await runActCliffs();
  }

  @grok.decorators.func({
    name: 'activityCliffsInitFunction',
  })
  static async activityCliffsInitFunction(
    @grok.decorators.param({type: 'viewer'}) sp: DG.ScatterPlotViewer): Promise<void> {
    const tag = sp.dataFrame.getTag('activityCliffsParams');
    if (!tag) {
      grok.shell.error(`Activity cliffs parameters not found in table tags`);
      return;
    }
    const actCliffsParams: ActivityCliffsParams = JSON.parse(tag);
    const molCol = sp.dataFrame.col(actCliffsParams.molColName)!;
    const actCol = sp.dataFrame.col(actCliffsParams.activityColName)!;
    const encodedColWithOptions = await PackageFunctions.getFingerprints(molCol);

    const axesNames = [sp.getOptions().look['xColumnName'], sp.getOptions().look['yColumnName']];

    await runActivityCliffs(sp, sp.dataFrame, molCol, encodedColWithOptions, actCol, axesNames,
      actCliffsParams.similarity, actCliffsParams.similarityMetric, actCliffsParams.options, DG.SEMTYPE.MOLECULE,
      {'units': molCol.meta.units!}, createTooltipElement, createPropPanelElement, undefined, undefined, actCliffsParams.isDemo);
    //temporary fix (to save backward compatibility) since labels option type has been changed from string to array in 1.23 platform version
    if (Object.keys(sp.props).includes('labelColumnNames')) { //@ts-ignore
      if (sp.props['labelColumnNames'].constructor.name == 'Array')
        sp.setOptions({labelColumnNames: [molCol.name]});
    }
    sp.render(sp.getInfo()['canvas'].getContext('2d'));
  }

  @grok.decorators.func({
    meta: {role: 'transform'},
  })
  static async activityCliffsTransform(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'column', options: {type: 'numerical'}}) activities: DG.Column,
    @grok.decorators.param({options: {description: 'Similarity cutoff', initialValue: '80'}}) similarity: number,
    @grok.decorators.param({type: 'string', options: {choices: ['UMAP', 't-SNE']}}) methodName: DimReductionMethods,
    @grok.decorators.param({type: 'string', options: {choices: ['Tanimoto', 'Asymmetric', 'Cosine', 'Sokal']}}) similarityMetric: BitArrayMetrics,
    @grok.decorators.param({options: {optional: true}}) options?: string,
    @grok.decorators.param({options: {optional: true}}) isDemo?: boolean,
    @grok.decorators.param({options: {optional: true}}) axesNames?: string[]): Promise<void> {
    const preprocessingFunction = DG.Func.find({name: 'getFingerprints', package: 'Chem'})[0];
    if (!axesNames)
      axesNames = getEmbeddingColsNames(table);
    await getActivityCliffsEmbeddings(table, molecules, axesNames, similarity,
      similarityMetric, methodName, JSON.parse(options ?? '{}'), preprocessingFunction);
    const tagContent: ActivityCliffsParams = {
      molColName: molecules.name,
      activityColName: activities.name,
      similarityMetric: similarityMetric,
      similarity: similarity,
      options: options ?? {},
      isDemo: isDemo,
    };
    table.setTag('activityCliffsParams', JSON.stringify(tagContent));
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Calculate | To InchI...',
    'name': 'To InchI',
    'meta': {'role': 'transform'},
  })
  static async addInchisTopMenu(
    table: DG.DataFrame,
    @grok.decorators.param({name: 'molecules', options: {semType: 'Molecule'}}) col: DG.Column): Promise<void> {
    const inchiCol = await getInchisImpl(col);
    inchiCol.name = table.columns.getUnusedName(inchiCol.name);
    table.columns.add(inchiCol);
  }

  @grok.decorators.func({
    name: 'InChI',
    description: 'Computes the InChI identifier for each molecule.',
    meta: {vectorFunc: 'true'},
  })
  static async getInchis(
    @grok.decorators.param({type: 'column<string>', options: {semType: 'Molecule'}}) molecules: DG.Column): Promise<DG.Column> {
    return getInchisImpl(molecules);
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Calculate | To InchI Keys...',
    'name': 'To InchI Keys',
    'meta': {'role': 'transform'},
  })
  static async addInchisKeysTopMenu(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({name: 'molecules', options: {semType: 'Molecule'}}) col: DG.Column): Promise<void> {
    const inchiKeyCol = await getInchiKeysImpl(col);
    inchiKeyCol.name = table.columns.getUnusedName(inchiKeyCol.name);
    table.columns.add(inchiKeyCol);
  }

  @grok.decorators.func({
    name: 'InChI Keys',
    description: 'Computes the hashed InChI key for each molecule.',
    meta: {vectorFunc: 'true'},
  })
  static async getInchiKeys(
    @grok.decorators.param({type: 'column<string>', options: {semType: 'Molecule'}}) molecules: DG.Column): Promise<DG.Column> {
    return getInchiKeysImpl(molecules);
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Structural Alerts...',
    'name': 'Structural Alerts',
    'description': 'Highlights the fragments that could lead to potential chemical hazards',
    'meta': {'role': 'hitTriageFunction'},
  })
  static async structuralAlertsTopMenu(
    @grok.decorators.param({options: {description: 'Input data table', caption: 'Table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {caption: 'Molecules', semType: 'Molecule', type: 'categorical'}}) molecules: DG.Column,
    @grok.decorators.param({options: {caption: 'PAINS', initialValue: 'true', description: '"Pan Assay Interference Compounds filters"'}}) pains: boolean,
    @grok.decorators.param({options: {caption: 'BMS', initialValue: 'false', description: '"Bristol-Myers Squibb HTS Deck filters"'}}) bms: boolean,
    @grok.decorators.param({options: {caption: 'SureChEMBL', initialValue: 'false', description: '"MedChem unfriendly compounds from SureChEMBL"'}}) sureChembl: boolean,
    @grok.decorators.param({options: {caption: 'MLSMR', initialValue: 'false', description: '"NIH MLSMR Excluded Functionality filters"'}}) mlsmr: boolean,
    @grok.decorators.param({options: {caption: 'Dundee', initialValue: 'false', description: '"University of Dundee NTD Screening Library filters"'}}) dundee: boolean,
    @grok.decorators.param({options: {caption: 'Inpharmatica', initialValue: 'false', description: '"Inpharmatica filters"'}}) inpharmatica: boolean,
    @grok.decorators.param({options: {caption: 'LINT', initialValue: 'false', description: '"Pfizer LINT filters"'}}) lint: boolean,
    @grok.decorators.param({options: {caption: 'Glaxo', initialValue: 'false', description: '"Glaxo Wellcome Hard filters"'}}) glaxo: boolean): Promise<DG.DataFrame | void> {
    if (molecules.semType !== DG.SEMTYPE.MOLECULE) {
      grok.shell.error(`Column ${molecules.name} is not of Molecule semantic type`);
      return;
    }

    await DG.Func.find({name: 'runStructuralAlerts'})[0].prepare({
      table: table,
      molecules: molecules,
      pains: pains,
      bms: bms,
      sureChembl: sureChembl,
      mlsmr: mlsmr,
      dundee: dundee,
      inpharmatica: inpharmatica,
      lint: lint,
      glaxo: glaxo,
    }).call(undefined, undefined, {processed: false});

    return table;
  }

  @grok.decorators.func({
    name: 'runStructuralAlerts',
    outputs: [{name: 'result', type: 'dataframe'}],
    meta: {role: 'transform'},
  })
  static async runStructuralAlerts(
    @grok.decorators.param({options: {caption: 'Table', description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {caption: 'Molecules', type: 'categorical', semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {caption: 'PAINS', initialValue: 'true', description: '"Pan Assay Interference Compounds filters"'}}) pains: boolean,
    @grok.decorators.param({options: {caption: 'BMS', initialValue: 'false', description: '"Bristol-Myers Squibb HTS Deck filters"'}}) bms: boolean,
    @grok.decorators.param({options: {caption: 'SureChEMBL', initialValue: 'false', description: '"MedChem unfriendly compounds from SureChEMBL"'}}) sureChembl: boolean,
    @grok.decorators.param({options: {caption: 'MLSMR', initialValue: 'false', description: '"NIH MLSMR Excluded Functionality filters"'}}) mlsmr: boolean,
    @grok.decorators.param({options: {caption: 'Dundee', initialValue: 'false', description: '"University of Dundee NTD Screening Library filters"'}}) dundee: boolean,
    @grok.decorators.param({options: {caption: 'Inpharmatica', initialValue: 'false', description: '"Inpharmatica filters"'}}) inpharmatica: boolean,
    @grok.decorators.param({options: {caption: 'LINT', initialValue: 'false', description: '"Pfizer LINT filters"'}}) lint: boolean,
    @grok.decorators.param({options: {caption: 'Glaxo', initialValue: 'false', description: '"Glaxo Wellcome Hard filters"'}}) glaxo: boolean): Promise<void> {
    if (table.rowCount > 5000)
      grok.shell.info('Structural Alerts detection will take a while to run');

    const ruleSet: RuleSet = {
      'PAINS': pains, 'BMS': bms, 'SureChEMBL': sureChembl, 'MLSMR': mlsmr,
      'Dundee': dundee, 'Inpharmatica': inpharmatica, 'LINT': lint, 'Glaxo': glaxo,
    };
    const resultDf = await getStructuralAlertsByRules(molecules, ruleSet);

    if (resultDf) {
      for (const resultCol of resultDf.columns) {
        resultCol.name = table.columns.getUnusedName(`${resultCol.name} (${molecules.name})`);
        table.columns.add(resultCol.clone());
      }
    }
  }

  @grok.decorators.func({
    name: 'getStructuralAlerts',
    meta: {vectorFunc: 'true'},
  })
  static async getStructuralAlerts(
    @grok.decorators.param({type: 'column<string>', options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>', options: {optional: true}}) alerts?: string[]): Promise<DG.DataFrame> {
    const lowerCaseAlerts = alerts?.map((it) => it.toLowerCase());
    const ruleSet: { [key: string]: boolean } = {};
    for (const rule of STRUCT_ALERTS_RULES_NAMES)
      ruleSet[rule] = !lowerCaseAlerts || lowerCaseAlerts.length === 0 ? true : lowerCaseAlerts.includes(rule.toLowerCase());

    const resultDf = await getStructuralAlertsByRules(molecules, ruleSet as RuleSet);
    if (!resultDf)
      throw Error(`Structural alerts haven't been calculated`);
    return resultDf;
  }

  //#endregion

  //#region Pharmacophores

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Pharmacophores...',
    'name': 'Pharmacophores',
    'description': 'Detects pharmacophores (donors, acceptors, hydrophobic, etc.)',
    'meta': {'role': 'hitTriageFunction'},
  })
  static async pharmacophoreFeaturesTopMenu(
    @grok.decorators.param({options: {description: 'Input data table', caption: 'Table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {caption: 'Molecules', semType: 'Molecule', type: 'categorical'}}) molecules: DG.Column,
    @grok.decorators.param({options: {caption: 'Donor', initialValue: 'true', description: '"Hydrogen Bond Donor"'}}) donor: boolean,
    @grok.decorators.param({options: {caption: 'Acceptor', initialValue: 'true', description: '"Hydrogen Bond Acceptor"'}}) acceptor: boolean,
    @grok.decorators.param({options: {caption: 'Hydrophobic', initialValue: 'true', description: '"Hydrophobic features"'}}) hydrophobic: boolean,
    @grok.decorators.param({options: {caption: 'Aromatic', initialValue: 'true', description: '"Aromatic features"'}}) aromatic: boolean,
    @grok.decorators.param({options: {caption: 'Positive', initialValue: 'false', description: '"Positive ionizable"'}}) positive: boolean,
    @grok.decorators.param({options: {caption: 'Negative', initialValue: 'false', description: '"Negative ionizable"'}}) negative: boolean,
    @grok.decorators.param({options: {caption: 'Halogen Bond', initialValue: 'false', description: '"Halogen bond donor"'}}) halogenBond: boolean,
  ): Promise<DG.DataFrame | void> {
    if (molecules.semType !== DG.SEMTYPE.MOLECULE) {
      grok.shell.error(`Column ${molecules.name} is not of Molecule semantic type`);
      return;
    }

    await DG.Func.find({name: 'runPharmacophoreFeatures'})[0].prepare({
      table: table,
      molecules: molecules,
      donor: donor,
      acceptor: acceptor,
      hydrophobic: hydrophobic,
      aromatic: aromatic,
      positive: positive,
      negative: negative,
      halogenBond: halogenBond,
    }).call(undefined, undefined, {processed: false});

    return table;
  }

  @grok.decorators.func({
    name: 'runPharmacophoreFeatures',
    outputs: [{name: 'result', type: 'dataframe'}],
    meta: {role: 'transform'},
  })
  static async runPharmacophoreFeatures(
    @grok.decorators.param({options: {caption: 'Table', description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {caption: 'Molecules', type: 'categorical', semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {caption: 'Donor', initialValue: 'true', description: '"Hydrogen Bond Donor"'}}) donor: boolean,
    @grok.decorators.param({options: {caption: 'Acceptor', initialValue: 'true', description: '"Hydrogen Bond Acceptor"'}}) acceptor: boolean,
    @grok.decorators.param({options: {caption: 'Hydrophobic', initialValue: 'true', description: '"Hydrophobic features"'}}) hydrophobic: boolean,
    @grok.decorators.param({options: {caption: 'Aromatic', initialValue: 'true', description: '"Aromatic features"'}}) aromatic: boolean,
    @grok.decorators.param({options: {caption: 'Positive', initialValue: 'false', description: '"Positive ionizable"'}}) positive: boolean,
    @grok.decorators.param({options: {caption: 'Negative', initialValue: 'false', description: '"Negative ionizable"'}}) negative: boolean,
    @grok.decorators.param({options: {caption: 'Halogen Bond', initialValue: 'false', description: '"Halogen bond donor"'}}) halogenBond: boolean,
  ): Promise<void> {
    if (table.rowCount > 5000)
      grok.shell.info('Pharmacophore detection will take a while to run');

    const familySet: PharmFamilySet = {
      'Donor': donor, 'Acceptor': acceptor, 'Hydrophobic': hydrophobic,
      'Aromatic': aromatic, 'Positive': positive, 'Negative': negative,
      'Halogen Bond': halogenBond,
    };
    const resultDf = await getPharmacophoreFeaturesByFamilies(molecules, familySet);

    if (resultDf) {
      for (const resultCol of resultDf.columns) {
        if (resultCol.semType !== DG.SEMTYPE.MOLECULE)
          resultCol.name = table.columns.getUnusedName(`${resultCol.name} (${molecules.name})`);
        table.columns.add(resultCol.clone());
      }
    }
  }

  //#endregion

  //#region Molecule column property panel


  @grok.decorators.panel({
    name: 'Chemistry | Rendering',
    meta: {'exclude-actions-panel': 'true'},
  })
  static molColumnPropertyPanel(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molColumn: DG.Column): DG.Widget {
    return getMolColumnPropertyPanel(molColumn);
  }

  @grok.decorators.panel({
    name: 'Chemistry | Highlight',
    meta: {'exclude-actions-panel': 'true'},
  })
  static molColumnHighlights(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molColumn: DG.Column): DG.Widget {
    return getmolColumnHighlights(molColumn);
  }

  //#endregion

  //#region Molecule panels (the context panel) and the functions behind them

  @grok.decorators.panel({
    name: 'Chemistry | Descriptors',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static descriptorsWidget(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: string): DG.Widget {
    return moleculePanel(smiles, () => getDescriptorsSingle(smiles));
  }

  @grok.decorators.panel({
    'name': 'Biology | Drug Likeness',
    'description': 'Drug likeness: OpenChemLib\'s score with the fragments contributing to it; with the Chemical Engine Crux, RDKit\'s QED with the properties it weighs.',
    'help-url': '/help/domains/chem/info-panels/drug-likeness.md',
    'meta': {'role': 'widgets', 'domain': 'chem'},
  })
  static drugLikeness(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: DG.SemanticValue): DG.Widget {
    return moleculePanel(smiles?.value, () => drugLikenessWidget(smiles));
  }


  @grok.decorators.panel({
    name: 'Chemistry | Properties',
    description: 'Basic molecule properties',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static properties(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: DG.SemanticValue): DG.Widget {
    return moleculePanel(smiles?.value, () => propertiesWidget(smiles));
  }

  @grok.decorators.func({
    name: 'getChemPropertyFunction',
    description: 'Return chem property function',
    outputs: [{name: 'result', type: 'object'}],
  })
  static getChemPropertyFunction(
    @grok.decorators.param({type: 'string'}) name: string): null | ((smiles: string) => any) {
    return getChemPropertyFunc(name);
  }

  @grok.decorators.panel({
    'name': 'Biology | Structural Alerts',
    'description': 'Screening drug candidates against structural alerts i.e. fragments associated to a toxicological response',
    'help-url': '/help/domains/chem/info-panels/structural-alerts.md',
    'meta': {'role': 'widgets', 'domain': 'chem'},
  })
  static async structuralAlerts(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: string): Promise<DG.Widget> {
    return moleculePanel(smiles, () => structuralAlertsWidget(smiles));
  }

  @grok.decorators.panel({
    'name': 'Biology | Pharmacophores',
    'description': 'Detects and highlights pharmacophores (donors, acceptors, hydrophobic, aromatic, positive, negative)',
    'meta': {'role': 'widgets', 'domain': 'chem'},
  })
  static async pharmacophoreFeatures(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: string): Promise<DG.Widget> {
    return moleculePanel(smiles, () => pharmacophoreFeaturesWidget(smiles));
  }

  @grok.decorators.panel({
    name: 'Structure | Identifiers',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async identifiers(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: string): Promise<DG.Widget> {
    return moleculePanel(smiles, () => identifiersWidget(smiles));
  }

  @grok.decorators.panel({
    name: 'Structure | 3D Structure',
    description: '3D molecule representation',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async structure3D(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string): Promise<DG.Widget> {
    return moleculePanel(molecule, () => structure3dWidget(molecule));
  }

  @grok.decorators.func({description: 'A molecule with 3D coordinates (a MOL block), by the Chemical Engine setting'})
  static async embed3d(@grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string): Promise<string> {
    return embed3d(molecule);
  }

  @grok.decorators.panel({
    name: 'Structure | 2D Structure',
    description: '2D molecule representation',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static structure2d(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string): DG.Widget {
    return moleculePanel(molecule, () => structure2dWidget(molecule), true);
  }

  @grok.decorators.panel({
    'name': 'Biology | Toxicity',
    'description': 'Toxicity: OpenChemLib\'s risk prediction; with the Chemical Engine Crux, RDKit\'s FilterCatalog Brenk and NIH alerts.',
    'help-url': '/help/domains/chem/info-panels/toxicity-risks.md',
    'meta': {'role': 'widgets', 'domain': 'chem'},
  })
  static toxicity(
    @grok.decorators.param({options: {semType: 'Molecule'}}) smiles: DG.SemanticValue): DG.Widget {
    return moleculePanel(smiles?.value, () => toxicityWidget(smiles));
  }

  @grok.decorators.panel({
    name: 'Databases | Synthon Search | Substructure Search',
    description: 'Substructure search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async synthonSubstructureSearchWidget(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string): Promise<DG.Widget> {
    return moleculePanel(molecule, () => _synthonSubstructureSearchWidget(molecule), true);
  }

  @grok.decorators.panel({
    name: 'Databases | Synthon Search | Similarity Search',
    description: 'Fingerprint similarity search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async synthonSimilaritySearchWidget(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string): Promise<DG.Widget> {
    return moleculePanel(molecule, () => _synthonSimilaritySearchWidget(molecule), true);
  }

  //#endregion

  //#region Synthon search

  @grok.decorators.func({
    name: 'Synthon Space Search',
    description: 'Search in synthon chemical space using RDKit SynthonSpaceSearch (in Crux mode on Crux)',
  })
  static async SynthonSearch(
    @grok.decorators.param({options: {semType: 'Molecule'}, description: 'Query molecule in SMILES or Molblock format'}) molecule: string,
    @grok.decorators.param({description: 'Synthon library (RDKit\'s synthon text format)'}) synthonLibrary: DG.FileInfo,
    @grok.decorators.param({description: 'Original library file name for caching'}) libraryName: string,
    @grok.decorators.param({type: 'int', options: {initialValue: '100'}, description: 'Maximum number of hit molecules to return'}) maxHits: number,
    @grok.decorators.param({options: {choices: ['substructure', 'similarity', 'exact'], initialValue: 'substructure'}, description: 'Search type'}) searchType: string,
    @grok.decorators.param({options: {initialValue: '0.5'}, description: 'Minimum Tanimoto similarity threshold (used for similarity/exact)'}) similarityCutoff: number,
    @grok.decorators.param({options: {initialValue: 'false'}, description: 'Include synthon structures and IDs'}) includeSynthons: boolean,
  ): Promise<DG.DataFrame> {
    return synthonSearch(molecule, synthonLibrary, libraryName, maxHits, searchType, similarityCutoff, includeSynthons);
  }

  @grok.decorators.func({
    name: 'Search Synthons',
    description: 'Search in synthon chemical space and return products with synthon structures',
    meta: {
      cache: 'client',
      cacheInvalidateOn: '0 * * * *',
    },
  })
  static async synthonSearchFunc(
    @grok.decorators.param({options: {choices: 'Chem:getSynthonSpacesFunc()', nullable: false}}) spaceName: string,
    @grok.decorators.param({options: {semType: 'Molecule'}, description: 'Query molecule'}) molecule: string,
    @grok.decorators.param({options: {initialValue: '100'}, description: 'Maximum number of hits'}) maxHits: number,
    @grok.decorators.param({options: {choices: ['substructure', 'similarity', 'exact']}, description: 'Search type'}) searchType: string,
    @grok.decorators.param({options: {initialValue: '0.5', optional: true, nullable: true, min: '0', max: '1'}, description: 'Similarity cutoff (0-1)'}) similarityCutoff?: number,
    @grok.decorators.param({options: {initialValue: 'false'}, description: 'Include synthon structures and IDs'}) includeSynthons?: boolean,
  ): Promise<DG.DataFrame> {
    const fileName = spaceName.endsWith('.csv') ? spaceName : `${spaceName}.csv`;
    const lib = DG.FileInfo.fromString(fileName, await _package.files.readAsText(`synthon-data/${fileName}`));

    //we need to pass library Name to the script since we are caching the DB created from file and look for it by the name
    //we cannot rely on the file name since when passing into python script file is renamed to <script parameter name> + some hash
    // eslint-disable-next-line new-cap -- the function keeps the script's name (Chem:SynthonSearch)
    const df = await PackageFunctions.SynthonSearch(
      molecule, lib, fileName, maxHits, searchType,
      similarityCutoff ?? 0.5, includeSynthons ?? false,
    );

    //explicitly set Molecule semtype for synthons columns cause the can be such cases the the whole column contain the same structure in each row
    //which che detectors do not detect as Molecules (we need at least 3 unique molecules)
    if (includeSynthons) {
      df.columns.names().forEach((col) => {
        if (/^synthon_\d+$/.test(col))
          df.col(col)!.semType = DG.SEMTYPE.MOLECULE;
      });
    }

    return df;
  }

  @grok.decorators.func({
    name: 'Get Synthon Spaces',
    description: 'Get all available synthon spaces from Chem package files',

  })
  static async getSynthonSpacesFunc(): Promise<string[]> {
    return await getSynthonSpaces();
  }

  //#endregion

  //#region Notation conversions

  @grok.decorators.func({
    name: 'convertMoleculeNotation',
    meta: {vectorFunc: 'true'},
  })
  static async convertMoleculeNotation(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: DG.Column,
    @grok.decorators.param({type: 'string'}) targetNotation: DG.chem.Notation,
    @grok.decorators.param({options: {initialValue: 'false', optional: true, nullable: true}}) kekulize?: boolean,
  ): Promise<DG.Column> {
    let col: DG.Column;
    let newColName = `${molecule.name}_${targetNotation}`;
    try {
      if (!!molecule.dataFrame?.columns)
        newColName = molecule.dataFrame.columns.getUnusedName(newColName);
    } catch (e) { }

    try {
      const res = await convertNotationForColumn(molecule, targetNotation, kekulize ?? false);
      col = DG.Column.fromStrings(newColName, res);
      col.semType = DG.SEMTYPE.MOLECULE;
    } catch (e: any) {
      col = DG.Column.string(newColName, molecule.length).init((_) => e?.message);
    }
    return col;
  }

  @grok.decorators.func({
    name: 'convertMolNotation',
    description: 'Conversion between SMILES, CXSMILES, SMARTS, CXSMARTS, Molfile V2000 and Molfile V3000 by the chemical engine in effect (Crux in Crux mode once loaded, RDKit for a molecule Crux cannot read; RDKit in RDKit mode)',
    outputs: [{name: 'result', type: 'string', options: {semType: 'Molecule'}}],
    meta: {role: 'unitConverter'},
  })
  static convertMolNotation(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecule: string,
    @grok.decorators.param({type: 'string', options: {choices: ['smiles', 'cxsmiles', 'smarts', 'cxsmarts', 'molblock', 'v3Kmolblock']}}) sourceNotation: DG.chem.Notation,
    @grok.decorators.param({type: 'string', options: {choices: ['smiles', 'cxsmiles', 'smarts', 'cxsmarts', 'molblock', 'v3Kmolblock']}}) targetNotation: DG.chem.Notation): string {
    return _convertMolNotation(molecule, sourceNotation, targetNotation);
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Transform | Convert Notation...',
    'name': 'Convert Notation',
    'description': 'Converts molecules between SMILES, SMARTS, and Molblock notations.',
    'meta': {'role': 'transform'},
  })
  static async convertNotation(
    data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column<string>,
    @grok.decorators.param({type: 'string', options: {choices: ['smiles', 'cxsmiles', 'smarts', 'cxsmarts', 'molblock', 'v3Kmolblock'], initialValue: 'smiles'}}) targetNotation: DG.chem.Notation,
    @grok.decorators.param({options: {initialValue: 'false'}}) overwrite: boolean = false,
    @grok.decorators.param({options: {initialValue: 'true'}}) join: boolean = true,
    @grok.decorators.param({options: {initialValue: 'false', optional: true, nullable: true}}) kekulize?: boolean): Promise<DG.Column<string> | void> {
    const res = await convertNotationForColumn(molecules, targetNotation, kekulize ?? false);
    const units = targetNotation === DG.chem.Notation.MolBlock ? DG.UNITS.Molecule.MOLBLOCK :
      targetNotation === DG.chem.Notation.V3KMolBlock ? DG.UNITS.Molecule.V3K_MOLBLOCK : DG.UNITS.Molecule.SMILES;
    if (overwrite) {
      molecules.init((i) => res[i]);
      molecules.meta.units = units;
    } else {
      const colName = data.columns.getUnusedName(`${molecules.name}_${targetNotation}`);
      const col = DG.Column.fromStrings(colName, res);
      col.meta.units = units;
      col.semType = DG.SEMTYPE.MOLECULE;
      if (!join)
        return col;
      data.columns.add(col);
    }
  }

  @grok.decorators.func({
    name: 'convertNotationByCrux',
    description: 'The molecules of a column converted as Convert Notation converts them, by Crux in both chemical engines (for what runs on Crux whatever the setting: the Markush Enumerator\'s canonical SMILES). Returns a new column; throws when Crux does not load',
    outputs: [{name: 'result', type: 'column'}],
  })
  static async convertNotationByCrux(
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column<string>,
    @grok.decorators.param({type: 'string', options: {choices: ['smiles', 'cxsmiles', 'smarts', 'cxsmarts', 'molblock', 'v3Kmolblock'], initialValue: 'smiles'}}) targetNotation: DG.chem.Notation,
    @grok.decorators.param({options: {initialValue: 'false', optional: true, nullable: true}}) kekulize?: boolean): Promise<DG.Column<string>> {
    const res = await convertMolNotationByCrux(molecules.toList(), targetNotation, kekulize ?? false);
    const col = DG.Column.fromStrings(`${molecules.name}_${targetNotation}`, res);
    col.meta.units = targetNotation === DG.chem.Notation.MolBlock ? DG.UNITS.Molecule.MOLBLOCK :
      targetNotation === DG.chem.Notation.V3KMolBlock ? DG.UNITS.Molecule.V3K_MOLBLOCK : DG.UNITS.Molecule.SMILES;
    col.semType = DG.SEMTYPE.MOLECULE;
    return col;
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Transform | Flatten Molecules...',
    'name': 'Flatten Molecules',
    'description': 'Removes stereocenters (and optionally the E/Z of double bonds) and adds a column with flat SMILES.',
    'meta': {'role': 'transform'},
  })
  static async flattenMolecules(
    data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column<string>,
    @grok.decorators.param({options: {initialValue: 'false'}}) overwrite: boolean = false,
    @grok.decorators.param({options: {initialValue: 'true'}}) join: boolean = true,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Flatten E/Z',
      description: 'Also remove the E/Z (cis/trans) configuration of double bonds'}})
    flattenDoubleBonds: boolean = false): Promise<DG.Column<string> | void> {
    // "Chemical engine": in Crux mode on the Crux workers, the RDKit pool behind them
    const res = await flattenMoleculesByEngine(molecules.toList(), flattenDoubleBonds);
    if (overwrite) {
      molecules.init((i) => res[i]);
      molecules.meta.units = DG.UNITS.Molecule.SMILES;
    } else {
      const colName = data.columns.getUnusedName(`${molecules.name}_flat`);
      const col = DG.Column.fromStrings(colName, res);
      col.meta.units = DG.UNITS.Molecule.SMILES;
      col.semType = DG.SEMTYPE.MOLECULE;
      if (!join)
        return col;
      data.columns.add(col);
    }
  }

  @grok.decorators.func({
    name: 'Convert Notation...',
    meta: {action: 'Convert Notation...'},
  })
  static convertMolNotationAction(
    @grok.decorators.param({options: {semType: 'Molecule'}}) col: DG.Column) {
    const func = DG.Func.find({name: 'convertNotation', package: 'Chem'})[0];
    if (!func || !col?.dataFrame)
      return;
    func.prepare({data: col.dataFrame, molecules: col}).edit();
  }

  @grok.decorators.func({
    name: 'Convert Mixture To Smiles...',
    meta: {action: 'Convert mixture to smiles...'},
  })
  static convertMixtureToSmiles(
    @grok.decorators.param({options: {semType: 'ChemicalMixture'}}) col: DG.Column): void {
    // Each cell is a Mixfile JSON string
    const smilesArr = col.toList().map((mixfile) => mixtureSmiles(mixfile,
      (molfile) => PackageFunctions.convertMolNotation(molfile, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles)));

    if (col.dataFrame) {
      const name = col.dataFrame.columns.getUnusedName(`${col.name}_smiles`);
      const smilesCol = DG.Column.fromStrings(name, smilesArr);
      smilesCol.meta.units = DG.UNITS.Molecule.SMILES;
      smilesCol.semType = DG.SEMTYPE.MOLECULE;
      col.dataFrame.columns.add(smilesCol);
    }
  }

  //#endregion

  //#region Cell editor, sketchers, file handlers

  @grok.decorators.func({
    description: 'Molecule',
    meta: {role: 'cellEditor'},
  })
  static async editMoleculeCell(
    @grok.decorators.param({type: 'grid_cell'}) cell: DG.GridCell): Promise<void> {
    const sketcher = new Sketcher(undefined, PackageFunctions.validateMolecule);
    const unit = cell.cell.column.meta.units;
    let molecule = cell.cell.value;
    let ogSmiles: string | null = null;
    if (unit === DG.chem.Notation.Smiles) {
      ogSmiles = molecule;
      //convert to molFile to draw in coordinates similar to dataframe cell
      molecule = PackageFunctions.convertMolNotation(molecule, DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock);
    }
    sketcher.setMolecule(molecule);
    if (ogSmiles) {
      // The cell's own SMILES, given back the moment the sketcher is ready (before any edit can reach it), so that OK
      // without an edit keeps the cell as it was: in place of the molblock above, while that is still the caller's
      // string. A value the host took while the sketcher loaded (typed into its field and entered, picked from Recent)
      // is the one the sketcher shows and holds by then, and OK writes it.
      sketcher.sketcherReady().then((ready) => {
        if (ready.explicitMol?.value === molecule)
          ready.explicitMol = {notation: 'smiles', value: ogSmiles!};
      });
    }

    const dlg = ui.dialog()
      .add(sketcher)
      .onOK(() => {
        const newValue = unit === DG.chem.Notation.Smiles ? sketcher.getSmiles() : sketcher.getMolFile();
        // Crux's getter threw (the engine stopped, or the drawing can't be written in the column's notation) and the
        // host gave '': nothing is written, the cell keeps its value (Crux mode; the footer's block says why)
        if (moleculeEditorReadFailure(sketcher, unit) !== null)
          return;
        if (unit === DG.chem.Notation.Smiles) {
          //set new cell value only in case smiles has been edited (to avoid undesired molecule orientation change);
          // "Chemical engine": compared by the main thread's module (Crux's in Crux mode, with the CX extension, so an
          // edit of only enhanced stereo, an attachment point or an S-group is written: MOL-07); a cell that does not
          // read counts as edited
          if (!unchangedByEdit(cell.cell.value, newValue)) {
            try {
              cell.setValue(newValue, true);
            } catch {
              cell.cell.value = newValue;
            }
          }
        } else {
          try {
            cell.setValue(newValue, true);
          } catch {
            cell.cell.value = newValue;
          }
        }
        Sketcher.addToCollection(Sketcher.RECENT_KEY, sketcher.getMolFile());
      })
      .show({resizable: true});
    // what OK would write, flagged in the footer's middle slot before OK (Crux mode; a block disables OK)
    watchMoleculeEditor(dlg, sketcher, cell.cell.column, cell.cell.value);
    ui.onSizeChanged(dlg.root).subscribe((_) => {
      if (!sketcher.sketcher?.isInitialized)
        return;
      sketcher._autoResized ? sketcher._autoResized = false : sketcher.resize();
    });
  }

  @grok.decorators.func({
    description: 'ChemicalReaction',
    // a double-click on any reaction cell (SMILES, SMARTS, RXN, routes, CDXML pages) opens it, in both modes, so that
    // a reaction is edited the same way whatever the engine; the cell's menu, "Edit reaction...", opens it too
    // (reaction-export.ts)
    meta: {role: 'cellEditor', columnTags: 'quality=ChemicalReaction'},
  })
  static async editReactionCell(
    @grok.decorators.param({type: 'grid_cell'}) cell: DG.GridCell): Promise<void> {
    // the Crux sketcher's reaction document, in both modes (the reaction editor is Crux's whatever the Chemical
    // Engine), with the foot-gun footer slot (RXN-15/16/17, TPL-12, the template checks; in both modes too), which OK
    // honours too; the cell menu's "Edit reaction..." opens the same
    const {openReactionCellEditor} = await import('./utils/reactions/reaction-cell-editor');
    await openReactionCellEditor(cell);
  }

  @grok.decorators.func({
    name: 'OpenChemLib',
    outputs: [{name: 'sketcher', type: 'widget'}],
    meta: {role: 'moleculeSketcher'},
  })
  static openChemLibSketcher(): OpenChemLibSketcher {
    return new OpenChemLibSketcher();
  }

  @grok.decorators.func({
    name: 'Crux',
    description: 'Crux Sketch: a molecule sketcher on the Crux chemistry engine (WebAssembly)',
    outputs: [{name: 'sketcher', type: 'widget'}],
    meta: {role: 'moleculeSketcher'},
  })
  static cruxSketcher(): CruxSketcher {
    return new CruxSketcher();
  }

  @grok.decorators.fileHandler({
    description: 'Opens SDF file',
    ext: 'sdf,mol',
  })
  static importSdf(
    @grok.decorators.param({type: 'list'}) bytes: Uint8Array): DG.DataFrame[] | void {
    try {
      return _importSdf(Uint8Array.from(bytes));
    } catch (e: any) {
      grok.shell.warning('file is not supported or malformed');
      grok.shell.error(e);
    }
  }

  @grok.decorators.fileHandler({
    description: 'Opens smi file',
    ext: 'smi',
  })
  static importSmi(
    @grok.decorators.param({type: 'list'}) bytes: Uint8Array): DG.DataFrame[] | void {
    try {
      return _importSmi(Uint8Array.from(bytes));
    } catch (e: any) {
      grok.shell.warning('file is not supported or malformed');
      grok.shell.error(e);
    }
  }

  @grok.decorators.fileHandler({
    description: 'Opens MOL2 file',
    ext: 'mol2',
  })
  static importMol2(
    @grok.decorators.param({type: 'list'}) bytes: Uint8Array): DG.DataFrame[] | void {
    try {
      return _importTripos(Uint8Array.from(bytes));
    } catch (e: any) {
      grok.shell.warning('file is not supported or malformed');
      grok.shell.error(e);
    }
  }

  @grok.decorators.fileHandler({
    description: 'Opens MOL file',
    ext: 'mol',
  })
  static importMol(content: string): DG.DataFrame[] | void {
    try {
      const molCol = DG.Column.string('molecule', 1).init((_) => content);
      return [DG.DataFrame.fromColumns([molCol])];
    } catch (e: any) {
      grok.shell.warning('file is not supported or malformed');
      grok.shell.error(e);
    }
  }

  //#endregion

  //#region Molecule actions

  @grok.decorators.func({
    name: 'Sort by similarity',
    description: 'Sorts a molecular column by similarity',
    meta: {action: 'Sort by similarity'},
  })
  static async sortBySimilarity(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): Promise<void> {
    if (!value || !value.cell || !value.cell.dart || !value.cell.column) {
      grok.shell.error('Sorting by similarity requires a valid table cell');
      return;
    }
    const molCol = value.cell.column;
    const tableRowIdx = value.cell.rowIndex;
    const dframe = molCol.dataFrame;
    const smiles = molCol.get(tableRowIdx);
    checkCurrentView(dframe);
    const grid = value.viewer as DG.Grid ?? grok.shell.tv?.grid;
    if (!grid)
      throw new Error('Cannnot access value grid');
    ui.setUpdateIndicator(grid.root, true);
    const progressBar = DG.TaskBarProgressIndicator.create('Sorting Structures...');
    progressBar.update(0, 'Sorting Structures...: 0% completed');
    const fingerprints: DG.DataFrame = await PackageFunctions.callChemSimilaritySearch(dframe, molCol, smiles,
      BitArrayMetricsNames.Tanimoto, Fingerprint.Morgan, 1000000, 0.0);
    ui.setUpdateIndicator(grid.root, false);
    progressBar.update(100, 'Sort completed');
    progressBar.close();

    const idxCol = fingerprints.columns.byName('indexes');
    grid.sort([], []);
    grid.setRowOrder(idxCol.toList());
    //grid.props.pinnedRows = [tableRowIdx];
    //next two rows can be added after Chem is updated to version 1.7 API
    grid.props.pinnedRowColumnNames = [molCol.name];
    grid.props.pinnedRowValues = [value.value];
    grid.scrollToPixels(0, 0); //to address the bug in the core
  }

  @grok.decorators.func({
    name: 'Use as filter',
    description: 'Adds this structure as a substructure filter',
    meta: {action: 'Use as filter'},
  })
  static useAsSubstructureFilter(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const tv = grok.shell.tv;
    if (tv == null)
      throw new Error('Requires an open table view.');

    const molCol = value.cell?.column;
    const molecule = value.value;
    if (molCol == null)
      throw new Error('Molecule column not found.');

    let molblock;

    //in case molecule is smiles setting correct coordinates to save molecule orientation in filter
    if (value.cell.column.meta.units == DG.chem.Notation.Smiles)
      molblock = PackageFunctions.convertMolNotation(molecule, DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock);
    else
      molblock = molToMolblock(molecule);

    tv.getFiltersGroup({createDefaultFilters: false}).updateOrAdd({
      type: DG.FILTER_TYPE.SUBSTRUCTURE,
      column: molCol.name,
      columnName: molCol.name,
      molBlock: molblock,
    }, false);
  }

  @grok.decorators.func({
    name: 'Copy as...',
    description: 'Copies structure in different formats',
    meta: {'action': 'Copy as...', 'exclude-current-value-menu': 'true'},
  })
  static copyAsAction(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue) {
    const formats = ['Smiles', 'CXSmiles', 'MolfileV2000', 'MolfileV3000', 'Smarts'];
    const menu = DG.Menu.popup();

    formats.forEach((format) => {
      const func = DG.Func.find({package: 'Chem', name: `copyAs${format}`})[0];
      if (func) {
        menu.item(format, () => {
          func.apply({value: value});
        });
      }
    });
    menu.show();
  }

  @grok.decorators.func({
    name: 'Copy as SMILES',
    description: 'Copies structure as smiles',
    meta: {'action': 'Copy as SMILES', 'exclude-actions-panel': 'true'},
  })
  static copyAsSmiles(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const smiles = asSmiles(value.value);
    navigator.clipboard.writeText(smiles);
    grok.shell.info('Smiles copied to clipboard');
  }

  @grok.decorators.func({
    name: 'Copy as CXSMILES',
    description: 'Copies structure as smiles',
    meta: {'action': 'Copy as CXSMILES', 'exclude-actions-panel': 'true'},
  })
  static copyAsCXSmiles(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const smiles =
      _convertMolNotation(value.value, DG.chem.Notation.Unknown, DG.chem.Notation.CxSmiles);
    navigator.clipboard.writeText(smiles);
    grok.shell.info('Smiles copied to clipboard');
  }

  @grok.decorators.func({
    name: 'Copy as MOLFILE V2000',
    description: 'Copies structure as molfile V2000',
    meta: {'action': 'Copy as MOLFILE V2000', 'exclude-actions-panel': 'true'},
  })
  static copyAsMolfileV2000(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const molfileV2000 = DG.chem.isMolBlock(value.value) && !value.value.includes('V3000') ? value.value :
      _convertMolNotation(value.value, DG.chem.Notation.Unknown, DG.chem.Notation.MolBlock);
    navigator.clipboard.writeText(molfileV2000);
    grok.shell.info('Molfile V2000 copied to clipboard');
  }

  @grok.decorators.func({
    name: 'Copy as MOLFILE V3000',
    description: 'Copies structure as molfile V3000',
    meta: {'action': 'Copy as MOLFILE V3000', 'exclude-actions-panel': 'true'},
  })
  static copyAsMolfileV3000(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const molfileV3000 = DG.chem.isMolBlock(value.value) && value.value.includes('V3000') ? value.value :
      _convertMolNotation(value.value, DG.chem.Notation.Unknown, DG.chem.Notation.V3KMolBlock);
    navigator.clipboard.writeText(molfileV3000);
    grok.shell.info('Molfile V3000 copied to clipboard');
  }

  @grok.decorators.func({
    name: 'Copy as SMARTS',
    description: 'Copies structure as smarts',
    meta: {'action': 'Copy as SMARTS', 'exclude-actions-panel': 'true'},
  })
  static copyAsSmarts(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const smarts = !DG.chem.isMolBlock(value.value) && _isSmarts(value.value) ? value.value :
      _convertMolNotation(value.value, DG.chem.Notation.Unknown, DG.chem.Notation.Smarts);
    navigator.clipboard.writeText(smarts);
    grok.shell.info('Smarts copied to clipboard');
  }

  @grok.decorators.func({
    name: 'Copy as IMAGE',
    description: 'Copies structure as Image',
    meta: {'action': 'Copy as Image', 'exclude-actions-panel': 'true'},
  })
  static copyAsImage(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    if (!value?.value || !value?.gridCell?.bounds || !value?.gridCell?.renderer)
      return;
    const gridCellBounds = value.gridCell.bounds;
    const w = 600;
    const heightMultiplier = w / gridCellBounds.width;
    const h = gridCellBounds.height * heightMultiplier;

    const renderer = value.gridCell.renderer;

    const canvas = ui.canvas(w * window.devicePixelRatio, h * window.devicePixelRatio);
    renderer.render(canvas.getContext('2d')!, 0, 0, w, h, value.gridCell, value.gridCell.style);
    canvas.toBlob((blob) => {
      if (!blob)
        return;
      navigator.clipboard.write([new ClipboardItem({'image/png': blob})]).then(() => {
        grok.shell.info('Image copied to clipboard');
      });
    });
  }

  @grok.decorators.func({
    name: 'Export as SVG',
    description: 'Exports structure as SVG',
    meta: {'action': 'Export as SVG', 'exclude-actions-panel': 'true'},
  })
  static exportAsSvg(
    @grok.decorators.param({options: {semType: 'Molecule'}}) value: DG.SemanticValue): void {
    const gridCell = value?.gridCell;
    const bounds = gridCell?.bounds;
    if (!value?.value || !bounds)
      return;

    const width = 600;
    const height = bounds.height * (width / bounds.width);
    const svg = getMoleculeRenderer().toSvg(gridCell, width, height);
    if (!svg) {
      grok.shell.warning('Failed to export structure as SVG');
      return;
    }
    DG.Utils.download('molecule.svg', svg, 'image/svg+xml');
  }

  //#endregion

  //#region Detectors

  @grok.decorators.func()
  static isSmiles(
    @grok.decorators.param({type: 'string'}) s: string): boolean {
    // "Chemical Engine" (engine/README.md): read by the main thread's module (Crux's in Crux mode, RDKit's where Crux
    // reads no molecule); before Chem's init has loaded RDKit's module, its side throws ('RdKit Module is not
    // initialized')
    return byEngineModule('isSmiles', (module, crux) => {
      const mol = getMolSafe(s, {}, module, true, crux ? noteCruxError : undefined).mol;
      mol?.delete();
      return mol ? true : null; // (a string neither module reads is no fallback)
    }) ?? false;
  }

  /** Whether a molecule string is SMARTS (the platform's sketcher sets it as SMARTS, `DG.chem.Sketcher.setMolecule`): no
   * molblock; SMARTS syntax outside a CXSMILES extension (a CXSMILES with atom labels or an AND group is a molecule), or a
   * text the engine reads as a query and not as a molecule (Daylight's [NX3][CX3]=[OX1]: set as SMILES, no sketcher
   * could show it, and the query entered came back empty). The engine is asked only about a text outside SMILES syntax,
   * and only once a module is loaded (`engineLoaded`): every string a sketcher is set with comes here, and a SMILES,
   * read each time, cost a parse for an answer its syntax gives. */
  @grok.decorators.func()
  static isSmarts(s: string): boolean {
    if (/M  END|V2000|V3000/.test(s))
      return false;
    // "Chemical engine": the reading by the main thread's module (Crux's in Crux mode; RDKit's where Crux reads s as
    // neither a molecule nor a query, which throws while Crux is in effect and RDKit's module not loaded yet)
    return _isSmarts(s) || (!isSmilesSyntax(withoutCxExtension(s)) && engineLoaded() &&
      (byEngineModule('isSmarts', (module) => readsAsQuery(s, module)) ?? false));
  }

  /** detectors.js detectReactions: a column of CDXML pages becomes a reaction column of units `cdxml` (Crux mode;
   * nothing in RDKit mode, which stays as it was). */
  @grok.decorators.func()
  static detectCdxmlReactions(col: DG.Column): void {
    detectCdxmlColumn(col);
  }

  @grok.decorators.func()
  static detectSmiles(col: DG.Column,
    @grok.decorators.param({type: 'int'}) min: number): void {
    if (DG.Detector.sampleCategories(col, PackageFunctions.isSmiles, min, 10, 0.8)) {
      col.meta.units = DG.UNITS.Molecule.SMILES;
      col.semType = DG.SEMTYPE.MOLECULE;
      col.meta.cellRenderer = 'Molecule';
    }
  }

  //#endregion

  @grok.decorators.func({
    name: 'Chemical Similarity Search',
    description: 'Returns molecules from a column ranked by similarity to a query molecule.',
    outputs: [{name: 'result', type: 'dataframe'}],
  })
  static async callChemSimilaritySearch(
    @grok.decorators.param({options: {caption: 'Table'}}) df: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Molecules'}}) col: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Query molecule'}}) molecule: string,
    @grok.decorators.param({type: 'string', options: {caption: 'Metric', initialValue: 'Tanimoto', choices: ['Tanimoto', 'Asymmetric', 'Cosine', 'Sokal']}}) metricName: BitArrayMetrics = 'Tanimoto' as BitArrayMetrics,
    @grok.decorators.param({options: {caption: 'Fingerprint', initialValue: 'Morgan', choices: ['Morgan', 'RDKit', 'Pattern', 'AtomPair', 'MACCS', 'TopologicalTorsion']}}) fingerprint: string = 'Morgan',
    @grok.decorators.param({type: 'int', options: {caption: 'Max hits', initialValue: '100', description: 'Maximum number of hits to return'}}) limit: number = 100,
    @grok.decorators.param({options: {caption: 'Min similarity', initialValue: '0', description: 'Minimum similarity score, 0 to 1', min: '0', max: '1'}}) minScore: number = 0.0): Promise<DG.DataFrame> {
    const res = await chemSimilaritySearch(col, molecule, metricName, limit, minScore,
      fingerprint as Fingerprint);
    return res ?? DG.DataFrame.create();
  }


  @grok.decorators.func({
    name: 'Chemical Diversity Search',
    description: 'Returns a diverse representative subset of molecules from a column.',
    outputs: [{name: 'result', type: 'dataframe'}],
  })
  static async callChemDiversitySearch(
    col: DG.Column,
    @grok.decorators.param({type: 'string'}) metricName: BitArrayMetrics,
    fingerprint: string, @grok.decorators.param({type: 'int'}) limit: number): Promise<number[]> {
    return await chemDiversitySearch(col, similarityMetric[metricName], limit,
      fingerprint as Fingerprint, DG.BitSet.create(col.length).setAll(true));
  }

  //#region Properties and toxicity columns

  @grok.decorators.func({
    'name': 'Chemical Properties (OCL)',
    'friendlyName': 'Chemical Properties',
    'description': 'Calculates chemical properties and adds them as columns to the input table. With the Chemical Engine setting on Crux (the default) they follow RDKit\'s definitions, on RDKit OpenChemLib calculates them; MW is the average molecular weight in both. Properties include Molecular Weight (MW), Hydrogen Bond Acceptors (HBA), Hydrogen Bond Donors (HBD), LogP (Partition), LogS (Solubility), Polar Surface Area (PSA), Rotatable Bonds, Stereo Centers, Molecule Charge.',
    'meta': {'function_family': 'biochem-calculator', 'method_info.author': 'Open Chem Lib Team', 'method_info.year': '2024', 'method_info.github': 'https://github.com/actelion/openchemlib', 'method_info.crux_author': 'RDKit\'s definitions, calculated by Crux', 'method_info.crux_github': 'https://github.com/rdkit/rdkit', 'role': 'hitTriageFunction,transform'},
  })
  static async addChemPropertiesColumns(
    @grok.decorators.param({type: 'dataframe', options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {initialValue: 'true'}}) MW?: boolean,
    @grok.decorators.param({options: {initialValue: 'false'}}) HBA?: boolean,
    @grok.decorators.param({options: {initialValue: 'false'}}) HBD?: boolean,
    @grok.decorators.param({options: {initialValue: 'false'}}) logP?: boolean,
    @grok.decorators.param({options: {initialValue: 'false'}}) logS?: boolean,
    @grok.decorators.param({options: {initialValue: 'false'}}) PSA?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Rotatable bonds'}}) rotatableBonds?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Stereo centers'}}) stereoCenters?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Molecule charge'}}) moleculeCharge?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Molecular formula'}}) molecularFormula?: boolean,
  ): Promise<void> {
    const propArgs: string[] = ([] as string[]).concat(MW ? ['MW'] : [], HBA ? ['HBA'] : [],
      HBD ? ['HBD'] : [], logP ? ['LogP'] : [], logS ? ['LogS'] : [], PSA ? ['PSA'] : [],
      rotatableBonds ? ['Rotatable bonds'] : [], stereoCenters ? ['Stereo centers'] : [],
      moleculeCharge ? ['Molecule charge'] : [], molecularFormula ? ['Molecular formula'] : []);
    const pb = DG.TaskBarProgressIndicator.create('Chemical properties ...');
    try {
      await addPropertiesAsColumns(table, molecules, propArgs);
    } finally {
      pb.close();
    }
  }

  @grok.decorators.func({
    name: 'Chemical Properties',
    description: 'Computes chemical properties (MW HBA HBD logP etc.) for a column of molecules.',
    meta: {vectorFunc: 'true'},
  })
  static async getProperties(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>', options: {optional: true}}) selected?: string[]): Promise<DG.DataFrame> {
    const propNames = Object.keys(CHEM_PROP_MAP);
    let props: string[] = [];
    if (!selected || selected.length === 0)
      props = propNames;
    else {
      for (const propName of propNames)
        props = props.concat(selected.includes(propName) ? [propName] : []);
    }

    const cols = await getPropertiesAsColumns(molecules, props);

    return DG.DataFrame.fromColumns(cols);
  }

  @grok.decorators.func({
    name: 'Molecular Property',
    description: 'Computes one chemical property for a column of molecules so that the platform can sort and order them by it.',
    meta: {role: 'categoryOrderer'},
  })
  static async molecularProperty(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {choices: ['MW', 'HBA', 'HBD', 'LogP', 'LogS', 'PSA',
      'Rotatable bonds', 'Stereo centers', 'Molecule charge']}}) property: string): Promise<DG.Column> {
    const keys = (await getPropertiesAsColumns(molecules, [property]))[0];
    // OpenChemLib reads an empty cell as an empty molecule, which would rank first instead of last
    for (let i = 0; i < molecules.length; i++) {
      if (molecules.isNone(i))
        keys.set(i, null, false);
    }
    return keys;
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Calculate | Toxicity Risks...',
    'name': 'Toxicity Risks',
    'description': 'Predicts toxicity risks (mutagenicity, tumorigenicity, irritating and reproductive effects) and adds them as columns.',
    'meta': {'role': 'hitTriageFunction,transform'},
  })
  static async addChemRisksColumns(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {initialValue: 'true', caption: 'Mutagenicity'}}) mutagenicity?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Tumorigenicity'}}) tumorigenicity?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Irritating effects'}}) irritatingEffects?: boolean,
    @grok.decorators.param({options: {initialValue: 'false', caption: 'Reproductive effects'}}) reproductiveEffects?: boolean,
  ): Promise<void> {
    const pb = DG.TaskBarProgressIndicator.create('Toxicity risks ...');
    try {
      const toxCols = await getToxicityRisksColumns(molecules, {mutagenicity, tumorigenicity, irritatingEffects, reproductiveEffects});
      toxCols.forEach((col) => {
        col.name = table.columns.getUnusedName(col.name);
        table.columns.add(col);
      });
    } finally {
      pb.close();
    }
  }


  @grok.decorators.func({
    name: 'Toxicity Risks',
    description: 'Predicts toxicity risks (mutagenicity, tumorigenicity, irritating and reproductive effects) for a column of molecules.',
    meta: {vectorFunc: 'true'},
  })
  static async getToxicityRisks(
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'list<string>', options: {optional: true}}) risks?: string[]): Promise<DG.DataFrame> {
    const toxCols = await getToxicityRisksColumns(molecules, {
      mutagenicity: !risks || !risks.length ? true : risks.includes('mutagenicity'),
      tumorigenicity: !risks || !risks.length ? true : risks.includes('tumorigenicity'),
      irritatingEffects: !risks || !risks.length ? true : risks.includes('irritatingEffects'),
      reproductiveEffects: !risks || !risks.length ? true : risks.includes('reproductiveEffects'),
    });
    return DG.DataFrame.fromColumns(toxCols);
  }

  @grok.decorators.func({
    'top-menu': 'Chem | Calculate | Toxicity Alerts...',
    'name': 'Toxicity Alerts',
    'description': 'Counts the alerts of RDKit\'s FilterCatalog Brenk and NIH sets in each molecule, a column per set. Needs the Chemical Engine Crux.',
  })
  static async addToxicityAlertsColumns(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {initialValue: 'true', caption: 'Brenk'}}) brenk?: boolean,
    @grok.decorators.param({options: {initialValue: 'true', caption: 'NIH'}}) nih?: boolean,
  ): Promise<void> {
    // Crux only (RDKit.js has no FilterCatalog: getToxicityAlertsColumns throws in RDKit mode); Toxicity Risks stays
    // OpenChemLib's
    const catalogs = [...(brenk ? ['Brenk'] : []), ...(nih ? ['NIH'] : [])];
    if (!catalogs.length) {
      grok.shell.warning('Please select at least one alert set');
      return;
    }
    const pb = DG.TaskBarProgressIndicator.create('Toxicity alerts ...');
    try {
      const cols = await getToxicityAlertsColumns(molecules, catalogs);
      cols.forEach((col) => {
        col.name = table.columns.getUnusedName(col.name);
        table.columns.add(col);
      });
    } finally {
      pb.close();
    }
  }

  //#endregion

  //#region Scaffold Tree, Matched Molecular Pairs, SAR Matrix

  @grok.decorators.func({
    'top-menu': 'Chem | Analyze | Scaffold Tree',
    'requiresSemType': 'Molecule',
    'name': 'addScaffoldTree',
    'description': 'Generates a hierarchical tree based on the scaffolds presented in dataset',
  })
  static addScaffoldTree(): void {
    DG.ObjectPropertyBag.setDefaultProperty('Scaffold Tree', 'allowGenerate', true);
    grok.shell.tv.addViewer(ScaffoldTreeViewer.TYPE);
  }


  @grok.decorators.func({
    name: 'Matched Molecular Pairs Analysis',
    meta: {showInGallery: 'false', role: 'viewer'},
    outputs: [{name: 'result', type: 'viewer'}],
  })
  static mmpViewer(): MatchedMolecularPairsViewer {
    return new MatchedMolecularPairsViewer();
  }

  @grok.decorators.editor({
    name: 'MMPEditor',
    outputs: [{name: 'result', type: 'widget'}],
  })
  static MMPEditor(call: DG.FuncCall): DG.Widget {
    if (!call.inputs['table'] && !grok.shell.tv?.dataFrame)
      return new MessageFuncCallEditor('Matched Molecular Pairs requires an open table');
    return new MmmpFunctionEditor(call);
  }

  @grok.decorators.func({
    'name': 'Matched Molecular Pairs',
    'description': 'Finds pairs of molecules differing by a single fragment and relates the change to activity.',
    'editor': 'Chem:MMPEditor',
    'top-menu': 'Chem | Analyze | Matched Molecular Pairs...',
    'requiresTableView': true,
  })
  static async mmpAnalysis(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'column_list', options: {type: 'numerical'}}) activities: DG.ColumnList,
    @grok.decorators.param({type: 'string_list'}) diffTypes: MmpDiffTypes[],
    @grok.decorators.param({type: 'string_list'}) scalings: SCALING_METHODS[],
    @grok.decorators.param({
      type: 'double',
      options: {description: 'Maximum fragment size relative to core', initialValue: '0.4'},
    }) fragmentCutoff: number = 0.4, @grok.decorators.param({options: {optional: true, nullable: true}}) runOnFilteredData: boolean = true): Promise<void> {
    let activityCols = Array.from(activities);
    if (activityCols.length < 1) {
      grok.shell.warning('MMP analysis requires at least one activity');
      return;
    }

    //workaround for functions which add viewers to tableView (can be run only on active table view)
    if (runOnFilteredData && table?.filter.anyFalse) {
      table = table.clone(table.filter);
      table.name = (table.name ?? 'Table') + ' (Filtered)';
      grok.shell.addTableView(table);
      // these two must exist, so they will throw if not
      molecules = table.getCol(molecules.name);
      activityCols = activityCols.map((col) => table.getCol(col.name));
    }

    checkCurrentView(table);

    const view = grok.shell.tv as DG.TableView;

    const activityColsNames = [];
    for (let i = 0; i < scalings.length; i++) {
      if (scalings[i] === SCALING_METHODS.NONE)
        activityColsNames.push(activityCols[i].name);
      else {
        const scaledCol = scaleActivity(activityCols[i], scalings[i]);
        const name = table.columns.getUnusedName(scaledCol.name);
        scaledCol.name = name;
        table.columns.add(scaledCol);
        activityColsNames.push(name);
      }
    }

    const viewer = view.addViewer('Matched Molecular Pairs Analysis');
    viewer.setOptions({
      moleculesColumnName: molecules.name, activities: activityColsNames, diffTypes: diffTypes,
      scalings: scalings, fragmentCutoff,
    });
    viewer.helpUrl = 'https://raw.githubusercontent.com/datagrok-ai/help/refs/heads/master/datagrok/solutions/domains/chem/chem.md#matched-molecular-pairs';
  }

  @grok.decorators.func({
    name: 'SAR Matrix Viewer',
    description: 'SAR Matrix viewer',
    outputs: [{name: 'result', type: 'viewer'}],
    meta: {showInGallery: 'false', role: 'viewer'},
  })
  static sarMatrixViewer(): SarMatrixViewer {
    return new SarMatrixViewer();
  }

  /** Column names offered for SAR Matrix's optional series grouping, led by a blank so "no grouping of
   *  my own" is the value the dialog opens on. Read from the current table, which is the one the
   *  dialog's Table input also defaults to; `sarMatrixAnalysis` re-resolves the name against whatever
   *  table is actually chosen and reports it if the two disagree. */
  @grok.decorators.func({
    description: 'Column names available for SAR Matrix series grouping',
    outputs: [{name: 'result', type: 'list<string>'}],
  })
  static sarSeriesColumnChoices(): string[] {
    return ['', ...(grok.shell.t?.columns.names() ?? [])];
  }

  @grok.decorators.editor({
    name: 'SarMatrixEditor',
    outputs: [{name: 'result', type: 'widget'}],
  })
  static sarMatrixEditor(call: DG.FuncCall): DG.Widget {
    if (!call.inputs['table'] && !grok.shell.tv?.dataFrame)
      return new MessageFuncCallEditor('SAR Matrix requires an open table');
    return new SarMatrixEditor(call);
  }

  @grok.decorators.func({
    'name': 'SAR Matrix',
    'description': 'Groups related compound series into potency-colored matrices and predicts virtual analogs.',
    'top-menu': 'Chem | Analyze | SAR Matrix...',
    'requiresTableView': true,
    'editor': 'Chem:SarMatrixEditor',
  })
  static async sarMatrixAnalysis(
    table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'column', options: {type: 'numerical'}}) activity: DG.Column,
    @grok.decorators.param({
      type: 'string',
      // Same defaults the viewer's own properties carry, so adding it from the gallery and running it
      // from this dialog read the assay the same way. They disagreed before, and the pair the dialog
      // opened with — raw values called higher-is-better — inverts potency on a raw IC50 column.
      options: {choices: ['none', 'lg', '-lg'], initialValue: '-lg', description: 'Activity scaling before assembly'},
    }) scaling: string = '-lg',
    @grok.decorators.param({
      type: 'string',
      options: {choices: ['Auto (from scaling)', 'Higher is better', 'Lower is better'],
        initialValue: 'Auto (from scaling)',
        description: 'Which end of the activity is more potent (set explicitly for pre-computed pIC50/pKi)'},
    }) activityDirection: string = 'Auto (from scaling)',
    @grok.decorators.param({
      type: 'double',
      options: {initialValue: '0.4', description: 'Maximum fragment size relative to core'},
    }) fragmentCutoff: number = 0.4,
    // The description has to be a single string literal with no ';' in it: the metadata generator
    // evaluates literals only, so a '+'-joined one arrives empty, and the annotation it emits is
    // itself ';'-separated, so a semicolon inside the text would read as the start of a new option.
    @grok.decorators.param({
      type: 'int',
      options: {initialValue: '3', caption: 'Series levels', min: '1', max: '5',
        description: 'Nested series tiers (L1/L2/L3): 1 is a flat list, each level folds matrices one cut broader'},
    }) fragmentationLevels: number = 3,
    @grok.decorators.param({options: {initialValue: 'true'}}) predictVirtual: boolean = true,
    @grok.decorators.param({
      options: {initialValue: 'false', caption: 'Group leftovers by MCS',
        description: 'Off leaves out the compounds no shared core could group. On searches those for a common core and adds the matrices it finds, keeping every matrix the core grouping already produced. Slower on large sets'},
    }) useMcsAnchors: boolean = false,
    // Last, and picked by name rather than as a column: a column-typed input cannot start empty here,
    // because the column selector always resolves to the first matching column — which would silently
    // group every compound by its own structure for anyone who left the field alone.
    @grok.decorators.param({
      type: 'string',
      options: {nullable: true, initialValue: '', caption: 'Series column (Optional)',
        choices: 'Chem:sarSeriesColumnChoices()',
        description: 'Optional. Your own grouping: compounds sharing a value become one matrix named with that value. Leave empty to group by structure'},
    }) seriesColumn: string = '',
    @grok.decorators.param({
      type: 'column',
      options: {nullable: true, caption: 'Core',
        description: 'Optional. Column with the core of an existing R-group decomposition, used instead of fragmenting the molecules'},
    }) coreColumn: DG.Column | null = null,
    @grok.decorators.param({
      type: 'column_list',
      options: {nullable: true, caption: 'R-groups',
        description: 'Columns with the substituent at each attachment point of the core'},
    }) rGroupColumns: DG.ColumnList | DG.Column[] = [],
    @grok.decorators.param({
      type: 'string',
      options: {nullable: true, caption: 'Matrix columns',
        description: 'The R-group whose substituents become the matrix columns. The core and the other R-groups make up the rows'},
    }) matrixColumns: string = '',
  ): Promise<void> {
    // A DateTime column reports isNumerical and so passes the 'numerical' input filter (dates are
    // numeric internally, which is what lets them serve as a plot axis). Potency arithmetic on a
    // timestamp would produce silent nonsense, so reject it here — this also covers programmatic
    // callers, which never see the dialog at all.
    if (!activity.isNumerical || activity.type === DG.COLUMN_TYPE.DATE_TIME) {
      grok.shell.error(`SAR Matrix: "${activity.name}" is a ${activity.type} column. ` +
        'Pick a numeric activity column (int, float, bigint or qnum).');
      return;
    }
    // Omitted by a programmatic caller arrives as null, which is the same as "group by structure".
    const seriesName = seriesColumn ?? '';
    // The choices came from the current table; if a different one was picked the name may not exist
    // there, and silently ignoring it would group by structure under a heading that says otherwise.
    if (seriesName !== '' && !table.col(seriesName)) {
      grok.shell.error(`SAR Matrix: "${seriesName}" is not a column of "${table.name}". ` +
        'Pick a series column from that table, or leave it empty to group by structure.');
      return;
    }
    const rgroups = Array.from(rGroupColumns ?? []);
    const axis = matrixColumns ?? '';
    const named = coreColumn !== null || rgroups.length > 0;
    if (coreColumn !== null && rgroups.some((c) => c.name === coreColumn.name)) {
      grok.shell.error(`SAR Matrix: ${coreColumn.name} is named as both the core column and an ` +
        'R-group column — a column is the scaffold every row is drawn from or a substituent on it, ' +
        'not both.');
      return;
    }
    if (named && (coreColumn === null || coreColumn.name === axis || !rgroups.some((c) => c.name === axis))) {
      grok.shell.error('SAR Matrix: pick the core, the R-groups, and which R-group becomes the matrix columns.');
      return;
    }
    checkCurrentView(table);
    const view = grok.shell.tv as DG.TableView;
    // Omitted inputs arrive as null, which the parameter defaults don't replace: left out, so the viewer's own
    // defaults apply.
    const settings = {scaling, activityDirection, fragmentCutoff, fragmentationLevels, predictVirtual, useMcsAnchors};
    const viewer = view.addViewer('SAR Matrix Viewer', {moleculesColumnName: molecules.name,
      activityColumnName: activity.name,
      seriesColumnName: seriesName,
      coreColumnName: named ? coreColumn!.name : '', axisColumnName: named ? axis : '',
      rGroupColumnNames: named ? rgroups.map((c) => c.name) : [],
      ...Object.fromEntries(Object.entries(settings).filter(([, value]) => value !== null && value !== undefined))});
    dockSarMatrixTabs(view, viewer);
  }

  @grok.decorators.func({
    name: 'Scaffold Tree Filter',
    description: 'Scaffold Tree filter',
    outputs: [{name: 'result', type: 'filter'}],
    meta: {semType: 'Molecule', allowMultipleFiltersForColumn: 'false', role: 'filter'},
  })
  static scaffoldTreeFilter(): ScaffoldTreeFilter {
    return new ScaffoldTreeFilter();
  }

  @grok.decorators.func()
  static async getScaffoldTree(data: DG.DataFrame,
    @grok.decorators.param({type: 'int', options: {description: 'Ignore molecules with # rings > N', initialValue: '10'}}) ringCutoff: number = 0,
    @grok.decorators.param({options: {description: 'Remove charges and radicals from scaffolds', initialValue: 'false'}}) dischargeAndDeradicalize: boolean = false,
  ): Promise<string> {
    const molColumn = data.columns.bySemType(DG.SEMTYPE.MOLECULE);

    const categories = molColumn?.categories;
    if (categories?.length === 1 && !categories[0]?.trim())
      throw new Error('Molecule column is empty.');

    const smiles = molColumn?.meta.units === DG.UNITS.Molecule.SMILES;
    const invalid: number[] = [];
    const smilesList: string[] = [];
    for (let rowI = 0; rowI < molColumn!.length; rowI++) {
      const mol = molColumn?.get(rowI);
      try {
        smilesList[smilesList.length] = smiles ?
          mol :
          PackageFunctions.convertMolNotation(mol, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles);
      } catch {
        invalid[invalid.length] = rowI;
      }
    }
    const pythonTree = async (): Promise<string> => {
      const smilesColumn: DG.Column = DG.Column.fromStrings('smiles', smilesList);
      const dataFrame: DG.DataFrame = DG.DataFrame.fromColumns([smilesColumn]);
      const scriptBlob = await Chem.generateScaffoldTree(dataFrame, smilesColumn!.name, ringCutoff, dischargeAndDeradicalize);
      const scriptRes = new TextDecoder().decode(scriptBlob.data);
      return scriptRes;
    };
    // "Chemical engine": in Crux mode a Crux worker builds the same JSON as the script, which stays the fallback
    return byEngineAsync('scaffoldTree',
      async () => (await getCruxService()).scaffoldTree(smilesList.map((s) => s ?? ''), ringCutoff,
        dischargeAndDeradicalize), pythonTree);
  }

  //#endregion


  // js-api's Sketcher (Recent and Favorites) calls it by this name (Chem:removeDuplicates)
  @grok.decorators.func({
    name: 'removeDuplicates',
  })
  static removeDuplicates(molecules: string[], molecule: string): string[] {
    // "Chemical engine": the canonical SMILES compared by the main thread's module (Crux's in Crux mode; RDKit's where
    // Crux reads no molecule); a stored molecule that does not read is kept
    const kept = byEngineModule('removeDuplicates', (module, crux) => {
      const key = canonicalWith(module, crux, molecule);
      return key === null ? null : molecules.filter((m) => canonicalWith(module, crux, m) !== key);
    });
    if (kept)
      return kept;
    // not a molecule: a query has no duplicates, anything else is malformed (read by the module, as above)
    const isQuery = byEngineModule('removeDuplicates query', (module) => {
      const qMol = getQueryMolSafe(molecule, '', module);
      qMol?.delete();
      return qMol ? true : null;
    });
    if (!isQuery)
      throw new Error(`Molecule is possibly malformed`);
    return molecules;
  }

  //#region Demos

  @grok.decorators.func({
    name: 'Demo Similarity Search',
    description: 'Searching for most similar or diverse molecules in dataset',
    meta: {demoPath: 'Cheminformatics | Similarity & Diversity Search'},
  })
  static async demoSimilarityDiversitySearch(): Promise<void> {
    await _demoSimilarityDiversitySearch();
  }

  @grok.decorators.func({
    name: 'Demo Matched Molecular Pairs',
    description: 'Detect matched molecule pairs calculate the difference in activity values between them',
    meta: {demoPath: 'Cheminformatics | Matched Molecular Pairs'},
  })
  static async demoMMPA(): Promise<void> {
    await _demoMMPA();
  }

  @grok.decorators.func({
    name: 'Demo SAR Matrix',
    description: 'Group analog series into potency matrices and predict the analogs worth making next',
    meta: {demoPath: 'Cheminformatics | SAR Matrix'},
  })
  static async demoSarMatrix(): Promise<void> {
    await _demoSarMatrix();
  }

  @grok.decorators.func({
    name: 'Demo PROTAC SAR Matrix',
    description: 'Rank warhead, linker and E3 ligand across 2792 patent degraders whose parts are columns',
    meta: {demoPath: 'Cheminformatics | PROTAC SAR Matrix'},
  })
  static async demoSarMatrixProtac(): Promise<void> {
    await _demoSarMatrixProtac();
  }

  @grok.decorators.func({
    name: 'Demo R Group Analysis',
    description: 'R Group Analysis including R-group decomposition and  visual analysis of the obtained R-groups',
    meta: {demoPath: 'Cheminformatics | R-Group Analysis', demoSkip: 'GROK-14320', isDemoDashboard: 'true'},
  })
  static async demoRgroupAnalysis(): Promise<void> {
    await _demoRGroups();
  }


  @grok.decorators.func({
    name: 'Demo Activity Cliffs',
    description: 'Searching similar structures with significant activity difference',
    meta: {demoPath: 'Cheminformatics | Molecule Activity Cliffs', demoSkip: 'GROK-14320', isDemoDashboard: 'true'},
  })
  static async demoMoleculeActivityCliffs(): Promise<void> {
    await _demoActivityCliffsLayout();
  }

  @grok.decorators.func({
    name: 'Demo Chemical Space',
    description: 'Maps the dataset to 2D plot based on similarity',
    meta: {demoPath: 'Cheminformatics | Chemical Space', demoSkip: 'GROK-14320'},
  })
  static async demoChemicalSpace(): Promise<void> {
    await _demoChemicalSpace();
  }


  @grok.decorators.func({
    name: 'Demo Scaffold Tree',
    description: 'Running scaffold analysis with hierarchical tree',
    meta: {demoPath: 'Cheminformatics | Scaffold Tree'},
  })
  static async demoScaffold(): Promise<void> {
    await _demoScaffoldTree();
  }

  //#endregion

  @grok.decorators.func({
    'name': 'Names To Smiles',
    'description': 'Resolves chemical names to SMILES structures and adds them as a column.',
    'top-menu': 'Chem | Transform | Names To Smiles...',
    'meta': {'role': 'transform'},
  })
  static async namesToSmiles(
    data: DG.DataFrame,
    @grok.decorators.param({type: 'column'}) names: DG.Column<string>): Promise<void> {
    const namesList = names.toList();
    const res = await grok.functions.call('Chembl:namesToSmiles', {names: namesList});
    const col = res.col('canonical_smiles');
    col.name = data.columns.getUnusedName(col.name);
    col.meta.units = DG.UNITS.Molecule.SMILES;
    col.semType = DG.SEMTYPE.MOLECULE;
    data.columns.add(col);
  }

  @grok.decorators.func({
    outputs: [{name: 'smiles', type: 'string', options: {semType: 'Molecule'}}],
    meta: {role: 'canonicalizer'},
  })
  static canonicalize(
    @grok.decorators.param({type: 'string', options: {semType: 'Molecule'}}) molecule: string): string {
    return PackageFunctions.convertMolNotation(molecule, DG.chem.Notation.Unknown, DG.chem.Notation.Smiles);
  }

  @grok.decorators.func({
    outputs: [{name: 'molecularFormula', type: 'string'}],
  })
  static getMolecularFormula(
    @grok.decorators.param({type: 'string', options: {semType: 'Molecule'}}) molecule: string): string {
    return oclMol(molecule).getMolecularFormula().formula;
  }

  @grok.decorators.func({
    description: 'Checks a molecule (SMILES, SMARTS or molfile): the error messages of the chemical engine on reading it, each line starting with its time, or an empty string when it reads without an error',
    outputs: [{type: 'object', name: 'result'}],
  })
  static validateMolecule(s: string): string | null {
    // "Chemical Engine" (engine/README.md): the engine's own log, by the one function the workers' validateMolecules
    // calls too (utils/mol-creation_rdkit.ts `validationMessage`): in Crux mode Crux's (RDKit 2026.03's lines), touching
    // no RDKit, a CXSMILES with query features too; RDKit's when Crux throws (a Crux file without the log, a read it
    // refused), logged as a fallback
    return byEngineModule<string>('validateMolecule',
      (module, crux) => validationMessage(s, module, crux ? CRUX_VALIDATION : {}), 'Crux gave no log, RDKit was asked');
  }

  @grok.decorators.func({
    description: 'Checks every molecule of a column (SMILES, SMARTS or molfiles) in background workers: one cell per row with the error messages of the chemical engine on reading that molecule (those of validateMolecule without their times), empty for a molecule that reads without an error. As a formula in Add New Column it is called once for the whole column',
    meta: {vectorFunc: 'true'},
    outputs: [{name: 'result', type: 'column'}],
  })
  static async validateMolecules(
    @grok.decorators.param({type: 'column<string>', options: {semType: 'Molecule'}}) molecules: DG.Column):
    Promise<DG.Column> {
    // engine/molecule-jobs.ts `validationTextsByEngine`: the Crux workers in Crux mode, the RDKit pool in RDKit mode
    // (toList leaves holes for empty cells, which map skips: Array.from visits them)
    const texts = await validationTextsByEngine(Array.from(molecules.toList(), (m) => m ?? ''));
    return DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'validation', texts);
  }

  //#region Chemprop

  static async getContainer() {
    if (!container)
      container = await grok.dapi.docker.dockerContainers.filter('name = "chem-chemprop"').first();
    return container;
  }

  static async getChempropError(response: Response): Promise<string> {
    const match = (await response.text()).match(/[\w.]+Error:\s*(.*)/);
    return match ? match[1] : response.statusText;
  }

  static async trainModelChemprop(table: string,
    predict: string,
    parameterValues: Record<string, any>): Promise<Uint8Array> {
    let chempropContainer = await PackageFunctions.getContainer();

    const body = {
      type: 'Chemprop',
      table: table,
      predict: predict,
      parameters: parameterValues,
    };

    const response = await grok.dapi.docker.dockerContainers.fetchProxy(container.id, '/modeling/train_chemprop', {
      method: 'POST',
      body: JSON.stringify(body),
      headers: {'Content-Type': 'application/json'},
    });

    if (response.status !== 201) {
      chempropContainer = await grok.dapi.docker.dockerContainers.find(chempropContainer.id);
      const started = chempropContainer.status.startsWith('started') || chempropContainer.status.startsWith('checking');
      if (!started)
        throw new Error(`Failed to start container: ${container.friendlyName}`);
      throw new Error(await PackageFunctions.getChempropError(response));
    }
    return new Uint8Array(await response.arrayBuffer());
  }

  static async applyModelChemprop(modelBlob: Uint8Array, table: string, rowCount: number): Promise<DG.Column> {
    let chempropContainer = await PackageFunctions.getContainer();

    const body = {
      modelBlob: Array.from(modelBlob),
      table: table,
    };

    const response = await grok.dapi.docker.dockerContainers.fetchProxy(container.id, '/modeling/predict_chemprop', {
      method: 'POST',
      body: JSON.stringify(body),
      headers: {'Content-Type': 'application/json'},
    });

    if (response.status !== 201) {
      chempropContainer = await grok.dapi.docker.dockerContainers.find(chempropContainer.id);
      const started = chempropContainer.status.startsWith('started') || chempropContainer.status.startsWith('checking');
      if (!started)
        throw new Error(`Failed to start container: ${container.friendlyName}`);
      throw new Error(await PackageFunctions.getChempropError(response));
    }

    const data = await response.json();
    return DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'outcome',
      Array.from({length: rowCount}, (_, i) => data['outcome'][i] ?? DG.FLOAT_NULL));
  }

  @grok.decorators.func({
    name: 'Train Chemprop',
    description: 'Trains a Chemprop message-passing neural network model on molecular structures.',
    meta: {mlname: 'Chemprop', mlrole: 'train', mlsemtypes: 'Molecule'},
    outputs: [{name: 'model', type: 'dynamic'}],
  })
  static async trainChemprop(
    df: DG.DataFrame,
    predictColumn: DG.Column,
    @grok.decorators.param({options: {category: 'General', choices: ['regression', 'classification'], initialValue: 'regression', description: 'Type of dataset,e.g. classification or regression. This determines the loss function used during training.'}})
    dataset_type: string,
    @grok.decorators.param({options: {category: 'General', choices: ['mse', 'mae', 'rmse', 'bounded-mse', 'bounded-mae', 'bounded-rmse', 'r2', 'binary-mcc', 'multiclass-mcc', 'roc', 'prc', 'accuracy', 'f1'], initialValue: 'rmse', description: 'Metric to use during evaluation. Note:Does NOT affect loss function used during training (loss is determined by the `dataset_type` argument).'}})
    metric: string,
    @grok.decorators.param({type: 'int', options: {category: 'General', initialValue: '3', description: 'Number of classes when running multiclass classification'}})
    multiclass_num_classes: number,
    @grok.decorators.param({type: 'int', options: {category: 'General', initialValue: '1', description: 'Number of folds when performing cross validation'}})
    num_folds: number,
    @grok.decorators.param({type: 'int', options: {category: 'General', initialValue: '0', description: 'Random seed to use when splitting data into train/val/test sets. When `num_folds` > 1,the first fold uses this seed and all subsequent folds add 1 to the seed.'}})
    data_seed: number,
    @grok.decorators.param({type: 'list', options: {category: 'General', initialValue: '[0.8,0.1,0.1]', description: 'Split proportions for train/validation/test sets'}})
    split_sizes: any,
    @grok.decorators.param({options: {category: 'General', choices: ['random', 'scaffold_balanced', 'cv', 'cv_no_val', 'kennard_stone', 'kmeans', 'random_with_repeated_smiles'], initialValue: 'random', description: 'Method of splitting the data into train/val/test'}})
    split_type: string,
    @grok.decorators.param({options: {category: 'Model', choices: ['ReLU', 'LeakyReLU', 'PReLU', 'tanh', 'SELU', 'ELU'], initialValue: 'ReLU', description: 'Activation function'}})
    activation: string,
    @grok.decorators.param({options: {category: 'Model', initialValue: 'false', description: 'Use messages on atoms instead of messages on bonds'}})
    atom_messages: boolean,
    @grok.decorators.param({options: {category: 'Model', initialValue: 'false', description: 'Whether to add bias to linear layers'}})
    message_bias: boolean,
    @grok.decorators.param({type: 'int', options: {category: 'Model', initialValue: '1', description: 'Number of models in ensemble'}})
    ensemble_size: number,
    @grok.decorators.param({type: 'int', options: {category: 'Model', initialValue: '300', description: 'Dimensionality of hidden layers in MPN'}})
    message_hidden_dim: number,
    @grok.decorators.param({type: 'int', options: {category: 'Model', initialValue: '3', description: 'Number of message passing step'}})
    depth: number,
    @grok.decorators.param({options: {category: 'Model', initialValue: '0.0', description: 'Dropout probability'}})
    dropout: number,
    @grok.decorators.param({type: 'int', options: {category: 'Model', initialValue: '300', description: 'Hidden dim for higher-capacity FFN (defaults to hidden_size)'}})
    ffn_hidden_dim: number,
    @grok.decorators.param({type: 'int', options: {category: 'Model', initialValue: '2', description: 'Number of layers in FFN after MPN encoding'}})
    ffn_num_layers: number,
    @grok.decorators.param({type: 'int', options: {category: 'Training', initialValue: '50', description: 'Number of epochs to run'}})
    epochs: number,
    @grok.decorators.param({type: 'int', options: {category: 'Training', initialValue: '64', description: 'Batch size'}})
    batch_size: number,
    @grok.decorators.param({options: {category: 'Training', initialValue: '2.0', description: 'Number of epochs during which learning rate increases linearly from init_lr to max_lr. Afterwards,learning rate decreases exponentially from max_lr to final_lr.'}})
    warmup_epochs: number,
    @grok.decorators.param({options: {category: 'Training', initialValue: '0.001', description: 'Initial learning rate'}})
    init_lr: number,
    @grok.decorators.param({options: {category: 'Training', initialValue: '0.001', description: 'Maximum learning rate'}})
    max_lr: number,
    @grok.decorators.param({options: {category: 'Training', initialValue: '0.0001', description: 'Final learning rate'}})
    final_lr: number,
    @grok.decorators.param({options: {category: 'Training', initialValue: 'false', description: 'Turn off scaling of features'}})
    no_descriptor_scaling: boolean): Promise<Uint8Array> {
    const parameterValues = {
      'dataset_type': dataset_type,
      'metric': metric,
      'multiclass_num_classes': multiclass_num_classes,
      'activation': activation,
      'atom_messages': atom_messages,
      'batch_size': batch_size,
      'message_bias': message_bias,
      'depth': depth,
      'dropout': dropout,
      'ensemble_size': ensemble_size,
      'epochs': epochs,
      'ffn_hidden_dim': ffn_hidden_dim,
      'ffn_num_layers': ffn_num_layers,
      'final_lr': final_lr,
      'message_hidden_dim': message_hidden_dim,
      'init_lr': init_lr,
      'max_lr': max_lr,
      'no_descriptor_scaling': no_descriptor_scaling,
      'num_folds': num_folds,
      'data_seed': data_seed,
      'split_sizes': split_sizes,
      'split_type': split_type,
      'warmup_epochs': warmup_epochs,
    };
    predictColumn.name = df.columns.getUnusedName(predictColumn.name);
    df.columns.add(predictColumn);
    const modelBlob = await PackageFunctions.trainModelChemprop(df.toCsv(), predictColumn.name, parameterValues);
    const archive = await new JSZip().loadAsync(modelBlob);
    return await archive.file('blob.bin')!.async('uint8array');
  }

  @grok.decorators.func({
    name: 'Apply Chemprop',
    description: 'Runs predictions on molecules using a trained Chemprop model.',
    meta: {mlname: 'Chemprop', mlrole: 'apply'},
    outputs: [{name: 'data_out', type: 'dataframe'}],
  })
  static async applyChemprop(df: DG.DataFrame,
    @grok.decorators.param({type: 'dynamic'}) model: Uint8Array) {
    const column = await PackageFunctions.applyModelChemprop(model, df.toCsv(), df.rowCount);
    return DG.DataFrame.fromColumns([column]);
  }

  @grok.decorators.func({
    meta: {mlname: 'Chemprop', mlrole: 'isApplicable'},
    outputs: [{name: 'result', type: 'bool'}],
  })
  static async isApplicableNN(df: DG.DataFrame, predictColumn: DG.Column) {
    if (df.columns.length > 1)
      return false;
    const featureColumn = df.columns.byIndex(0);
    if (featureColumn.semType != 'Molecule')
      return false;
    if (!predictColumn.matches('numerical'))
      return false;
    return true;
  }


  @grok.decorators.func({
    meta: {mlname: 'Chemprop', mlrole: 'isInteractive', mlupdate: 'false'},
    outputs: [{name: 'result', type: 'bool'}],
  })
  // eslint-disable-next-line @typescript-eslint/no-unused-vars
  static async isInteractiveNN(df: DG.DataFrame, predictColumn: DG.Column) {
    return true;
  }

  //#endregion

  @grok.decorators.func({
    'top-menu': 'Chem | Transform | Reactions | Deprotect...',
    'requiresTableView': true,
    'name': 'Deprotect',
    'description': 'Removes drawn protecting groups / fragments from molecules',
    'editor': 'Chem:DeprotectEditor',
    'meta': {'role': 'transform'},
  })
  static async deprotect(
    @grok.decorators.param({options: {description: 'Input data table'}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule'}}) molecules: DG.Column,
    @grok.decorators.param({options: {semType: 'Molecule', initialValue: 'O=C(OCC1c2ccccc2-c2ccccc21)[*:1]'}}) fragment: string): Promise<void> {
    await addDeprotectedColumn(table, molecules, fragment);
  }

  @grok.decorators.editor({
    name: 'Deprotect Editor',
    outputs: [{name: 'result', type: 'widget'}],
  })
  static deprotectEditor(call: DG.FuncCall): DG.Widget {
    return new DeprotectEditor(call);
  }

  @grok.decorators.func({
    name: 'beautifyMols',
    description: 'Beautifies the list of molecules and returns the list of beautified molecules',
  })
  static async beautifyMols(mols: string[]): Promise<string[]> {
    // "Chemical engine": in Crux mode on the Crux workers, the RDKit pool behind them
    return await beautifyMolsByEngine(mols);
  }

  @grok.decorators.func({
    description: 'Converts the list of molecules to V3K format using OCL',
  })
  static async convertToV3KViaOCL(mols: string[]): Promise<string[]> {
    const oc = new OCLService();
    const result = await oc.molfileToV3K(mols);
    oc.terminate();
    return result;
  }

  //#region MPO

  @grok.decorators.func({
    'name': 'mpo',
    'top-menu': 'Chem | Calculate | MPO Score...',
    'requiresSemType': 'Molecule',
    'description': 'Calculates the MPO score for the column of molecules',
  })
  static async _mpo(): Promise<void> {
    const mpoDialog = new MpoProfileDialog();
    await mpoDialog.showDialog();
  }

  @grok.decorators.func({
    name: 'MPO Score',
    description: 'Computes a multi-parameter optimization (MPO) desirability score from the selected property columns.',
    meta: {vectorFunc: 'true'},
    outputs: [{name: 'result', type: 'dataframe', options: {action: 'join(df)'}}],
  })
  static mpoCalculate(
    df: DG.DataFrame,
    @grok.decorators.param({type: 'column_list'}) columns: DG.ColumnList,
    @grok.decorators.param({options: {caption: 'Score column', description: 'Name of the resulting score column, e.g. "MPO <profile name>". The desirability curves come from the desirabilityTemplate tag on each scored column, not from this name'}}) profileName: string,
    @grok.decorators.param({type: 'string', options: {initialValue: 'Average', choices: ['Average', 'Sum', 'Product', 'Geomean', 'Min', 'Max']}}) aggregation: WeightedAggregation = 'Average',
    createDesirabilityColumns: boolean = false,
    @grok.decorators.param({options: {optional: true, description: 'Add a column counting non-empty properties per row'}}) createCoverageColumn: boolean = false,
  ): DG.DataFrame | null {
    if (columns.length === 0)
      return null;
    const cols = Array.from(columns);
    const isDifferent = df.rowCount !== cols[0].length;
    const result = mpo(df, cols, profileName, aggregation, isDifferent, createDesirabilityColumns, createCoverageColumn);
    const resultColumns = collectMpoResultColumns(df, result, isDifferent);
    return resultColumns.length > 0 ? DG.DataFrame.fromColumns(resultColumns) : null;
  }

  @grok.decorators.func({
    description: 'Names of the saved MPO desirability profiles',
    outputs: [{name: 'result', type: 'list<string>'}],
  })
  static async getMpoProfileNames(): Promise<string[]> {
    return (await mpoProfileStore.load()).map((p) => p.name);
  }

  /** The property names a profile scores — what a caller has to map to columns.
   *  Exposed so a UI can build a mapping form without reaching into the MPO
   *  profile format itself. */
  @grok.decorators.func({
    description: 'Property names scored by an MPO desirability profile',
    outputs: [{name: 'result', type: 'list<string>'}],
  })
  static async getMpoProfileProperties(
    @grok.decorators.param({options: {caption: 'Profile', nullable: false, choices: 'Chem:getMpoProfileNames()'}}) profileName: string): Promise<string[]> {
    const profile = (await mpoProfileStore.ensureLoaded()).find((p) => p.name === profileName);
    return profile ? Object.keys(profile.properties ?? {}) : [];
  }

  /** The pipeline-friendly MPO entry point: `mpoCalculate` scores columns that
   *  already carry desirability tags, and `mpoTransformFunction` needs those
   *  tags as a JSON blob — neither can be driven from a profile *name*. This one
   *  loads the named profile, tags the matching columns, and scores. */
  @grok.decorators.func({
    name: 'MPO Score by Profile',
    description: 'Scores a table against a saved MPO desirability profile, adding the score column (and, optionally, one desirability column per property).',
    outputs: [{name: 'result', type: 'column'}],
    meta: {role: 'transform'},
  })
  static async mpoScoreByProfile(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({options: {caption: 'Profile', nullable: false, choices: 'Chem:getMpoProfileNames()', description: 'One of the profiles saved in the MPO Profiles app'}}) profileName: string,
    // Braces and semicolons must stay OUT of a description — the annotation
    // parser ends the options block at the first `}`.
    @grok.decorators.param({options: {caption: 'Column mapping', description: 'JSON object mapping each profile property to a column of this table. Properties left out fall back to a column of the same name.'}}) columnMapping: string = '',
    @grok.decorators.param({type: 'string', options: {caption: 'Aggregation', nullable: false, initialValue: 'Average', choices: ['Average', 'Sum', 'Product', 'Geomean', 'Min', 'Max']}}) aggregation: WeightedAggregation = 'Average',
    @grok.decorators.param({options: {caption: 'Per-property columns', description: 'Also add one desirability column per scored property'}}) createDesirabilityColumns: boolean = false,
  ): Promise<DG.Column | null> {
    const profiles = await mpoProfileStore.ensureLoaded();
    const profile = profiles.find((p) => p.name === profileName);
    if (!profile)
      throw new Error(`MPO profile "${profileName}" not found. Available: ${profiles.map((p) => p.name).join(', ')}`);

    // `computeMpo` maps property → column name, falling back to the property
    // name itself for anything unmapped — so an empty mapping keeps the old
    // same-name behaviour.
    let mapping: Record<string, string | null> = {};
    if (columnMapping && columnMapping.trim().length > 0) {
      try {
        mapping = JSON.parse(columnMapping);
      } catch (e) {
        throw new Error(`MPO Score by Profile: column mapping is not valid JSON — ${e}`);
      }
    }

    // Every scored property must resolve to a real column. `computeMpo` merely
    // WARNS about the ones it can't find and scores over the rest — which
    // yields a plausible-looking number computed from fewer properties than
    // asked for. Refuse instead.
    const unresolved = Object.keys(profile.properties ?? {})
      .filter((prop) => table.col(mapping[prop] ?? prop) === null);
    if (unresolved.length > 0) {
      throw new Error(
        `MPO Score by Profile: profile "${profileName}" scores ${unresolved.join(', ')}, ` +
        `but ${unresolved.length === 1 ? 'that property has' : 'those properties have'} no column in ` +
        `"${table.name}". Map each one to a column of this table.`);
    }

    const added = await computeMpo(table, profile, mapping, aggregation, false, true, createDesirabilityColumns);
    return added.length > 0 ? table.col(added[0]) : null;
  }

  @grok.decorators.func({
    meta: {role: 'transform'},
    outputs: [{name: 'result', type: 'list<column>'}],
  })
  static mpoTransformFunction(
    df: DG.DataFrame,
    profileName: string,
    @grok.decorators.param({type: 'string'}) aggregation: WeightedAggregation,
    @grok.decorators.param({type: 'string'}) currentProperties: string,
    silent: boolean = false,
  ): DG.Column[] {
    const parsedProperties: Record<string, PropertyDesirability> = JSON.parse(currentProperties);
    return applyDesirabilityTags(df, parsedProperties, silent);
  }

  @grok.decorators.fileViewer({
    fileViewer: 'json',
    fileViewerCheck: 'Chem:checkJsonMpoProfile',
  })
  static mpoProfileEditor(file: DG.FileInfo): DG.View {
    const view = DG.View.create();
    const saveButton = ui.bigButton('SAVE', () => { });
    saveButton.style.display = 'none';
    view.name = file.name;
    view.setRibbonPanels([[saveButton]]);

    file.readAsString().then((s) => {
      const mpoEditor = new MpoProfileEditor(undefined, true);
      mpoEditor.setProfile(JSON.parse(s));
      view.append(mpoEditor.root);

      mpoEditor.onChanged.subscribe((_) => saveButton.style.display = 'initial');
      saveButton.onclick = () => {
        grok.dapi.files.writeAsText(file, JSON.stringify(mpoEditor.getProfile()));
        saveButton.style.display = 'none';
      };
    });

    return view;
  }

  @grok.decorators.func({
    outputs: [{name: 'result', type: 'bool'}],
  })
  static checkJsonMpoProfile(content: string) {
    // every JSON file previewed or opened comes through here: no parse unless the profile type is there
    if (!content.includes(DESIRABILITY_PROFILE_TYPE))
      return false;
    try {
      return isDesirabilityProfile(JSON.parse(content));
    } catch (_) {
      return false;
    }
  }

  //#endregion

  @grok.decorators.panel({
    name: 'Chemistry | Mixture',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async mixtureWidget(
    @grok.decorators.param({type: 'string', options: {semType: 'ChemicalMixture'}}) mixture: string): Promise<DG.Widget> {
    return await createMixtureWidget(mixture);
  }

  @grok.decorators.panel({
    name: 'Chemistry | MixtureTree',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async mixtureTreeWidget(
    @grok.decorators.param({options: {semType: 'ChemicalMixture'}}) mixture: string): Promise<DG.Widget> {
    return createMixtureTreeWidget(mixture);
  }

  @grok.decorators.func({
    'name': 'Chemical Properties',
    'description': 'Dynamically discovers and executes tagged biochemical calculators',
    'top-menu': 'Chem | Calculate | Chemical Properties...',
    'requiresSemType': 'Molecule',
  })
  static async biochemPropsWidget(): Promise<void> {
    await biochemicalPropertiesDialog();
  }

  @grok.decorators.func({
    description: 'Saves a DesirabilityProfile JSON as an MPO profile. Returns the profile id.',
    outputs: [{name: 'id', type: 'string'}],
  })
  static async saveMpoProfile(profileJson: string): Promise<string> {
    const parsed = parseMpoProfile(profileJson);
    if ('error' in parsed)
      throw new Error(parsed.error);
    const saved = await mpoProfileStore.save(parsed.profile);
    return saved.id;
  }

  @grok.decorators.func({
    description: 'Grants all users access to MPO profiles and seeds every profile in the System:AppData/Chem/mpo folder - the shipped defaults plus any profiles saved there by the old file-based storage. Idempotent - safe to run repeatedly.',
    outputs: [{name: 'result', type: 'string'}],
  })
  static async seedMpoProfiles(): Promise<string> {
    return mpoProfileStore.seedDefaults();
  }

  @grok.decorators.app({
    'name': 'MPO profiles',
    'meta': {browsePath: 'Chem', icon: 'images/mpo.png'},
  })
  static async mpoProfilesApp(
    @grok.decorators.param({options: {metaUrl: true, optional: true}}) path?: string,
  ): Promise<DG.View> {
    const url = new URL(window.location.href);
    const params = url.searchParams;

    const hasPath = path != null;

    if (hasPath && url.pathname.endsWith('/create-profile')) {
      const view = new MpoProfileCreateView();
      return view.tableView!;
    }

    const profileId = params.get('profileId');
    const profiles = await mpoProfileStore.ensureLoaded();
    if (hasPath && profileId) {
      const profile = profiles.find((p) => p.name === decodeURIComponent(profileId));
      const view = new MpoProfileCreateView(profile, false);
      return view.view;
    }

    const infoView = new MpoProfilesView();
    await infoView.render();
    return infoView.view;
  }

  @grok.decorators.app({
    'name': 'Reaction Enumerator',
    'description': 'Forward-reaction library enumeration over building blocks and SMARTS templates.',
    'meta': {browsePath: 'Chem | Reactions', icon: 'images/reaction-enumerator.png'},
  })
  static async reactionEnumeratorApp(): Promise<DG.ViewBase> {
    const {buildEnumeratorView} = await import('./utils/reaction-enumeration/enumerator-app');
    return buildEnumeratorView();
  }

  // "Reaction Sketcher", not "Reactions": it sits in Chem's Reactions folder of Apps, where it read Reactions |
  // Reactions; its function stays reactionsApp
  @grok.decorators.app({
    'name': 'Reaction Sketcher',
    'description': 'Draws, edits and exports reactions and multi-step routes',
    'meta': {browsePath: 'Chem | Reactions', icon: 'images/reaction-sketcher.png'},
  })
  static async reactionsApp(): Promise<DG.ViewBase> {
    const {reactionsAppView} = await import('./utils/reactions/reactions-app');
    return reactionsAppView();
  }

  // Apps | Chem | Sketcher (utils/sketcher-app/sketcher-app.ts): the Crux sketcher filling its view, the context panel
  // showing the drawing; `/apps/Chem/Sketcher?smiles=...` opens it on a molecule (core's routing hands an app its URL's
  // parameters by name), and every change of the drawing writes the link back through the view's path
  @grok.decorators.app({
    'name': 'Sketcher',
    'description': 'Draws a molecule or a query in the Crux sketcher; the page address is a link to the drawing',
    'meta': {browsePath: 'Chem', icon: 'images/sketcher.png'},
  })
  static async sketcherApp(
    @grok.decorators.param({options: {optional: true, description: 'The molecule to open (SMILES, CXSMILES or ' +
      'SMARTS, the parameter of the app\'s link), or none for the example'}}) smiles?: string,
  ): Promise<DG.ViewBase> {
    const {sketcherAppView} = await import('./utils/sketcher-app/sketcher-app');
    return sketcherAppView(smiles);
  }

  @grok.decorators.func()
  static async mpoProfilesAppTreeBrowser(
    @grok.decorators.param({type: 'dynamic'}) treeNode: DG.TreeViewGroup,
    @grok.decorators.param({type: 'view'}) _browseView: any,
  ) {
    let openedView: DG.ViewBase | null = null;

    const refresh = async () => {
      treeNode.items.forEach((item) => item.remove());

      const profiles = await mpoProfileStore.ensureLoaded();
      for (const profile of profiles) {
        const item = treeNode.item(profile.name);

        item.onSelected.subscribe(() => {
          if (MpoProfileCreateView.focusOpenEditor(profile.id))
            return;
          openedView?.close();
          const editView = new MpoProfileCreateView(profile, false);
          openedView = editView.view;
          grok.shell.addPreview(editView.view);
          editView.setupBreadcrumbs();
        });

        item.captionLabel.addEventListener('contextmenu', (ev) => {
          ev.stopImmediatePropagation();
          ev.preventDefault();
          const menu = DG.Menu.popup();
          menu.item('Clone', () => MpoProfileHandler.clone(profile));
          menu.item('Delete', () => MpoProfileHandler.delete(profile));
          menu.show({x: ev.clientX, y: ev.clientY, causedBy: ev});
        });
      }
    };

    await refresh();

    mpoTreeBrowserSub?.unsubscribe();
    mpoTreeBrowserSub = grok.events.onCustomEvent(MPO_PROFILE_CHANGED_EVENT).subscribe(async () => {
      await refresh();
    });
  }

  @grok.decorators.func({
    topMenu: 'Chem | Transform | Reactions | Remove Water and Salts...',
    name: 'Remove Water and Salts',
    description: 'Removes water and salts from the list of molecules',
    outputs: [{name: 'result', type: 'column', options: {semType: 'Molecule'}}],
  })
  static async removeWaterAndSaltsTopMenu(
    @grok.decorators.param({options: {nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule', nullable: false}}) molecules: DG.Column) {
    const res = await removeWaterAndSalts(molecules.toList());
    const col = table.columns.getOrCreate(`Desalted(${molecules.name})`, DG.TYPE.STRING);
    col.semType = DG.SEMTYPE.MOLECULE;
    col.init((i) => res[i]);
  }

  @grok.decorators.func({
    topMenu: 'Chem | Transform | Reactions | Transformation...',
    requiresSemType: 'Molecule',
    name: 'Run Reaction',
    description: 'Runs reaction based on the reaction SMARTS and list of reactants',
  })
  static async transformationReactionsTopMenu(): Promise<void> {
    transformationReactionsUI(grok.shell.t, null);
  }

  /** The non-interactive twin of the `Transformation...` dialog above: applies a
   *  one-reactant reaction SMARTS to every molecule in a column. */
  @grok.decorators.func({
    name: 'Apply Reaction',
    description: 'Applies a one-component reaction SMARTS to each molecule in a column, returning the products.',
    outputs: [{name: 'result', type: 'column'}],
    meta: {role: 'transform'},
  })
  static async applyReaction(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({options: {semType: 'ChemicalReaction', caption: 'Reaction', nullable: false, description: 'Reaction SMARTS with exactly one reactant'}}) reaction: string,
    @grok.decorators.param({options: {caption: 'Desalt', initialValue: 'true', description: 'Strip water and salts from each reactant first'}}) removeSaltsAndWater: boolean = true,
  ): Promise<DG.Column> {
    const res = await runTransformationReaction(reaction, molecules.toList(), {removeSaltsAndWater, showInfo: true});
    const col = DG.Column.string(
      table.columns.getUnusedName(`Product(${molecules.name})`), table.rowCount)
      .init((i) => res.products[i] ?? '');
    col.semType = DG.SEMTYPE.MOLECULE;
    table.columns.add(col);
    return col;
  }

  /** The write half of `importSdf` — `saveAsSdf` is a zero-argument file
   *  exporter reading `grok.shell.t`, so nothing could produce SDF text from a
   *  pipeline. */
  @grok.decorators.func({
    name: 'To SDF',
    description: 'Serializes a table to SDF text, using the given column as the structure record and the remaining columns as data fields.',
    outputs: [{name: 'result', type: 'string'}],
  })
  static async toSdf(
    @grok.decorators.param({options: {caption: 'Table', nullable: false}}) table: DG.DataFrame,
    @grok.decorators.param({options: {semType: 'Molecule', caption: 'Molecules', nullable: false}}) molecules: DG.Column,
    // Literal strings, not `DG.chem.Notation.*` — the func generator can only
    // read literals, and emits `choices: ["dynamic","dynamic"]` for enum refs.
    @grok.decorators.param({type: 'string', options: {caption: 'Notation', nullable: true, choices: ['molblock', 'v3Kmolblock'], description: 'Leave empty to keep existing molblocks as they are'}}) molBlockFormat?: string,
  ): Promise<string> {
    return await getSdfString(table, molecules, {
      molBlockFormat: (molBlockFormat || undefined) as DG.chem.Notation | undefined,
      selectedColumnsOnly: false, visibleColumnsOnly: false, filteredRowsOnly: false, selectedRowsOnly: false,
    });
  }

  @grok.decorators.func({
    topMenu: 'Chem | Transform | Reactions | Two-Component Reaction...',
    requiresSemType: 'Molecule',
    name: 'Two-Component Reaction',
    description: 'Runs a reaction between molecules from two columns',
  })
  static async twoComponentReactionTopMenu(): Promise<void> {
    twoComponentReactionUI(grok.shell.t);
  }

  @grok.decorators.func({
    name: 'Transformation Reactions',
    meta: {browsePath: 'Chem | Reactions', role: 'app', icon: 'images/transformation-reactions.png'},
    tags: ['app'],
    result: {name: 'result', type: 'view'},
  })
  static async transformationReactionsApp(@grok.decorators.param({options: {metaUrl: true, optional: true}}) _path?: string): Promise<DG.ViewBase> {
    return await transformationReactionsView(grok.shell.tables[0]);
  }

  @grok.decorators.func({
    name: 'Two-Component Reactions',
    meta: {browsePath: 'Chem | Reactions', role: 'app', icon: 'images/two-component-reactions.png'},
    tags: ['app'],
    result: {name: 'result', type: 'view'},
  })
  static async twoComponentReactionsApp(@grok.decorators.param({options: {metaUrl: true, optional: true}}) _path?: string): Promise<DG.ViewBase> {
    return await twoComponentReactionsView(grok.shell.tables[0]);
  }

  @grok.decorators.panel({
    name: 'Chemistry | MPO',
    meta: {role: 'widgets', domain: 'chem'},
  })
  static async mpoWidget(
    @grok.decorators.param({name: 'smiles', options: {semType: 'Molecule'}})
      semValue: DG.SemanticValue,
  ): Promise<DG.Widget<any>> {
    const container = ui.divV([]);
    const resultDiv = ui.div();
    const loader = ui.loader();
    resultDiv.appendChild(loader);

    const dataFrame = semValue.cell?.dataFrame ?? grok.shell.t;
    const profiles = await mpoProfileStore.load();
    const suitableProfiles = findSuitableProfiles(dataFrame, profiles);

    if (suitableProfiles.length === 0) {
      container.appendChild(ui.divText('No suitable profiles available.'));
      const createButton = ui.button('Manage Profiles', async () => {
        const profilesView = new MpoProfilesView();
        await profilesView.show();
      });
      container.appendChild(createButton);

      return DG.Widget.fromRoot(container);
    }

    const profileInput = ui.input.choice('Profile', {
      items: suitableProfiles.map((p) => p.name),
      value: suitableProfiles[0].name,
      onValueChanged: () => calculateMpo(),
    });

    const aggregationInput = ui.input.choice('Aggregation', {
      items: WEIGHTED_AGGREGATIONS_LIST,
      nullable: false,
      onValueChanged: () => calculateMpo(),
    });

    function calculateMpo() {
      if (!profileInput.value)
        return;

      const selected = suitableProfiles.find((p) => p.name === profileInput.value);
      if (!selected)
        return;

      ui.empty(resultDiv);
      resultDiv.appendChild(loader);

      const columns: DG.Column[] = [];

      for (const propertyName in selected.properties) {
        const column = dataFrame.columns.byName(propertyName);
        if (!column)
          continue;

        columns.push(column);

        const newTagValue = JSON.stringify(selected.properties[propertyName]);
        const existingTagValue = column.getTag('desirabilityTemplate');
        if (existingTagValue !== newTagValue)
          column.setTag('desirabilityTemplate', newTagValue);
      }

      const scoreResult = mpo(
        dataFrame,
        columns,
        getMpoScoreColumnName(selected.name),
        aggregationInput.value as WeightedAggregation,
      );

      ui.empty(resultDiv);

      const rowIdx = semValue.cell?.rowIndex ?? dataFrame.currentRowIdx;
      const mpoValue = rowIdx >= 0 ? scoreResult.scoreColumn.get(rowIdx) : null;
      const valueHost = ui.divH([], {style: {position: 'relative', alignItems: 'center'}});

      const addColumnIcon = ui.iconFA(
        'plus',
        () => {
          const result = mpo(
            dataFrame,
            columns,
            getMpoScoreColumnName(selected.name),
            aggregationInput.value as WeightedAggregation,
          );
          if (!dataFrame.col(result.scoreColumn.name))
            dataFrame.columns.add(result.scoreColumn);
        },
        'Add MPO score as a column',
      );

      ui.tools.setHoverVisibility(valueHost, [addColumnIcon]);
      $(addColumnIcon).css('color', '#2083d5').css('margin-right', '4px');

      valueHost.appendChild(addColumnIcon);
      valueHost.appendChild(ui.divText(mpoValue != null ? mpoValue.toFixed(2) : 'N/A'));

      const table = ui.tableFromMap({'MPO Score': valueHost});
      resultDiv.appendChild(table);
    }

    container.appendChild(ui.divV([profileInput.root, aggregationInput.root, resultDiv]));

    calculateMpo();
    return DG.Widget.fromRoot(container);
  }

  //#region Chem's Python scripts in Crux mode (python-free.ts): the scripts' names (a method's name is its function's
  // name, which Flow's allowlist and saved flows match case-sensitively), inputs, outputs and tags; the scripts, named in
  // PYTHON_SCRIPTS, are the RDKit side

  @grok.decorators.func({
    'name': 'Curate',
    'description': 'Standardizes the dataset',
    'top-menu': 'Chem | Transform | Curate...',
    'meta': {domain: 'chem'},
    'outputs': [{name: 'curated', type: 'dataframe',
      options: {action: 'join(data)', semType: 'Molecule', description: 'Molecules, in SMILES format'}}],
  })
  static async Curate(
    @grok.decorators.param({options: {nullable: false, description: 'Input data table'}}) data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', semType: 'Molecule', nullable: false}}) molecules: DG.Column,
    @grok.decorators.param({options: {initialValue: 'false', description: 'Write the result as a Kekule SMILES instead of an aromatic one'}}) kekulization: boolean = false,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Apply RDKit functional-group normalization'}}) normalization: boolean = true,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Move protons to the strongest acidic sites'}}) reionization: boolean = true,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Neutralize formal charges where possible'}}) neutralization: boolean = true,
    @grok.decorators.param({options: {initialValue: 'false', description: 'Canonicalize the tautomer — slow, and opinionated'}}) tautomerization: boolean = false,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Keep only the largest fragment, dropping salts and solvents'}}) mainFragment: boolean = true,
  ): Promise<DG.DataFrame> {
    return pythonFree.curate(data, molecules,
      {kekulization, normalization, reionization, neutralization, tautomerization, mainFragment});
  }

  @grok.decorators.func({
    'name': 'Mutate',
    'description': 'Generates the new dataset based on the given structure. Generated table has a column named \'mutations\' with mutated structures.',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/mutate',
    'top-menu': 'Chem | Transform | Mutate...',
    'meta': {domain: 'chem'},
    'outputs': [{name: 'mutations', type: 'dataframe', options: {semType: 'Molecule'}}],
  })
  static async Mutate(
    @grok.decorators.param({options: {semType: 'Molecule', initialValue: '\'CN1C(CC(O)C1=O)C1=CN=CC=C1\''}}) molecule: string = 'CN1C(CC(O)C1=O)C1=CN=CC=C1',
    @grok.decorators.param({type: 'int', options: {initialValue: '1', description: 'Number of mutation steps'}}) steps: number = 1,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Randomize mutations'}}) randomize: boolean = true,
    @grok.decorators.param({type: 'int', options: {initialValue: '100', description: 'Maximum random results to calculate'}}) maxRandomResults: number = 100,
  ): Promise<DG.DataFrame> {
    return pythonFree.mutate(molecule, steps, randomize, maxRandomResults);
  }

  @grok.decorators.func({
    'name': 'Generate Conformers',
    'description': 'Generates multiple conformers for a molecule using RDKit (in Crux mode on Crux)',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/conformers',
    'top-menu': 'Chem | Calculate | Generate Conformers...',
    'meta': {domain: 'chem'},
    'outputs': [{name: 'conformers', type: 'dataframe'}],
  })
  static async GenerateConformers(
    @grok.decorators.param({options: {semType: 'Molecule', initialValue: '\'CCCC\''}}) molecule: string = 'CCCC',
    @grok.decorators.param({type: 'int', options: {initialValue: '50', caption: 'Num conformers', description: 'Number of conformers to generate'}}) num_conformers: number = 50,
    @grok.decorators.param({options: {initialValue: 'true', description: 'Optimize with MMFF94 force field'}}) optimize: boolean = true,
    @grok.decorators.param({type: 'double', options: {initialValue: '0.1', caption: 'RMS threshold', description: 'RMS threshold for conformer pruning - LOWER for butane'}}) rms_threshold: number = 0.1,
    @grok.decorators.param({type: 'int', options: {initialValue: '5000', caption: 'Max attempts', description: 'Maximum generation attempts'}}) max_attempts: number = 5000,
    @grok.decorators.param({type: 'int', options: {initialValue: '42', caption: 'Random seed', description: 'Random seed for reproducibility'}}) random_seed: number = 42,
  ): Promise<DG.DataFrame> {
    return pythonFree.generateConformers(molecule, num_conformers, optimize, rms_threshold, max_attempts, random_seed);
  }

  @grok.decorators.panel({
    'name': 'Chemistry | Gasteiger Partial Charges',
    'description': 'The Gasteiger partial charges, drawn as a similarity map',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/gasteiger-charges',
    'meta': {domain: 'chem'},
  })
  // one input, as Chem's other panels (with the script's `contours` input too the context panel did not offer it): the
  // contour lines are under the panel's settings icon
  static gasteigerPartialChargesPanel(
    @grok.decorators.param({options: {semType: 'Molecule', description: 'Molecule, in SMILES format'}}) mol: string,
  ): DG.Widget {
    return pythonFree.gasteigerWidget(mol, 10);
  }

  @grok.decorators.func({
    'name': 'Butina Molecules Clustering',
    'description': 'Implementation of the clustering algorithm published in: Butina JCICS 39 747-750 (1999)',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/butina-cluster',
    'top-menu': 'Chem | Analyze | Butina Cluster...',
    'meta': {domain: 'chem', vectorFunc: 'true'},
    'outputs': [{name: 'clusters', type: 'dataframe', options: {action: 'join(data)', description: 'Clusters'}}],
  })
  static async ButinaMoleculesClustering(
    @grok.decorators.param({options: {nullable: false, description: 'Input data table'}}) data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule', nullable: false, description: 'Molecules, in SMILES and MolBlock format'}}) molecules: DG.Column,
    @grok.decorators.param({type: 'double', options: {initialValue: '0.4', min: '0', max: '1', description: 'Tanimoto distance cutoff for clustering (0-1)'}}) distanceCutoff: number = 0.4,
  ): Promise<DG.DataFrame> {
    return pythonFree.butinaCluster(data, molecules, distanceCutoff);
  }

  @grok.decorators.func({
    'name': 'inchiToMol',
    'meta': {role: 'converter', inputRegexp: '(InChI\\=.+)'},
    'outputs': [{name: 'smiles', type: 'string', options: {semType: 'Molecule'}}],
  })
  static async InchiToMol(id: string): Promise<string> {
    return pythonFree.inchiToMol(id);
  }

  @grok.decorators.func({
    'name': 'Calculate logP',
    'description': 'Calculates the octanol-water partition coefficient (logP) using RDKit\'s Crippen method.',
    'meta': {'function_family': 'biochem-calculator', 'timeout': '900000', 'role': 'transform',
      'method_info.author': 'RDKit Team', 'method_info.year': '2024', 'method_info.package': 'rdkit-base',
      'method_info.github': 'https://github.com/rdkit/rdkit',
      'method_info.crux_author': 'RDKit\'s Crippen logP, calculated by Crux',
      'method_info.crux_github': 'https://github.com/rdkit/rdkit'},
    'outputs': [{name: 'result', type: 'dataframe', options: {action: 'join(table)'}}],
  })
  static async CalculateLogP(
    table: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {semType: 'Molecule'}}) molecules: DG.Column,
  ): Promise<DG.DataFrame> {
    return pythonFree.calculateLogP(table, molecules);
  }

  @grok.decorators.func({
    'name': 'Murcko Scaffolds',
    'description': 'Generation of Murcko scaffolds from a molecule',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/murcko-scaffolds',
    'meta': {domain: 'chem'},
    'outputs': [{name: 'scaffolds', type: 'dataframe',
      options: {action: 'join(data)', semType: 'Molecule', description: 'Murcko scaffolds, in SMILES format'}}],
  })
  static async MurckoScaffolds(
    @grok.decorators.param({options: {nullable: false, description: 'Input data table'}}) data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', semType: 'Molecule', nullable: false, description: 'Molecules, in SMILES format'}}) smiles: DG.Column,
  ): Promise<DG.DataFrame> {
    return pythonFree.murckoScaffolds(data, smiles);
  }

  @grok.decorators.func({
    'name': 'Filter by Catalogs',
    'description': 'Finds undesireable molecules based on various criteria',
    'help-url': 'https://datagrok.ai/help/domains/chem/functions/filter-catalogs',
    'meta': {domain: 'chem'},
    'outputs': [{name: 'filter', type: 'dataframe', options: {action: 'join(data)', description: 'Column with filter matches'}}],
  })
  static async FilterByCatalogs(
    @grok.decorators.param({options: {description: 'Input data table'}}) data: DG.DataFrame,
    @grok.decorators.param({type: 'column', options: {type: 'categorical', semType: 'Molecule', description: 'Molecules in SMILES format'}}) smiles: DG.Column,
    // python-free.ts FILTER_CATALOGS
    @grok.decorators.param({type: 'string', options: {choices: ['BRENK', 'NIH', 'PAINS_A', 'PAINS_B', 'PAINS_C', 'ZINC'], initialValue: 'BRENK'}}) catalog: string = 'BRENK',
  ): Promise<DG.DataFrame> {
    return pythonFree.filterByCatalogs(data, smiles, catalog);
  }

  //#endregion
}
