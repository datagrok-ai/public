/* eslint-disable max-len */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import $ from 'cash-dom';
import * as rxjs from 'rxjs';
import {debounce as debounceEvent, tap} from 'rxjs/operators';
import * as C from '../utils/constants';
import {COLUMN_NAME} from '../utils/constants';
import * as CR from '../utils/cell-renderer';
import {PeptidesModel, VIEWER_TYPE} from '../model';
import wu from 'wu';
import * as type from '../utils/types';
import {MutationCliffs, PeptidesSettings, SelectionItem} from '../utils/types';
import {
  AggregationColumns,
  getAggregatedColName,
  getAggregatedColumnValuesFromDf,
  getAggregatedValue,
  MonomerPositionStats,
  PositionStats,
  StatsItem,
} from '../utils/statistics';
import {showTooltip} from '../utils/tooltips';
import {calculateCliffsStatistics, calculateMonomerPositionStatistics, findMutations, MutationCliffsOptions} from '../utils/algorithms';
import {
  dartLike,
  debounce,
  extractColInfo,
  getTotalAggColumns,
  initSelection,
  isApplicableDataframe,
  isSelectionEmpty,
  modifySelection,
  scaleActivity,
} from '../utils/misc';
import {splitAlignedSequences} from '@datagrok-libraries/bio/src/utils/splitter';
import {LogoSummaryTable} from './logo-summary';
import {TAGS as bioTAGS, MONOMER_CANONICALIZER_FUNC_TAG} from '@datagrok-libraries/bio/src/utils/macromolecule/consts';
import {ALPHABET} from '@datagrok-libraries/bio/src/utils/macromolecule';
import {getMonomerLibHelper} from '@datagrok-libraries/bio/src/types/monomer-library';
import {PolymerTypes} from '@datagrok-libraries/bio/src/helm/consts';
import {PeptideUtils} from '../peptideUtils';
import {StringDictionary} from '@datagrok-libraries/utils/src/type-declarations';
import {SeqTemps} from '@datagrok-libraries/bio/src/utils/macromolecule/seq-handler';
import {getSeparator} from '../utils/misc';
import {sarViewerStatus} from './sar-viewer-status';

export enum SELECTION_MODE {
  MUTATION_CLIFFS = 'Mutation Cliffs',
  INVARIANT_MAP = 'Invariant Map',
}

export enum SAR_PROPERTIES {
  SEQUENCE = 'sequence',
  ACTIVITY = 'activity',
  ACTIVITY_SCALING = 'activityScaling',
  TARGET = 'target',
  TARGET_CATEGORY = 'targetCategory',
  MIN_ACTIVITY_DELTA = 'minActivityDelta',
  MAX_MUTATIONS = 'maxMutations',
  COLUMNS = 'columns',
  AGGREGATION = 'aggregation',
  ACTIVITY_TARGET = 'activityTarget',
  VALUE_INVARIANT_MAP = 'value',
  AGGREGATION_INVARIANT_MAP_VALUE = 'valueAggregation',
  DATA_SOURCE = 'dataSource',
}

export enum MONOMER_POSITION_PROPERTIES {
  COLOR = 'color',
  COLOR_AGGREGATION = 'colorAggregation',
  CUSTOM_COLOR_RANGE = 'customColorRange',
  MIN_COLOR_VALUE = 'minColorValue',
  MAX_COLOR_VALUE = 'maxColorValue',
  LOWER_BOUND_COLOR = 'lowerBoundColor',
  MIDDLE_COLOR = 'middleColor',
  UPPER_BOUND_COLOR = 'upperBoundColor',
  LOG_SCALE_COLOR = 'logScaleColor',
  SHOW_FILTER_CONTROLS = 'showFilterControls',
  SHOW_TOTAL_COUNT_COLUMN = 'showTotalCountColumn',
}

export enum PROPERTY_CATEGORIES {
  GENERAL = 'General',
  INVARIANT_MAP = 'Invariant Map',
  MUTATION_CLIFFS = 'Mutation Cliffs',
  AGGREGATION = 'Aggregation',
}

const MUTATION_CLIFFS_CELL_WIDTH = 40;
const AAR_CELL_WIDTH = 40;

export interface ISARViewer {
  sequenceColumnName: string;
  activityColumnName: string;
  activityScaling: C.SCALING_METHODS;
  minActivityDelta: number;
  maxMutations: number;
  activityTarget: C.ACTIVITY_TARGET;
}

/** Abstract class for MonomerPosition and MostPotentResidues viewers. */

export abstract class SARViewer extends DG.JsViewer implements ISARViewer {
  abstract get name(): string;
  keyPressed: boolean = false;
  sequenceColumnName: string;
  activityColumnName: string;
  activityScaling: C.SCALING_METHODS;
  columns: string[];
  aggregation: string;
  targetColumnName: string;
  minActivityDelta: number;
  maxMutations: number;
  _scaledActivityColumn: DG.Column | null = null;
  doRender: boolean = true;
  activityTarget: C.ACTIVITY_TARGET;
  valueColumnName: string;
  valueAggregation: DG.AGG;
  dataSource: 'All' | 'Filtered' = 'Filtered';

  mutationCliffsDebouncer: (
    activityArray: type.RawData, monomerInfoArray: type.RawColumn[], options?: MutationCliffsOptions
    ) => Promise<type.MutationCliffs>;

  /** Sets common properties for inheritor viewers. */
  protected constructor() {
    super();
    // General properties
    this.sequenceColumnName = this.column(SAR_PROPERTIES.SEQUENCE,
      {category: PROPERTY_CATEGORIES.GENERAL, semType: DG.SEMTYPE.MACROMOLECULE, nullable: false});
    this.dataSource = this.string(SAR_PROPERTIES.DATA_SOURCE, 'Filtered', {category: PROPERTY_CATEGORIES.GENERAL, choices: ['All', 'Filtered'], nullable: false,
      description: 'Data source for calculations and rendering. Can be set to whole data set or filtered data only.',
    }) as 'All' | 'Filtered';

    this.activityColumnName = this.column(SAR_PROPERTIES.ACTIVITY,
      {category: PROPERTY_CATEGORIES.GENERAL, nullable: false, columnTypeFilter: 'numerical'});
    this.activityScaling = this.string(SAR_PROPERTIES.ACTIVITY_SCALING, C.SCALING_METHODS.NONE,
      {category: PROPERTY_CATEGORIES.GENERAL, choices: Object.values(C.SCALING_METHODS), nullable: false},
    ) as C.SCALING_METHODS;
    this.activityTarget = this.string(SAR_PROPERTIES.ACTIVITY_TARGET, C.ACTIVITY_TARGET.HIGH,
      {category: PROPERTY_CATEGORIES.GENERAL, choices: Object.values(C.ACTIVITY_TARGET), nullable: false},
    ) as C.ACTIVITY_TARGET;
    // Mutation Cliffs/invariant map properties
    this.targetColumnName = this.column(SAR_PROPERTIES.TARGET, {
      category: PROPERTY_CATEGORIES.GENERAL, nullable: true, columnTypeFilter: 'categorical', userEditable: false}); // not userEditable to account for reverse compatibility
    this.minActivityDelta = this.float(SAR_PROPERTIES.MIN_ACTIVITY_DELTA, 0,
      {category: PROPERTY_CATEGORIES.MUTATION_CLIFFS, min: 0, max: 100});
    this.maxMutations = this.int(SAR_PROPERTIES.MAX_MUTATIONS, 1,
      {category: PROPERTY_CATEGORIES.MUTATION_CLIFFS, min: 1, max: 20});
    this.columns = this.columnList(SAR_PROPERTIES.COLUMNS, [], {category: PROPERTY_CATEGORIES.AGGREGATION});
    this.aggregation = this.string(SAR_PROPERTIES.AGGREGATION, DG.AGG.AVG,
      {category: PROPERTY_CATEGORIES.AGGREGATION, choices: C.AGGREGATION_TYPES});
    this.valueColumnName = this.column(SAR_PROPERTIES.VALUE_INVARIANT_MAP, {category: PROPERTY_CATEGORIES.INVARIANT_MAP, userEditable: true,
      nullable: false, columnTypeFilter: 'numerical'});
    this.valueAggregation = this.string(SAR_PROPERTIES.AGGREGATION_INVARIANT_MAP_VALUE, DG.AGG.TOTAL_COUNT, {
      category: PROPERTY_CATEGORIES.INVARIANT_MAP, choices: C.AGGREGATION_TYPES, userEditable: true, nullable: false}) as DG.AGG;

    this.mutationCliffsDebouncer = debounce(
      async (activityArray: type.RawData, monomerInfoArray: type.RawColumn[], options?: MutationCliffsOptions) => {
        this._cliffsRunning++;
        try {
          return await findMutations(activityArray, monomerInfoArray, options);
        } finally {
          this._cliffsRunning--;
        }
      });

    // this.targetCategoryInput = ui.input.choice('Category', {value: null, items: [], nullable: true,
    //   onValueChanged: () => {
    //     this._mutationCliffs = null;
    //     this._mutationCliffStats = null;
    //     this._mutationCliffsSelection = null;
    //     this._invariantMapSelection = null;
    //     this.doRender = false;
    //     this._monomerPositionStats = null;
    //     this.positionColumns?.forEach((col) => {
    //       col.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = null;
    //     });
    //     if (this.sequenceColumnName && this.activityColumnName)
    //       this.calculateMutationCliffs().then((mc) => {this.mutationCliffs = mc.cliffs; this.cliffStats = mc.cliffStats;});
    //     this.viewerGrid.invalidate();
    //   },
    // });
    // this.targetCategoryInput.root.style.display = 'none';
    // this.targetCategoryInput.root.style.maxWidth = '50%';
    // this.targetCategoryInput.root.style.marginLeft = '8px'
    this.root.classList.add('peptides-viewer-show-title');
  }

  _viewerGrid: DG.Grid | null = null;
  private _gridSubscriptions: rxjs.Subscription[] = [];
  protected _onRendered = new rxjs.Subject<void>();
  private _cliffsGeneration = 0;
  private _cliffsPending = false;
  private _cliffsRunning = 0;
  private _filterPending = false;
  private _cellPending = false;
  private _repaintTimer: ReturnType<typeof setTimeout> | null = null;

  get onRendered(): rxjs.Observable<void> { return this._onRendered; }

  get isRenderPending(): boolean {
    return this._cliffsPending || this._cliffsRunning > 0 || this._filterPending || this._cellPending || this._repaintTimer !== null ||
      (this._viewerGrid?.isRenderPending ?? false);
  }

  get immediateRendering(): boolean { return super.immediateRendering; }

  set immediateRendering(value: boolean) {
    super.immediateRendering = value;
    if (this._viewerGrid)
      this._viewerGrid.immediateRendering = value;
  }

  getWidgetStatus(): DG.IWidgetStatus { return sarViewerStatus(this); }

  protected onCurrentGridCellChanged(grid: DG.Grid, action: (cell: DG.GridCell) => void): void {
    this._gridSubscriptions.push(grid.onCurrentCellChanged.pipe(
      tap(() => this._cellPending = true),
      debounceEvent(() => rxjs.timer(this.immediateRendering ? 0 : 500)),
    ).subscribe((cell) => {
      try {
        action(cell);
      } finally {
        this._cellPending = false;
      }
    }));
  }

  protected repaintGridLater(grid: DG.Grid): void {
    if (this._repaintTimer !== null)
      clearTimeout(this._repaintTimer);
    this._repaintTimer = setTimeout(() => {
      this._repaintTimer = null;
      grid.invalidate();
    }, this.immediateRendering ? 0 : 300);
  }

  /**
   * Returns SARViewer grid. Creates a new one if it is null.
   * @return - SARViewer grid.
   */
  get viewerGrid(): DG.Grid {
    if (!this._viewerGrid) {
      for (const sub of this._gridSubscriptions)
        sub.unsubscribe();
      this._gridSubscriptions = [];
      this._cellPending = false;
      if (this._repaintTimer !== null)
        clearTimeout(this._repaintTimer);
      this._repaintTimer = null;
      this._viewerGrid = this.createViewerGrid();
      this._viewerGrid.root.setAttribute('name', `${this.name.replace(/ /g, '-')}-grid`);
      this._viewerGrid.immediateRendering = this.immediateRendering;
      this._gridSubscriptions.push(this._viewerGrid.onAfterDrawContent.subscribe(() => this._onRendered.next()));
    }
    return this._viewerGrid;
  }

  render(): void {}

  /**
   * Returns sequence column alphabet.
   * @return - sequence column alphabet.
   */
  get alphabet(): string {
    const col = this.dataFrame.getCol(this.sequenceColumnName);
    return col.getTag(bioTAGS.alphabet) ?? ALPHABET.UN;
  }

  /**
   * Returns PeptidesModel instance that belongs to the attached dataframe.
   * @return - PeptidesModel instance.
   */
  get model(): PeptidesModel {
    return PeptidesModel.getInstance(this.dataFrame);
  }

  _positionColumns: DG.Column<string>[] | null = null;

  /**
   * Returns position columns. If position columns are not attached to the viewer, it tries to get them from
   * other viewers or analysis (given that relevant parameters are the same), or creates own position columns.
   * @return - position columns.
   */
  get positionColumns(): DG.Column<string>[] {
    if (this._positionColumns != null)
      return this._positionColumns;


    const getSharedPositionColumns = (viewerType: VIEWER_TYPE): DG.Column<string>[] | null => {
      const viewer = this.model.findViewer(viewerType) as SARViewer | LogoSummaryTable | null;
      if (this.sequenceColumnName === viewer?.sequenceColumnName)
        return viewer._positionColumns;


      return null;
    };

    if (this.model.positionColumns != null && this.sequenceColumnName === this.model.settings?.sequenceColumnName)
      this._positionColumns = this.model.positionColumns;
    else if (this instanceof MonomerPosition)
      this._positionColumns = getSharedPositionColumns(VIEWER_TYPE.MOST_POTENT_RESIDUES);
    else if (this instanceof MostPotentResidues)
      this._positionColumns = getSharedPositionColumns(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);


    this._positionColumns ??= getSharedPositionColumns(VIEWER_TYPE.LOGO_SUMMARY_TABLE) ??
      splitAlignedSequences(this.dataFrame.getCol(this.sequenceColumnName), PeptideUtils.getSeqHelper()).columns.toList();
    return this._positionColumns!;
  }

  /** Copies the monomer canonicalizer tag from the sequence column to a monomer column. */
  protected propagateCanonicalizerTag(monomerCol: DG.Column): void {
    const seqCol = this.dataFrame?.col(this.sequenceColumnName);
    if (!seqCol) return;
    const notationProvider: any = seqCol.temp[SeqTemps.notationProvider] ?? null;
    const canonFuncName: string | null = notationProvider?.monomerCanonicalizerFuncName ?? null;
    if (canonFuncName)
      monomerCol.setTag(MONOMER_CANONICALIZER_FUNC_TAG, canonFuncName);
  }

  _monomerPositionStats: MonomerPositionStats | null = null;

  /**
   * Gets monomer-position statistics. If monomer-position statistics are not attached to the viewer, it tries to get
   * them from other viewers or analysis (given that relevant parameters are the same), or calculates own statistics.
   * @return - monomer-position statistics.
   */
  get monomerPositionStats(): MonomerPositionStats {
    if (this._monomerPositionStats != null)
      return this._monomerPositionStats;


    const isMonomerPositionStatsEqual = (other: SARViewer | PeptidesSettings | null): boolean =>
      this.sequenceColumnName === other?.sequenceColumnName &&
      this.activityColumnName === other?.activityColumnName &&
      this.activityScaling === other?.activityScaling &&
      ((other instanceof SARViewer && other.dataSource === this.dataSource)) &&
      ((other instanceof SARViewer && this.valueColumnName == other?.valueColumnName && this.valueAggregation == other?.valueAggregation) ||
        (!(other instanceof SARViewer) &&
        (!this.valueColumnName || !this.valueAggregation || this.valueAggregation == DG.AGG.VALUE_COUNT || this.valueAggregation == DG.AGG.TOTAL_COUNT))
      );

    const getSharedStats = (viewerType: VIEWER_TYPE): MonomerPositionStats | null => {
      const viewer = this.model.findViewer(viewerType) as SARViewer | null;
      if (isMonomerPositionStatsEqual(viewer))
        return viewer!._monomerPositionStats;

      return null;
    };

    if (this.model.monomerPositionStats !== null && isMonomerPositionStatsEqual(this.model.settings))
      this._monomerPositionStats = this.model.monomerPositionStats;
    else if (this instanceof MonomerPosition)
      this._monomerPositionStats = getSharedStats(VIEWER_TYPE.MOST_POTENT_RESIDUES);
    else if (this instanceof MostPotentResidues)
      this._monomerPositionStats = getSharedStats(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);

    const invariantMapValueCol = this.dataFrame.col(this.valueColumnName);
    const invariantMapValueAgg = this.valueAggregation;

    this._monomerPositionStats ??= calculateMonomerPositionStatistics(this.getScaledActivityColumn(),
      this.dataFrame.filter, this.positionColumns,
      {isFiltered: this.dataSource === 'Filtered' && this.dataFrame.filter.anyFalse,
        aggValue: (invariantMapValueAgg && invariantMapValueCol) ? {col: invariantMapValueCol, type: invariantMapValueAgg} : undefined,
      });
    return this._monomerPositionStats;
  }

  _mutationCliffs: type.MutationCliffs | null = null;
  _mutationCliffStats: type.MutationCliffStats | null = null;
  _invariantMapSelection: type.Selection | null = null;
  /**
   * Gets mutation cliffs. If mutation cliffs are not attached to the viewer, it tries to get them from other viewers,
   * or calculates its own.
   * @return - mutation cliffs.
   */
  get mutationCliffs(): type.MutationCliffs | null {
    if (this._mutationCliffs != null)
      return this._mutationCliffs;


    const isMutationCliffsEqual = (v1: SARViewer, v2: SARViewer | null): boolean =>
      v1.sequenceColumnName === v2?.sequenceColumnName &&
      v1.activityColumnName === v2?.activityColumnName &&
      v1.activityScaling === v2?.activityScaling &&
      v1.minActivityDelta === v2?.minActivityDelta &&
      v1.maxMutations === v2?.maxMutations &&
      v1?.dataSource === v2?.dataSource;

    const getSharedMutationCliffs = (viewerType: VIEWER_TYPE): type.MutationCliffs | null => {
      const viewer = this.model.findViewer(viewerType) as SARViewer | null;
      if (isMutationCliffsEqual(this, viewer))
        return viewer!._mutationCliffs;


      return null;
    };

    if (this instanceof MonomerPosition)
      this._mutationCliffs = getSharedMutationCliffs(VIEWER_TYPE.MOST_POTENT_RESIDUES);
    else if (this instanceof MostPotentResidues)
      this._mutationCliffs = getSharedMutationCliffs(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);


    return this._mutationCliffs;
  }

  /**
   * Sets mutation cliffs.
   * @param mc - mutation cliffs to set.
   */
  set mutationCliffs(mc: type.MutationCliffs) {
    this._mutationCliffs = mc;
    if (!this.isDetached)
      this.viewerGrid.invalidate();
  }

  get cliffStats(): type.MutationCliffStats | null {
    if (!this._mutationCliffStats && this.mutationCliffs && this.activityColumnName &&
      this.sequenceColumnName && this.dataFrame.col(this.activityColumnName))
      this._mutationCliffStats = calculateCliffsStatistics(this.mutationCliffs, this.getScaledActivityColumn().getRawData());
    return this._mutationCliffStats;
  }
  set cliffStats(stats: type.MutationCliffStats | null) {
    this._mutationCliffStats = stats;
    if (!this.isDetached)
      this.viewerGrid.invalidate();
  }

  _mutationCliffsSelection: type.Selection | null = null;

  /**
   * Gets mutation cliffs selection.
   * @return - mutation cliffs selection.
   */
  get mutationCliffsSelection(): type.Selection {
    // const tagSuffix = this instanceof MonomerPosition ? C.SUFFIXES.MP : C.SUFFIXES.MPR;
    // const tagSelection = this.dataFrame.getTag(`${tagSuffix}${C.TAGS.MUTATION_CLIFFS_SELECTION}`);
    this._mutationCliffsSelection ??= initSelection(this.positionColumns);
    return this._mutationCliffsSelection!;
  }

  /**
   * Sets mutation cliffs selection.
   * @param selection - selection to set.
   */
  set mutationCliffsSelection(selection: type.Selection) {
    this._mutationCliffsSelection = selection;
    this.model.fireBitsetChanged(this instanceof MonomerPosition ? VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP :
      VIEWER_TYPE.MOST_POTENT_RESIDUES);

    const mpViewer = this.model.findViewer(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP) as MonomerPosition | null;
    mpViewer?.viewerGrid?.invalidate();
    const mprViewer = this.model.findViewer(VIEWER_TYPE.MOST_POTENT_RESIDUES) as MostPotentResidues | null;
    mprViewer?.viewerGrid?.invalidate();

    this.model.analysisView.grid.invalidate();
  }

  /**
   * Gets scaled activity column.
   * @param isFiltered - flag indicating if only filtered rows should be taken into account.
   * @return - scaled activity column.
   */
  getScaledActivityColumn(isFiltered: boolean = false): DG.Column<number> {
    if (this.model.settings?.activityColumnName === this.activityColumnName &&
      this.model.settings?.activityScaling === this.activityScaling)
      this._scaledActivityColumn = this.model.getScaledActivityColumn(isFiltered);


    this._scaledActivityColumn ??= scaleActivity(this.dataFrame.getCol(this.activityColumnName),
      this.activityScaling);
    if (isFiltered) {
      return DG.DataFrame.fromColumns([this._scaledActivityColumn]).clone(this.dataFrame.filter)
        .getCol(this._scaledActivityColumn.name) as DG.Column<number>;
    }
    return this._scaledActivityColumn as DG.Column<number>;
  }

  /**
   * Modifies mutation cliffs selection. If shift and ctrl keys are both pressed, it removes mutation cliffs from
   * selection. If only shift key is pressed, it adds mutation cliffs to selection. If only ctrl key is pressed, it
   * changes mutation cliffs presence in selection. If none of the keys is pressed, it sets the mutation cliffs as the
   * only selected one.
   * @param monomerPosition - monomer-position to modify selection with.
   * @param options - selection options.
   * @param notify - flag indicating if bitset changed event should fire.
   */
  modifyMutationCliffsSelection(monomerPosition: type.SelectionItem, options: type.SelectionOptions = {
    shiftPressed: false,
    ctrlPressed: false,
  }, notify: boolean = true): void {
    if (notify)
      this.mutationCliffsSelection = modifySelection(this.mutationCliffsSelection, monomerPosition, options);
    else
      this._mutationCliffsSelection = modifySelection(this.mutationCliffsSelection, monomerPosition, options);
  }

  /**
   * Modifies invariant map selection. If shift and ctrl keys are both pressed, it removes invariant map from
   * selection. If only shift key is pressed, it adds invariant map to selection. If only ctrl key is pressed, it
   * changes invariant map presence in selection. If none of the keys is pressed, it sets the invariant map as the
   * only selected one.
   * @param monomerPosition - monomer-position to modify selection with.
   * @param options - selection options.
   * @param notify - flag indicating if bitset changed event should fire.
   */
  modifyInvariantMapSelection(monomerPosition: type.SelectionItem, options: type.SelectionOptions = {
    shiftPressed: false,
    ctrlPressed: false,
  }, notify: boolean = true): void {
    if (notify)
      this.invariantMapSelection = modifySelection(this.invariantMapSelection, monomerPosition, options);
    else
      this._invariantMapSelection = modifySelection(this.invariantMapSelection, monomerPosition, options);
  }

  /**
   * Gets invariant map selection. Initializes it if it is null.
   * @return - invariant map selection.
   */
  get invariantMapSelection(): type.Selection {
    this._invariantMapSelection ??= initSelection(this.positionColumns);
    return this._invariantMapSelection!;
  }

  /**
     * Sets invariant map selection and notifies the model.
     * @param selection - selection to set.
     */
  set invariantMapSelection(selection: type.Selection) {
    this._invariantMapSelection = selection;
    this.model.fireBitsetChanged(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);
    this.model.analysisView.grid.invalidate();
  }

  /**
   * Processes property changes.
   * @param property - changed property.
   */
  onPropertyChanged(property: DG.Property): void {
    super.onPropertyChanged(property);
    if (!this.dataFrame)
      return;

    this.doRender = true;
    switch (property.name) {
    case `${SAR_PROPERTIES.SEQUENCE}${COLUMN_NAME}`:
      this._positionColumns = null;
      this._monomerPositionStats = null;
      this._mutationCliffs = null;
      this._mutationCliffStats = null;
      this._mutationCliffsSelection = null;
      this._viewerGrid = null;
      break;
    case `${SAR_PROPERTIES.ACTIVITY}${COLUMN_NAME}`:
    case SAR_PROPERTIES.ACTIVITY_SCALING:
      this._monomerPositionStats = null;
      this._mutationCliffs = null;
      this._mutationCliffStats = null;
      this._mutationCliffsSelection = null;
      this._viewerGrid = null;
      this._scaledActivityColumn = null;
      break;
    case `${SAR_PROPERTIES.VALUE_INVARIANT_MAP}${COLUMN_NAME}`:
    case SAR_PROPERTIES.AGGREGATION_INVARIANT_MAP_VALUE:
      this._monomerPositionStats = null;
      this._viewerGrid = null;
      this._invariantMapSelection = null;
      break;
    case SAR_PROPERTIES.MIN_ACTIVITY_DELTA:
    case SAR_PROPERTIES.MAX_MUTATIONS:
      this._mutationCliffs = null;
      this._mutationCliffStats = null;
      this._mutationCliffsSelection = null;
      this.doRender = false;
      break;
    case SAR_PROPERTIES.COLUMNS:
    case SAR_PROPERTIES.AGGREGATION:
      if (this instanceof MostPotentResidues)
        this._viewerGrid = null;
      break;
    case SAR_PROPERTIES.ACTIVITY_TARGET:
      if (this instanceof MostPotentResidues || this instanceof MonomerPosition)
        this._viewerGrid = null;
      break;
    case SAR_PROPERTIES.DATA_SOURCE:
      this.onFilterChanged(false, false);
      this.doRender = true;
      break;
    }
    if (this._mutationCliffs === null && this.sequenceColumnName && this.activityColumnName && this.dataFrame)
      this.calculateMutationCliffs().then((mc) => {this.mutationCliffs = mc.cliffs; this.cliffStats = mc.cliffStats;});
  }

  /**
   * Gets a map of columns and aggregations.
   * @return - map of columns and aggregations.
   */
  getAggregationColumns(): AggregationColumns {
    return Object.fromEntries(this.columns.map((colName) => [colName, this.aggregation] as [string, DG.AGG])
      .filter(([colName, _]) => this.model.df.columns.contains(colName) &&
        this.model.df.col(colName)!.matches('numerical')));
  }

  /**
   * Gets total viewer aggregated columns from viewer properties and analysis settings if applicable.
   * @return - total viewer aggregated columns.
   */
  getTotalViewerAggColumns(): [string, DG.AggregationType][] {
    const aggrCols = this.getAggregationColumns();
    return getTotalAggColumns(this.model.df, this.columns, aggrCols, this.model?.settings?.columns);
  }

  /** Creates viewer grid. */
  createViewerGrid(): DG.Grid {
    throw new Error('Not implemented');
  }

  /** Shows a dialog to choose extra columns, then exports all unique mutation cliffs as a new table view. */
  exportMutationCliffs(): void {
    if (!this.mutationCliffs) {
      grok.shell.warning('Mutation cliffs have not been calculated yet.');
      return;
    }

    const available = this.dataFrame.columns.toList()
      .filter((col) => col.name !== this.activityColumnName && col.name !== this.sequenceColumnName &&
        !this.positionColumns.some((pc) => pc.name === col.name))
      .map((col) => col.name);

    const columnsInput = ui.input.columns('Extra columns', {table: this.dataFrame, value: [], available, nullable: true});

    ui.dialog('Export Mutation Cliffs')
      .add(columnsInput.root)
      .onOK(() => this._doExportMutationCliffs(columnsInput.value ?? []))
      .show();
  }

  private _doExportMutationCliffs(extraColumns: DG.Column[]): void {
    const mc = this.mutationCliffs!;
    const alignedSeqCol = this.dataFrame.getCol(this.sequenceColumnName);
    const alignedSeqColCategories = alignedSeqCol.categories;
    const alignedSeqColData = alignedSeqCol.getRawData();
    const activityCol = this.dataFrame.getCol(this.activityColumnName);
    const activityColData = activityCol.getRawData();

    const seq1Array: string[] = [];
    const seq2Array: string[] = [];
    const diffArray: string[] = [];
    const act1Array: (number | null)[] = [];
    const act2Array: (number | null)[] = [];
    const deltaArray: (number | null)[] = [];
    const extraData1: any[][] = extraColumns.map(() => []);
    const extraData2: any[][] = extraColumns.map(() => []);

    const seenPairs = new Set<string>();

    for (const [_monomer, posMap] of mc.entries()) {
      for (const [_position, indexMap] of posMap.entries()) {
        for (const [refIdx, subIndexes] of indexMap.entries()) {
          for (const subIdx of subIndexes) {
            const pairKey = refIdx < subIdx ? `${refIdx}-${subIdx}` : `${subIdx}-${refIdx}`;
            if (seenPairs.has(pairKey))
              continue;
            seenPairs.add(pairKey);

            const seq1 = alignedSeqColCategories[alignedSeqColData[refIdx]];
            const seq2 = alignedSeqColCategories[alignedSeqColData[subIdx]];
            seq1Array.push(seq1);
            seq2Array.push(seq2);
            diffArray.push(`${seq1}#${seq2}`);

            const a1 = activityCol.isNone(refIdx) ? null : activityColData[refIdx];
            const a2 = activityCol.isNone(subIdx) ? null : activityColData[subIdx];
            act1Array.push(a1);
            act2Array.push(a2);
            deltaArray.push(a1 == null || a2 == null ? null : a1 - a2);

            for (let e = 0; e < extraColumns.length; e++) {
              const eCol = extraColumns[e];
              extraData1[e].push(eCol.isNone(refIdx) ? null : eCol.get(refIdx));
              extraData2[e].push(eCol.isNone(subIdx) ? null : eCol.get(subIdx));
            }
          }
        }
      }
    }

    if (seq1Array.length === 0) {
      grok.shell.warning('No mutation cliffs found to export.');
      return;
    }

    const seq1Col = DG.Column.fromStrings('Seq 1', seq1Array);
    const seq2Col = DG.Column.fromStrings('Seq 2', seq2Array);
    const diffCol = DG.Column.fromStrings('Mutation', diffArray);

    // Copy sequence tags (without notation provider) so the platform detects the same semtype
    for (const col of [seq1Col, seq2Col]) {
      for (const tag of alignedSeqCol.tags.keys()) {
        if (tag !== '.notationProvider')
          col.setTag(tag, alignedSeqCol.getTag(tag)!);
      }
      col.semType = alignedSeqCol.semType;
    }

    // Set up macromolecule difference column
    diffCol.semType = C.SEM_TYPES.MACROMOLECULE_DIFFERENCE;
    diffCol.setTag(C.TAGS.SEPARATOR, getSeparator(alignedSeqCol));
    diffCol.setTag(DG.TAGS.UNITS, alignedSeqCol.getTag(DG.TAGS.UNITS) ?? '');
    diffCol.setTag(DG.TAGS.CELL_RENDERER, 'MacromoleculeDifference');
    diffCol.temp[SeqTemps.notationProvider] = alignedSeqCol.temp[SeqTemps.notationProvider];

    // fromList stores floats in Float32Array by default, rounding the original IC50 values.
    const doubles = (values: (number | null)[]): Float64Array => Float64Array.from(values, (value) => value ?? DG.FLOAT_NULL);
    const act1Col = DG.Column.fromFloat64Array(`Seq 1 ${this.activityColumnName}`, doubles(act1Array));
    const act2Col = DG.Column.fromFloat64Array(`Seq 2 ${this.activityColumnName}`, doubles(act2Array));
    const deltaCol = DG.Column.fromFloat64Array('Delta', doubles(deltaArray));

    const columns: DG.Column[] = [seq1Col, seq2Col, diffCol, act1Col, act2Col, deltaCol];

    // Add extra columns (two per extra column: one for seq1, one for seq2)
    for (let e = 0; e < extraColumns.length; e++) {
      const eName = extraColumns[e].name;
      const eType = extraColumns[e].type;
      columns.push(DG.Column.fromList(eType as DG.COLUMN_TYPE, `Seq 1 ${eName}`, extraData1[e]));
      columns.push(DG.Column.fromList(eType as DG.COLUMN_TYPE, `Seq 2 ${eName}`, extraData2[e]));
    }

    const df = DG.DataFrame.fromColumns(columns);
    df.name = 'Mutation Cliffs';
    grok.shell.addTableView(df);
  }

  /** Exports the invariant map as a new table view: monomer × position counts. */
  exportInvariantMap(): void {
    const stats = this.monomerPositionStats;
    const uniqueMonomers = new Set<string>();
    const positionNames: string[] = [];
    for (const pos of Object.keys(stats)) {
      if (pos === 'general')
        continue;
      positionNames.push(pos);
      const posStats = stats[pos]!;
      for (const monomer of Object.keys(posStats)) {
        if (monomer === 'general')
          continue;
        uniqueMonomers.add(monomer);
      }
    }

    const monomersArray = Array.from(uniqueMonomers).sort();
    const monomerCol = DG.Column.fromStrings(C.COLUMNS_NAMES.MONOMER, monomersArray);
    const columns: DG.Column[] = [monomerCol];

    for (const pos of positionNames) {
      const posStats = stats[pos]!;
      const counts = monomersArray.map((m) => posStats[m]?.count ?? 0);
      columns.push(DG.Column.fromList(DG.COLUMN_TYPE.INT, pos, counts));
    }

    const df = DG.DataFrame.fromColumns(columns);
    df.name = 'Invariant Map';
    grok.shell.addTableView(df);
  }

  /** Removes all the active subscriptions. */
  detach(): void {
    this.subs.forEach((sub) => sub.unsubscribe());
    for (const sub of this._gridSubscriptions)
      sub.unsubscribe();
    if (this._repaintTimer !== null)
      clearTimeout(this._repaintTimer);
    this._onRendered.complete();
    super.detach();
  }

  protected _monomerMetaColumns: Set<string> = new Set();

  /** Processes attached table and sets viewer properties. */
  onTableAttached(): void {
    super.onTableAttached();
    if (isApplicableDataframe(this.dataFrame)) {
      this.getProperty(`${SAR_PROPERTIES.SEQUENCE}${COLUMN_NAME}`)
        ?.set(this, this.dataFrame.columns.bySemType(DG.SEMTYPE.MACROMOLECULE)!.name);
      const potentialActivityColumn = wu(this.dataFrame.columns.numerical).find((col) => col.name.toLowerCase().includes('activity'))?.name;
      this.getProperty(`${SAR_PROPERTIES.ACTIVITY}${COLUMN_NAME}`)
        ?.set(this, potentialActivityColumn ?? wu(this.dataFrame.columns.numerical).next().value.name);
      this.getProperty(`${SAR_PROPERTIES.VALUE_INVARIANT_MAP}${COLUMN_NAME}`)
        ?.set(this, potentialActivityColumn ?? wu(this.dataFrame.columns.numerical).next().value.name);
      if (this.mutationCliffs === null && this.sequenceColumnName && this.activityColumnName)
        this.calculateMutationCliffs().then((mc) => {this.mutationCliffs = mc.cliffs; this.cliffStats = mc.cliffStats;});
      this.subs.push(grok.events.onContextMenu.subscribe((a: DG.EventData) => {
        if (!a || !a.causedBy || !a.args || !a.args.menu || !a.causedBy.target || !(a.causedBy.target instanceof HTMLElement) || !this.root.contains(a.causedBy.target))
          return;
        const menu = a.args.menu as DG.Menu;
        const exportGroup = menu.group('Export');
        exportGroup.item('Export Mutation Cliffs...', () => this.exportMutationCliffs());
        exportGroup.item('Export Invariant Map', () => this.exportInvariantMap());
        getMonomerLibHelper().then((lh) => {
          const lib = lh.getMonomerLib();
          const mSymbols = lib.getMonomerSymbolsByType(PolymerTypes.PEPTIDE);
          const monomerMetas = mSymbols.map((s) => lib.getMonomer(PolymerTypes.PEPTIDE, s)).filter(Boolean).map((m) => m!.meta ?? {});
          const availableMetas = new Set<string>();
          monomerMetas.forEach((m) => Object.keys(m).forEach((k) => availableMetas.add(k)));
          availableMetas.delete('colors'); // colors are not needed
          const g = menu.group('Monomer Meta');
          g.items(Array.from(availableMetas), (meta) => {
            if (this._monomerMetaColumns.has(meta))
              this._monomerMetaColumns.delete(meta);
            else
              this._monomerMetaColumns.add(meta);
            this._viewerGrid = null;
            this.render();
          }, {isChecked: (meta) => this._monomerMetaColumns.has(meta)});
        });
      }));
      this.subs.push(this.dataFrame.onFilterChanged.pipe(
        tap(() => this._filterPending = true),
        debounceEvent(() => rxjs.timer(this.immediateRendering ? 0 : 300)),
      ).subscribe(() => {
        this._filterPending = false;
        if (this.dataSource === 'Filtered') {
          // this._monomerPositionStats = null;
          // this._invariantMapSelection = null;
          // this._mutationCliffs = null;
          // this._mutationCliffStats = null;
          // this._mutationCliffsSelection = null;
          // this._viewerGrid = null;
          // this.render();
          this.onFilterChanged(true, false);
        }
      }));
      // Not debounced: a hover before the reset would highlight with a stale-length mask
      this.subs.push(rxjs.merge(this.dataFrame.onRowsRemoved, this.dataFrame.onRowsAdded)
        .subscribe(() => this.onFilterChanged(true, false)));
      this.subs.push(this.dataFrame.onColumnsRemoved.subscribe((args: DG.ColumnsArgs) => {
        if (!this.dataFrame.columns.contains(this.activityColumnName))
          return;
        for (const propName of [`${SAR_PROPERTIES.VALUE_INVARIANT_MAP}${COLUMN_NAME}`,
          `${MONOMER_POSITION_PROPERTIES.COLOR}${COLUMN_NAME}`]) {
          const property = this.getProperty(propName);
          if (property && args.columns.some((col) => col.name === property.get(this)))
            property.set(this, this.activityColumnName);
        }
      }));
    } else {
      const msg = 'PeptidesError: dataframe is missing Macromolecule or numeric columns';
      grok.log.error(msg);
      grok.shell.warning(msg);
    }
  }

  /// Override in inheritors if needed
  onFilterChanged(render?: boolean, onlySetNulls = false): void {
    this._monomerPositionStats = null;
    this._invariantMapSelection = null;
    this._mutationCliffStats = null;
    this._mutationCliffsSelection = null;
    this._mutationCliffs = null;
    this._scaledActivityColumn = null;
    if (onlySetNulls)
      return;

    this._viewerGrid = null;
    const mprViewer = this.model.findViewer(VIEWER_TYPE.MOST_POTENT_RESIDUES) as MostPotentResidues | null;
    if (mprViewer && !(this instanceof MostPotentResidues) && mprViewer.dataSource === 'Filtered')
      mprViewer.onFilterChanged(false, true);

    if (render)
      this.render();
    if (this.sequenceColumnName && this.activityColumnName)
      this.calculateMutationCliffs().then((mc) => {this.mutationCliffs = mc.cliffs; this.cliffStats = mc.cliffStats;});
  }

  /**
   * Calculates Mutation Cliffs.
   * @return - mutation cliffs.
   */
  async calculateMutationCliffs(): Promise<{cliffs: MutationCliffs, cliffStats: type.MutationCliffStats}> {
    const generation = ++this._cliffsGeneration;
    this._cliffsPending = true;
    try {
      const scaledActivityCol = this.getScaledActivityColumn();
      //TODO: set categories ordering the same to share compare indexes instead of strings
      const monomerCols: type.RawColumn[] = this.positionColumns.map(extractColInfo);
      const filter = (this.dataSource === 'Filtered' && this.dataFrame.filter.anyFalse) ?
        this.dataFrame.filter : null;

      const options: MutationCliffsOptions = {
        maxMutations: this.maxMutations, minActivityDelta: this.minActivityDelta, filter: (filter?.getBuffer() as unknown as Uint32Array) ?? undefined,
      };
      const activityRawData = scaledActivityCol.getRawData();

      const mutRes = await this.mutationCliffsDebouncer(activityRawData, monomerCols, options);
      const mutStatistics = calculateCliffsStatistics(mutRes, activityRawData);
      return {cliffs: mutRes, cliffStats: mutStatistics};
    } finally {
      // A superseded debounce never resolves, so only the newest request owns this flag.
      if (generation === this._cliffsGeneration)
        this._cliffsPending = false;
    }
  }
}

/** Structure-activity relationship viewer */
export class MonomerPosition extends SARViewer {
  monomerSearchInput: DG.InputBase<string>;
  colorColumnName: string;
  colorAggregation: string;
  currentGridCell: DG.GridCell | null = null;
  customColorRange: boolean = false;
  minColorValue: number = 0;
  maxColorValue: number = 0;
  lowerBoundColor: number;
  middleColor: number;
  upperBoundColor: number;
  logScaleColor: boolean = false;
  showFilterControls: boolean = true;
  showTotalCountColumn: boolean = false;
  /** Sets MonomerPosition properties. */
  constructor() {
    super();

    this.colorColumnName = this.column(MONOMER_POSITION_PROPERTIES.COLOR,
      {category: PROPERTY_CATEGORIES.INVARIANT_MAP, nullable: false, columnTypeFilter: 'numerical'});
    this.colorAggregation = this.string(MONOMER_POSITION_PROPERTIES.COLOR_AGGREGATION, DG.AGG.AVG,
      {category: PROPERTY_CATEGORIES.INVARIANT_MAP, choices: C.AGGREGATION_TYPES});
    this.lowerBoundColor = this.int(MONOMER_POSITION_PROPERTIES.LOWER_BOUND_COLOR, 0xFF0000FF, {category: PROPERTY_CATEGORIES.INVARIANT_MAP, editor: 'color'});
    this.middleColor = this.int(MONOMER_POSITION_PROPERTIES.MIDDLE_COLOR, 0xFFFFFFFF, {category: PROPERTY_CATEGORIES.INVARIANT_MAP, editor: 'color'});
    this.upperBoundColor = this.int(MONOMER_POSITION_PROPERTIES.UPPER_BOUND_COLOR, 0xFFFF0000, {category: PROPERTY_CATEGORIES.INVARIANT_MAP, editor: 'color'});
    this.showTotalCountColumn = this.bool(MONOMER_POSITION_PROPERTIES.SHOW_TOTAL_COUNT_COLUMN, false, {category: PROPERTY_CATEGORIES.GENERAL, description: 'Show total monomer count column'});

    this.logScaleColor = this.bool(MONOMER_POSITION_PROPERTIES.LOG_SCALE_COLOR, false, {category: PROPERTY_CATEGORIES.INVARIANT_MAP});
    this.customColorRange = this.bool(MONOMER_POSITION_PROPERTIES.CUSTOM_COLOR_RANGE, false, {category: PROPERTY_CATEGORIES.INVARIANT_MAP});
    this.minColorValue = this.float(MONOMER_POSITION_PROPERTIES.MIN_COLOR_VALUE, 0, {category: PROPERTY_CATEGORIES.INVARIANT_MAP});
    this.maxColorValue = this.float(MONOMER_POSITION_PROPERTIES.MAX_COLOR_VALUE, 0, {category: PROPERTY_CATEGORIES.INVARIANT_MAP});
    this.showFilterControls = this.bool(MONOMER_POSITION_PROPERTIES.SHOW_FILTER_CONTROLS, true, {category: PROPERTY_CATEGORIES.GENERAL, description: 'Show monomer search and target controls', userEditable: false}); // Old stuff. Not used anymore
    this.monomerSearchInput = ui.input.string('Search', {
      value: '', nullable: true, placeholder: 'Search monomer', tooltipText: 'Search for monomer by symbol. For multiple monomers use comma as a separator.',
      onValueChanged: () => {
        const resetFilter = () => this._viewerGrid?.dataFrame?.filter?.setAll(true);
        const val = this.monomerSearchInput.value?.trim()?.toLowerCase() ?? '';
        if (!val || this._viewerGrid == null || this._viewerGrid.dataFrame == null) {
          resetFilter();
          return;
        }
        const searchCol = this._viewerGrid.dataFrame.col(C.COLUMNS_NAMES.MONOMER);
        if (searchCol == null) {
          resetFilter();
          return;
        }
        const searchValues = val.split(',').map((v) => v.trim()).filter((v) => !!v);
        const monomersList: string[] = searchCol.toList(); // all monomers are unique, so no point in doing shinanigens with raw data and cats.
        this._viewerGrid.dataFrame.filter.init((i) => searchValues.some((s) => monomersList[i].toLowerCase().includes(s)));
      },
    });
  }

  /**
   * Returns viewer name.
   * @return - viewer name.
   */
  get name(): string {
    return VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP;
  }

  /**
   * Returns current viewer operation mode.
   * @return - current viewer operation mode.
   */
  get mode(): SELECTION_MODE {
    return this.dataFrame.getTag(C.TAGS.MONOMER_POSITION_MODE) as SELECTION_MODE ??
      SELECTION_MODE.MUTATION_CLIFFS;
  }

  /**
   * Sets viewer operation mode.
   * @param mode - viewer operation mode to set.
   */
  set mode(mode: SELECTION_MODE) {
    this.dataFrame.setTag(C.TAGS.MONOMER_POSITION_MODE, mode);
    this.viewerGrid.invalidate();
    // setTimeout(() => this.viewerGrid.invalidate(), 300);
  }

  /** Processes attached table and sets viewer properties. */
  onTableAttached(): void {
    super.onTableAttached();
    if (isApplicableDataframe(this.dataFrame)) {
      this.getProperty(`${MONOMER_POSITION_PROPERTIES.COLOR}${COLUMN_NAME}`)
        ?.set(this, this.activityColumnName);
    } else {
      const msg = 'PeptidesError: dataframe is missing Macromolecule or numeric columns';
      grok.log.error(msg);
      grok.shell.warning(msg);
    }
    this.render();
  }

  /**
   * Processes property changes.
   * @param property - changed property.
   */
  onPropertyChanged(property: DG.Property): void {
    super.onPropertyChanged(property);
    if (!this.dataFrame)
      return;
    switch (property.name) {
    case SAR_PROPERTIES.SEQUENCE:
      this._invariantMapSelection = null;
      break;
    case MONOMER_POSITION_PROPERTIES.SHOW_TOTAL_COUNT_COLUMN:
      if (this._viewerGrid && this._viewerGrid.columns.byName(C.COLUMNS_NAMES.TOTAL_COUNT)) {
        this._viewerGrid.columns.byName(C.COLUMNS_NAMES.TOTAL_COUNT)!.visible = this.showTotalCountColumn;
        this.doRender = false;
      }
    }

    // this will cause colors to recalculate
    this.positionColumns?.forEach((col) => {
      col.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = null;
    });
    if (this.doRender)
      this.render();
    else
      this.viewerGrid.invalidate();
  }

  /**
   * Creates monomer-position dataframe to be used in MonomerPosition grid.
   * @return - monomer-position dataframe.
   */
  createMonomerPositionDf(): DG.DataFrame {
    const uniqueMonomers = new Set<string>();
    const splitSeqCols = this.positionColumns;
    // when table is filtered, some monomers may be absent everywhere, so we need to account for them from monomerPositionStats not the columns.
    for (const pos of Object.keys(this.monomerPositionStats)) {
      if (pos === 'general')
        continue;
      const posStats = this.monomerPositionStats[pos]!;
      for (const monomer of Object.keys(posStats)) {
        if (monomer === 'general')
          continue;
        uniqueMonomers.add(monomer);
      }
    }

    const monomersArray = Array.from(uniqueMonomers);
    const monomerCol = DG.Column.fromStrings(C.COLUMNS_NAMES.MONOMER, monomersArray);
    const monomerPositionDf = DG.DataFrame.fromColumns([monomerCol]);
    const monomersMetaPromise: Promise<Record<string, string>[]> = getMonomerLibHelper().then((lh) => {
      const lib = lh.getMonomerLib();
      if (!lib)
        return monomersArray.map((_m) => ({}));
      return monomersArray.map((m) => lib.getMonomer(PolymerTypes.PEPTIDE, m)?.meta ?? {});
    });
    // add sum column
    const sumCol = monomerPositionDf.columns.addNewInt(C.COLUMNS_NAMES.TOTAL_COUNT);
    const monomerCounts: Record<string, number> = {};
    const stats = this.monomerPositionStats;
    for (const posCol of Object.keys(stats)) {
      if (posCol === 'general')
        continue;
      const posStats = stats[posCol]!;
      for (const monomer of Object.keys(posStats)) {
        if (monomer === 'general')
          continue;
        if (!monomerCounts[monomer])
          monomerCounts[monomer] = 0;
        monomerCounts[monomer] += posStats[monomer]!.count;
      }
    }
    sumCol.init((i) => monomerCounts[monomerCol.get(i)] ?? 0);

    // add meta columns
    this._monomerMetaColumns.forEach((meta) => {
      const metaCol = monomerPositionDf.columns.addNewString(meta);
      monomersMetaPromise.then((metaInfo) => {
        metaCol.init((i) => metaInfo[i][meta]?.toString() ?? '');
      });
    });
    monomerPositionDf.name = 'SAR';
    for (const col of splitSeqCols)
      monomerPositionDf.columns.addNewBool(col.name);

    return monomerPositionDf;
  }

  cacheInvariantMapColors(): void {
  // calculate and cache colors for invariant map
    if (this.colorColumnName && this.dataFrame.col(this.colorColumnName)) {
      const colorCol = this.dataFrame.getCol(this.colorColumnName);
      const colorColData = colorCol!.getRawData();
      let minColorVal = 9999999;
      let maxColorVal = -9999999;
      const filter = (this.dataSource === 'Filtered' && this.dataFrame.filter.anyFalse) ?
        this.dataFrame.filter : null;
      const isTarget = filter == null ? (_index: number) => true : (index: number) => filter.get(index);
      for (const pCol of this.positionColumns) {
        pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = {};
        const colorCache = pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE];
        const colName = pCol.name;
        const positionColData = pCol.getRawData();
        const positionColCategories = pCol.categories;
        if (!this.monomerPositionStats[colName])
          continue;
        const pStats = this.monomerPositionStats[colName]!;
        for (const pMonomer of Object.keys(pStats)) {
          if (pMonomer === 'general')
            continue;
          //const pStatItem = pStats[pMonomer]!;
          const colorValuesIndexes: number[] = [];
          for (let i = 0; i < pCol.length; ++i) {
            const isCurrentMonomer = positionColCategories[positionColData[i]] === pMonomer;
            if (isCurrentMonomer && isTarget(i))
              colorValuesIndexes.push(i);
          }
          const cellColorDataCol = DG.Column.float('color', colorValuesIndexes.length)
            .init((i) => colorColData[colorValuesIndexes[i]]);
          const aggColor = cellColorDataCol.aggregate(this.colorAggregation as DG.AGG);
          colorCache[pMonomer] = aggColor;
          minColorVal = Math.min(minColorVal, aggColor);
          maxColorVal = Math.max(maxColorVal, aggColor);
        }
        pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = colorCache;
      }

      const isCustomRangeSet = this.customColorRange && this.minColorValue != null && this.maxColorValue != null;
      let usedMinValue = isCustomRangeSet ? this.minColorValue : minColorVal;
      let usedMaxValue = isCustomRangeSet ? this.maxColorValue : maxColorVal;
      const logScaleUsed = this.logScaleColor && usedMinValue > 1e-30 && usedMaxValue > 1e-30 && minColorVal > 1e-30 && maxColorVal > 1e-30;
      if (logScaleUsed) {
        usedMinValue = Math.log(usedMinValue);
        usedMaxValue = Math.log(usedMaxValue);
      }
      // do another swing to normalize colors
      for (const pCol of this.positionColumns) {
        const colorCache = pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE];
        if (!colorCache)
          continue;
        for (const pMonomer of Object.keys(colorCache)) {
          if (this.activityTarget === C.ACTIVITY_TARGET.LOW)
            colorCache[pMonomer] = usedMaxValue - colorCache[pMonomer] + usedMinValue;
          colorCache[pMonomer] = DG.Color.scaleColor(
            logScaleUsed ? Math.log(colorCache[pMonomer]) : colorCache[pMonomer], usedMinValue, usedMaxValue, undefined,
            [this.lowerBoundColor, this.middleColor, this.upperBoundColor],
          );
        }
        pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = colorCache;
        pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_MIN_CACHE] = minColorVal;
        pCol.temp[C.TAGS.INVARIANT_MAP_COLOR_MAX_CACHE] = maxColorVal;
      }
    }
  }


  /**
   * Builds MonomerPosition interactive grid.
   * @return - MonomerPosition grid.
   */
  createViewerGrid(): DG.Grid {
    const monomerPositionDf = this.createMonomerPositionDf();
    const grid = monomerPositionDf.plot.grid();
    grid.sort([C.COLUMNS_NAMES.MONOMER]);
    const positionColumns = this.positionColumns.map((col) => col.name);
    grid.columns.setOrder([C.COLUMNS_NAMES.TOTAL_COUNT, C.COLUMNS_NAMES.MONOMER, ...this._monomerMetaColumns, ...positionColumns]);

    const sumGridCol = grid.columns.byName(C.COLUMNS_NAMES.TOTAL_COUNT);
    if (this.showTotalCountColumn && sumGridCol != null)
      sumGridCol.visible = true;
    else if (sumGridCol != null)
      sumGridCol.visible = false;
    const monomerCol = monomerPositionDf.getCol(C.COLUMNS_NAMES.MONOMER);
    CR.setMonomerRenderer(monomerCol, this.alphabet, true);
    this.propagateCanonicalizerTag(monomerCol);
    this.cacheInvariantMapColors();

    grid.onCellRender.subscribe((args: DG.GridCellRenderArgs) => renderCell(args, this,
      this.mode === SELECTION_MODE.INVARIANT_MAP));

    grid.onCellTooltip((gridCell: DG.GridCell, x: number, y: number) => {
      if (!gridCell.isTableCell || !gridCell?.cell.column?.name || this._monomerMetaColumns.has(gridCell.cell.column.name) || gridCell.cell.column.name === C.COLUMNS_NAMES.TOTAL_COUNT) {
        this.model.unhighlight();
        return true;
      }
      const monomerPosition = this.getMonomerPosition(gridCell);
      this.model.highlight(monomerPosition, this.monomerPositionStats);
      const columnEntries = this.getTotalViewerAggColumns();
      const postfixes: StringDictionary = {};
      const additionalStats: StringDictionary = {};
      if (this.mode === SELECTION_MODE.INVARIANT_MAP) {
        if (this.colorColumnName && this.colorAggregation && this.colorColumnName !== this.valueColumnName) {
          columnEntries.unshift([this.colorColumnName, this.colorAggregation as DG.AGG]);
          postfixes[`${this.colorAggregation}(${this.colorColumnName})`] = ' (color)';
        } else if (this.colorColumnName && this.colorAggregation && this.colorColumnName === this.valueColumnName)
          postfixes['Mean activity'] = ' (color)';
        if (this.valueColumnName && this.valueAggregation && this.valueAggregation !== DG.AGG.VALUE_COUNT && this.valueAggregation !== DG.AGG.TOTAL_COUNT)
          columnEntries.unshift([this.valueColumnName, this.valueAggregation as DG.AGG]);
      } else {
        // in mutation cliffs, show pairs count along with unique sequences count
        const pairs = this.mutationCliffs?.get(monomerPosition.monomerOrCluster)?.get(monomerPosition.positionOrClusterType);
        if (pairs) {
          let pairsCount = 0;
          for (const pair of pairs.values())
            pairsCount += pair.length;
          additionalStats['Pairs count'] = pairsCount.toString();
        }
      }
      return showTooltip(this.model.df, this.getScaledActivityColumn(), columnEntries, {
        fromViewer: true,
        isMutationCliffs: this.mode === SELECTION_MODE.MUTATION_CLIFFS, monomerPosition, x, y,
        mpStats: this.monomerPositionStats, cliffStats: this.cliffStats?.stats ?? undefined, postfixes, additionalStats,
        cliffIndexes: this.mutationCliffs?.get(monomerPosition.monomerOrCluster)?.get(monomerPosition.positionOrClusterType),
      });
    });
    grid.root.addEventListener('mouseleave', (_ev) => this.model.unhighlight());
    this.onCurrentGridCellChanged(grid, (gridCell: DG.GridCell) => {
      try {
        if (!gridCell || !gridCell.dart || !gridCell?.cell?.column?.name || this._monomerMetaColumns.has(gridCell.cell.column.name) || gridCell.cell.column.name == C.COLUMNS_NAMES.TOTAL_COUNT ||!gridCell.isTableCell)
          return;
        if (gridCell.gridRow === -1) {
          if (this.mode === SELECTION_MODE.INVARIANT_MAP)
            this._invariantMapSelection = initSelection(this.positionColumns);
          else
            this._mutationCliffsSelection = initSelection(this.positionColumns);

          this.model.fireBitsetChanged(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);
          grid.invalidate();
        }

        if (!this.keyPressed || gridCell.cell.column!.name === C.COLUMNS_NAMES.MONOMER)
          return;


        if (this.currentGridCell !== null) {
          const previousMonomerPosition = this.getMonomerPosition(this.currentGridCell);
          if (this.mode === SELECTION_MODE.INVARIANT_MAP) {
            this.modifyInvariantMapSelection(previousMonomerPosition, {
              shiftPressed: true,
              ctrlPressed: true,
            }, false);
          } else {
            const hasMutationCliffs = this.mutationCliffs
              ?.get(previousMonomerPosition.monomerOrCluster)?.get(previousMonomerPosition.positionOrClusterType)?.size;
            if (hasMutationCliffs) {
              this.modifyMutationCliffsSelection(previousMonomerPosition, {
                shiftPressed: true,
                ctrlPressed: true,
              }, false);
            }
          }
        }
        const monomerPosition = this.getMonomerPosition(gridCell);
        if (this.mode === SELECTION_MODE.INVARIANT_MAP)
          this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: true, ctrlPressed: false}, true);
        else {
          const hasMutationCliffs = this.mutationCliffs
            ?.get(monomerPosition.monomerOrCluster)?.get(monomerPosition.positionOrClusterType)?.size;
          if (hasMutationCliffs) {
            this.modifyMutationCliffsSelection(monomerPosition, {shiftPressed: true, ctrlPressed: false},
              true);
          }
        }

        grid.invalidate();
        this.repaintGridLater(grid);
      } catch (e) {
        console.error(e);
      } finally {
        this.keyPressed = false;
        if (gridCell.tableColumn?.name && gridCell.grid && gridCell.isTableCell && gridCell?.cell?.column.name != C.COLUMNS_NAMES.MONOMER &&
          !this._monomerMetaColumns.has(gridCell.cell?.column?.name) && gridCell.cell?.column.name !== C.COLUMNS_NAMES.TOTAL_COUNT)
          this.currentGridCell = DG.GridCell.fromColumnRow(gridCell.grid, gridCell.tableColumn.name, gridCell.gridRow);
        else
          this.currentGridCell = null;
      }
    });
    grid.root.addEventListener('keydown', (ev) => {
      this.keyPressed = ev.key.startsWith('Arrow');
      if (this.keyPressed)
        return;


      if (ev.key === 'Escape' || (ev.code === 'KeyA' && (ev.ctrlKey || ev.metaKey) && ev.shiftKey)) {
        if (this.mode === SELECTION_MODE.INVARIANT_MAP)
          this._invariantMapSelection = initSelection(this.positionColumns);
        else
          this._mutationCliffsSelection = initSelection(this.positionColumns);
      } else if (ev.code === 'KeyA' && (ev.ctrlKey || ev.metaKey)) {
        const positions = Object.keys(this.monomerPositionStats).filter((pos) => pos !== 'general');
        for (const position of positions) {
          const monomers = Object.keys(this.monomerPositionStats[position]!)
            .filter((monomer) => monomer !== 'general');
          for (const monomer of monomers) {
            const monomerPosition = {monomerOrCluster: monomer, positionOrClusterType: position};
            if (this.mode === SELECTION_MODE.INVARIANT_MAP)
              this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: true, ctrlPressed: false}, false);
            else {
              this.modifyMutationCliffsSelection(monomerPosition, {
                shiftPressed: true,
                ctrlPressed: false,
              }, false);
            }
          }
        }
      } else
        return;


      this.model.fireBitsetChanged(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP);
      grid.invalidate();
    });
    grid.root.addEventListener('click', (ev) => {
      const gridCell = grid.hitTest(ev.offsetX, ev.offsetY);
      if (!gridCell?.isTableCell || gridCell?.tableColumn?.name === C.COLUMNS_NAMES.MONOMER ||
        (gridCell?.tableColumn?.name && this._monomerMetaColumns.has(gridCell.tableColumn.name) || gridCell?.tableColumn?.name === C.COLUMNS_NAMES.TOTAL_COUNT)
      )
        return;


      const monomerPosition = this.getMonomerPosition(gridCell);
      if (this.mode === SELECTION_MODE.INVARIANT_MAP) {
        this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: ev.shiftKey, ctrlPressed: (ev.ctrlKey || ev.metaKey)});
        if (isSelectionEmpty(this.invariantMapSelection))
          monomerPositionDf.currentRowIdx = -1;
      } else {
        const hasMutationCliffs = this.mutationCliffs?.get(monomerPosition.monomerOrCluster)
          ?.get(monomerPosition.positionOrClusterType)?.size;
        if (hasMutationCliffs) {
          this.modifyMutationCliffsSelection(monomerPosition,
            {shiftPressed: ev.shiftKey, ctrlPressed: (ev.ctrlKey || ev.metaKey)});
        }
      }
      grid.invalidate();
    });

    setViewerGridProps(grid);
    grid.props.showRowHeader = true;

    // Monomer cell renderer overrides width settings. This way I ensure is "initially" set.
    const afterDraw = grid.onAfterDrawContent.subscribe(() => {
      const monomerGCol = grid.col(C.COLUMNS_NAMES.MONOMER)!;
      if (monomerGCol.width === AAR_CELL_WIDTH) {
        afterDraw.unsubscribe();
        return;
      }
      monomerGCol.width = AAR_CELL_WIDTH;
      for (const posCol of positionColumns) {
        const gcCol = grid.col(posCol)!;
        gcCol.width = MUTATION_CLIFFS_CELL_WIDTH;
      }
    });

    return grid;
  }

  /**
   * Gets monomer-position from MonomerPosition grid cell.
   * @param gridCell - MonomerPosition grid cell.
   * @return - monomer-position object.
   */
  getMonomerPosition(gridCell: DG.GridCell): SelectionItem {
    return {
      monomerOrCluster: gridCell.cell.dataFrame.get(C.COLUMNS_NAMES.MONOMER, gridCell!.tableRowIndex!) as string,
      positionOrClusterType: gridCell!.tableColumn!.name,
    };
  }

  private _showSearchInput = false;

  /** Renders the MonomerPosition viewer body. */
  render(): void {
    $(this.root).empty();
    if (!this.dataFrame || !this.activityColumnName || !this.sequenceColumnName) {
      this.root.appendChild(ui.divText('Please, select a sequence and activity columns in the viewer properties'));
      this._onRendered.next();
      return;
    }
    // Backward compatability with 1.16.0
    const columnProperty = this.getProperty(MONOMER_POSITION_PROPERTIES.COLOR);
    if (columnProperty) {
      columnProperty.choices = wu(grok.shell.t.columns.numerical).toArray().map((col) => col.name);
      if (columnProperty.get(this) === C.COLUMNS_NAMES.ACTIVITY_SCALED)
        columnProperty.set(this, C.COLUMNS_NAMES.ACTIVITY);
    }

    $(this.root).empty();
    let switchHost = ui.divText(VIEWER_TYPE.MOST_POTENT_RESIDUES, {id: 'pep-viewer-title'});
    if (this.name === VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP) {
      const mutationCliffsMode = ui.input.bool(SELECTION_MODE.MUTATION_CLIFFS,
        {value: this.mode === SELECTION_MODE.MUTATION_CLIFFS});
      mutationCliffsMode.root.addEventListener('click', () => {
        invariantMapMode.value = false;
        mutationCliffsMode.value = true;
        this.mode = SELECTION_MODE.MUTATION_CLIFFS;
      });
      mutationCliffsMode.setTooltip('Statistically significant changes in activity');
      const invariantMapMode = ui.input.bool(SELECTION_MODE.INVARIANT_MAP, {value: this.mode === SELECTION_MODE.INVARIANT_MAP});
      invariantMapMode.root.addEventListener('click', () => {
        mutationCliffsMode.value = false;
        invariantMapMode.value = true;
        this.mode = SELECTION_MODE.INVARIANT_MAP;
      });
      invariantMapMode.setTooltip('Number of sequences having monomer-position');
      const setDefaultProperties = (input: DG.InputBase): void => {
        $(input.root).find('.ui-input-editor').css('margin', '0px').attr('type', 'radio');
        $(input.root).find('.ui-input-description').css('padding', '0px').css('padding-right', '16px');
        $(input.captionLabel).addClass('ui-label-right');
      };
      setDefaultProperties(mutationCliffsMode);
      setDefaultProperties(invariantMapMode);

      switchHost = ui.divH([mutationCliffsMode.root, invariantMapMode.root], {id: 'pep-viewer-title'});
      $(switchHost).css('width', 'auto').css('align-self', 'center').css('max-width', '100%').css('flex-wrap', 'wrap')
        .css('height', 'auto').css('justify-content', 'center');
    }
    const viewerRoot = this.viewerGrid.root;
    viewerRoot.style.width = 'auto';
    // search icon
    const searchIcon = ui.icons.search(() => {
      this._showSearchInput = !this._showSearchInput;
      this.monomerSearchInput.input.style.display = this._showSearchInput ? 'block' : 'none';
    }, 'Toggle monomer search input visibility');

    this.monomerSearchInput.input.style.display = this._showSearchInput ? 'block' : 'none';
    $(searchIcon).addClass('pep-help-icon');
    dartLike(searchIcon.style).set('top', '3px').set('fontSize', '14px');

    const filtersHost = ui.divH([this.monomerSearchInput.input], // plural because might expand in future
      {style: {alignSelf: 'center', justifyContent: 'center', width: '100%', flexWrap: 'wrap'}});
    // targetInputsHost.style.display = this.showFilterControls ? 'flex' : 'none';
    const header = ui.divH([searchIcon, switchHost, filtersHost], {style: {alignSelf: 'center', lineHeight: 'normal', flexDirection: 'column', width: '100%'}});
    this.root.appendChild(ui.divV([header, viewerRoot]));
    this.viewerGrid?.invalidate();
    this.monomerSearchInput.fireChanged();
  }
}

/** Vertical structure activity relationship viewer */
export class MostPotentResidues extends SARViewer {
  currentGridRowIdx: number | null = null;

  /** Sets MostPotentResidues properties. */
  constructor() {
    super();
  }

  /**
   * Returns viewer name.
   * @return - viewer name.
   */
  get name(): string {
    return VIEWER_TYPE.MOST_POTENT_RESIDUES;
  }

  /** Processes attached table and sets viewer properties. */
  onTableAttached(): void {
    super.onTableAttached();
    this.render();
  }

  /**
   * Processes property changes.
   * @param property - changed property.
   */
  onPropertyChanged(property: DG.Property): void {
    super.onPropertyChanged(property);
    if (this.doRender)
      this.render();
  }

  onFilterChanged(render?: boolean, onlySetNulls = false): void {
    this._monomerPositionStats = null;
    this._invariantMapSelection = null;
    this._mutationCliffStats = null;
    this._mutationCliffsSelection = null;
    this._mutationCliffs = null;
    this._scaledActivityColumn = null;
    if (onlySetNulls)
      return;
    this._viewerGrid = null;
    const sarViewer = this.model.findViewer(VIEWER_TYPE.SEQUENCE_VARIABILITY_MAP) as MonomerPosition | null;
    if (sarViewer?.dataSource === 'Filtered')
      sarViewer.onFilterChanged(false, true);
    if (render)
      this.render();
    // do not recalculate mutation cliffs on filter change for MostPotentResidues viewer
  }

  /**
   * Creates most potent residues dataframe to be used in MostPotentResidues grid.
   * @return - most potent residues dataframe.
   */
  createMostPotentResiduesDf(): DG.DataFrame {
    const monomerPositionStatsEntries = Object.entries(this.monomerPositionStats) as [string, PositionStats][];
    const posData: number[] = new Array(monomerPositionStatsEntries.length - 1);
    const monomerData: string[] = new Array(posData.length);
    const mdData: number[] = new Array(posData.length);
    const pValData: (number | null)[] = new Array(posData.length);
    const countData: number[] = new Array(posData.length);
    const ratioData: number[] = new Array(posData.length);
    const meanData: number[] = new Array(posData.length);
    const aggrColumnEntries = this.getTotalViewerAggColumns();
    const aggColNames = aggrColumnEntries.map(([colName, aggFn]) => getAggregatedColName(aggFn, colName));
    const aggrColsData = new Array<Array<number>>(aggColNames.length);
    aggColNames.forEach(((_, idx) => aggrColsData[idx] = new Array<number>(posData.length)));
    let i = 0;
    for (const [position, positionStats] of monomerPositionStatsEntries) {
      const generalPositionStats = positionStats.general;
      if (!generalPositionStats)
        continue;


      if (Object.entries(positionStats).length === 1)
        continue;


      const filteredMonomerStats: [string, StatsItem][] = [];
      for (const [monomer, monomerStats] of Object.entries(positionStats)) {
        if (monomer === 'general')
          continue;


        if ((monomerStats as StatsItem).count > 1 && ((monomerStats as StatsItem).pValue == null || ((monomerStats as StatsItem).pValue ?? 1) <= 0.05))
          filteredMonomerStats.push([monomer, monomerStats as StatsItem]);


        if ((monomerStats as StatsItem).pValue === generalPositionStats.minPValue)
          filteredMonomerStats.push([monomer, monomerStats as StatsItem]);
      }

      let maxEntry: [string, StatsItem] | null = null;
      if (filteredMonomerStats.length === 0)
        maxEntry = Object.entries(positionStats).find(([monomer, _]) => monomer != 'general') as [string, StatsItem] | null;


      // depending on the chosen target for activity, we might want to prioritize higher or lower activity.
      for (const [monomer, monomerStats] of filteredMonomerStats) {
        if (maxEntry === null ||
          (this.activityTarget === C.ACTIVITY_TARGET.HIGH && maxEntry[1].meanDifference < monomerStats.meanDifference) || // if we want to prioritize higher activity
          (this.activityTarget === C.ACTIVITY_TARGET.LOW && maxEntry[1].meanDifference > monomerStats.meanDifference) // if we want to prioritize lower activity
        )
          maxEntry = [monomer, monomerStats];
      }

      if (maxEntry === null)
        continue;


      posData[i] = parseInt(position);
      monomerData[i] = maxEntry![0];
      mdData[i] = maxEntry![1].meanDifference;
      pValData[i] = maxEntry![1].pValue;
      countData[i] = maxEntry![1].count;
      ratioData[i] = maxEntry![1].ratio;
      meanData[i] = maxEntry![1].mean;

      const stats = this.monomerPositionStats[position][maxEntry![0]];
      const mask = DG.BitSet.fromBytes(stats.mask.buffer.buffer as ArrayBuffer, this.model.df.col(this.activityColumnName)!.length);
      for (let j = 0; j < aggColNames.length; j++) {
        const [colName, aggFn] = aggrColumnEntries[j];
        aggrColsData[j][i] = getAggregatedValue(this.model.df.getCol(colName), aggFn, mask);
      }
      ++i;
    }

    posData.length = i;
    monomerData.length = i;
    mdData.length = i;
    pValData.length = i;
    countData.length = i;
    ratioData.length = i;
    meanData.length = i;

    const mprDf = DG.DataFrame.create(i);
    const mprDfCols = mprDf.columns;
    mprDfCols.add(DG.Column.fromList(DG.TYPE.INT, C.COLUMNS_NAMES.POSITION, posData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.STRING, C.COLUMNS_NAMES.MONOMER, monomerData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.FLOAT, C.COLUMNS_NAMES.MEAN_DIFFERENCE, mdData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.FLOAT, C.COLUMNS_NAMES.MEAN, meanData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.FLOAT, C.COLUMNS_NAMES.P_VALUE, pValData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.INT, C.COLUMNS_NAMES.COUNT, countData));
    mprDfCols.add(DG.Column.fromList(DG.TYPE.FLOAT, C.COLUMNS_NAMES.RATIO, ratioData));
    aggColNames.forEach((it, idx) => mprDfCols.add(DG.Column.fromList(DG.TYPE.FLOAT, it, aggrColsData[idx])));

    return mprDf;
  }

  /**
   * Builds MostPotentResidues interactive grid.
   * @return - MostPotentResidues grid.
   */
  createViewerGrid(): DG.Grid {
    const mprDf = this.createMostPotentResiduesDf();
    const grid = mprDf.plot.grid();
    grid.sort([C.COLUMNS_NAMES.POSITION]);
    const pValGridCol = grid.col(C.COLUMNS_NAMES.P_VALUE)!;
    pValGridCol.format = '#.000';
    pValGridCol.name = 'P-value';
    const monomerCol = mprDf.getCol(C.COLUMNS_NAMES.MONOMER);

    // Setting Monomer column renderer
    CR.setMonomerRenderer(monomerCol, this.alphabet, true);
    this.propagateCanonicalizerTag(monomerCol);
    grid.onCellRender.subscribe(
      (args: DG.GridCellRenderArgs) => renderCell(args, this, false));

    grid.onCellTooltip((gridCell: DG.GridCell, x: number, y: number) => {
      if (!gridCell.isTableCell) {
        this.model.unhighlight();
        return true;
      }
      const monomerPosition = this.getMonomerPosition(gridCell);
      this.model.highlight(monomerPosition, this.monomerPositionStats);

      if (gridCell.tableColumn?.name === C.COLUMNS_NAMES.MONOMER)
        monomerPosition.positionOrClusterType = C.COLUMNS_NAMES.MONOMER;
      else if (gridCell.tableColumn?.name !== C.COLUMNS_NAMES.MEAN_DIFFERENCE)
        return false;


      const columnEntries = this.getTotalViewerAggColumns();
      const aggrValues = gridCell.tableRowIndex == null ? undefined :
        getAggregatedColumnValuesFromDf(gridCell.grid.dataFrame!, gridCell.tableRowIndex, columnEntries, {});
      return showTooltip(this.model.df, this.getScaledActivityColumn(), columnEntries,
        {
          fromViewer: true, isMostPotentResidues: true, monomerPosition, x, y, mpStats: this.monomerPositionStats,
          aggrColValues: aggrValues,
        });
    });
    this.onCurrentGridCellChanged(grid, (gridCell: DG.GridCell) => {
      try {
        if (gridCell.gridRow === -1) {
          this._mutationCliffsSelection = initSelection(this.positionColumns);
          this._invariantMapSelection = initSelection(this.positionColumns);
          this.model.fireBitsetChanged(VIEWER_TYPE.MOST_POTENT_RESIDUES);
          grid.invalidate();
          return;
        }

        if ((this.keyPressed && mprDf.currentCol.name !== C.COLUMNS_NAMES.MEAN_DIFFERENCE) || !this.keyPressed)
          return;


        const monomerPosition = this.getMonomerPosition(gridCell);
        if (this.currentGridRowIdx !== null) {
          const previousMonomerPosition = this.getMonomerPosition(grid.cell('Diff', this.currentGridRowIdx));
          this.modifyInvariantMapSelection(previousMonomerPosition, {
            shiftPressed: true,
            ctrlPressed: true,
          }, false);
        }
        const hasMutationCliffs = this.mutationCliffs?.get(monomerPosition.monomerOrCluster)
          ?.get(monomerPosition.positionOrClusterType)?.size;
        if (hasMutationCliffs)
          this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: true, ctrlPressed: false});


        grid.invalidate();
      } finally {
        this.keyPressed = false;
        this.currentGridRowIdx = gridCell.gridRow;
      }
    });
    grid.root.addEventListener('keydown', (ev) => {
      this.keyPressed = ev.key.startsWith('Arrow');
      if (this.keyPressed)
        return;


      if (ev.key === 'Escape' || (ev.code === 'KeyA' && (ev.ctrlKey || ev.metaKey) && ev.shiftKey))
        this._mutationCliffsSelection = initSelection(this.positionColumns);
      else if (ev.code === 'KeyA' && (ev.ctrlKey || ev.metaKey)) {
        for (let rowIdx = 0; rowIdx < mprDf.rowCount; ++rowIdx) {
          const monomerPosition = this.getMonomerPosition(grid.cell('Diff', rowIdx));
          this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: true, ctrlPressed: false}, false);
        }
      } else
        return;


      this.model.fireBitsetChanged(VIEWER_TYPE.MOST_POTENT_RESIDUES);
      grid.invalidate();
    });
    grid.root.addEventListener('mouseleave', (_ev) => this.model.unhighlight());
    grid.root.addEventListener('click', (ev) => {
      const gridCell = grid.hitTest(ev.offsetX, ev.offsetY);
      if (!gridCell?.isTableCell || gridCell!.tableColumn!.name !== C.COLUMNS_NAMES.MEAN_DIFFERENCE)
        return;


      const monomerPosition = this.getMonomerPosition(gridCell);

      const hasInvariants = this.monomerPositionStats?.[monomerPosition.positionOrClusterType]?.[monomerPosition.monomerOrCluster]?.count;
      if (!hasInvariants)
        return;


      this.modifyInvariantMapSelection(monomerPosition, {shiftPressed: ev.shiftKey, ctrlPressed: (ev.ctrlKey || ev.metaKey)});
      grid.invalidate();
    });

    setViewerGridProps(grid);
    const mdCol: DG.GridColumn = grid.col(C.COLUMNS_NAMES.MEAN_DIFFERENCE)!;
    mdCol.name = 'Diff';
    // Monomer cell renderer overrides width settings. This way I ensure is "initially" set.
    const afterDraw = grid.onAfterDrawContent.subscribe(() => {
      const monomerGCol = grid.col(C.COLUMNS_NAMES.MONOMER)!;
      if (monomerGCol.width === AAR_CELL_WIDTH) {
        mdCol.width = MUTATION_CLIFFS_CELL_WIDTH;
        afterDraw.unsubscribe();
        return;
      }
      monomerGCol.width = AAR_CELL_WIDTH;
      mdCol.width = MUTATION_CLIFFS_CELL_WIDTH;
    });

    return grid;
  }

  /**
   * Gets monomer-position from MostPotentResidues grid cell.
   * @param gridCell - MostPotentResidues grid cell.
   * @return - monomer-position object.
   */
  getMonomerPosition(gridCell: DG.GridCell): SelectionItem {
    return {
      monomerOrCluster: gridCell.cell.dataFrame.get(C.COLUMNS_NAMES.MONOMER, gridCell!.tableRowIndex!),
      positionOrClusterType: `${gridCell.cell.dataFrame.get(C.COLUMNS_NAMES.POSITION, gridCell!.tableRowIndex!)}`,
    };
  }

  /** Renders the MostPotentResidues viewer body. */
  render(): void {
    $(this.root).empty();
    if (!this.dataFrame || !this.activityColumnName || !this.sequenceColumnName) {
      this.root.appendChild(ui.divText('Please, select a sequence and activity columns in the viewer properties'));
      this._onRendered.next();
      return;
    }

    const viewerRoot = this.viewerGrid.root;
    viewerRoot.style.width = 'auto';

    this.root.appendChild(ui.divV([viewerRoot]));
    this.viewerGrid?.invalidate();
  }
}

/**
 * Renders SARViewer grid cells.
 * @param args - grid cell render arguments.
 * @param viewer - viewer instance.
 * @param isInvariantMap - flag indicating if viewr is operating in invariant map mode.
 */
function renderCell(args: DG.GridCellRenderArgs, viewer: SARViewer, isInvariantMap?: boolean): void {
  const renderColNames = [...viewer.positionColumns.map((col) => col.name), C.COLUMNS_NAMES.MEAN_DIFFERENCE];
  const canvasContext = args.g;
  const bound = args.bounds;

  canvasContext.save();
  canvasContext.beginPath();
  canvasContext.rect(bound.x, bound.y, bound.width, bound.height);
  canvasContext.clip();

  // Hide row column
  const cell = args.cell;
  // if (cell.isRowHeader && cell.gridColumn.visible) {
  //   cell.gridColumn.visible = false;
  //   args.preventDefault();
  //   canvasContext.restore();
  //   return;
  // }

  const tableColName = cell.tableColumn?.name;
  const tableRowIndex = cell.tableRowIndex!;
  if (!cell.isTableCell || renderColNames.indexOf(tableColName!) === -1) {
    canvasContext.restore();
    return;
  }

  const gridTable = cell.grid.table;
  const currentMonomer: string = gridTable.get(C.COLUMNS_NAMES.MONOMER, tableRowIndex);
  const currentPosition: string = tableColName !== C.COLUMNS_NAMES.MEAN_DIFFERENCE ? tableColName :
    gridTable.get(C.COLUMNS_NAMES.POSITION, tableRowIndex).toFixed();
  const currentPosStats = viewer.monomerPositionStats[currentPosition];

  if (!currentPosStats![currentMonomer]) {
    args.preventDefault();
    canvasContext.restore();
    return;
  }

  if (isInvariantMap) {
    const value = currentPosStats![currentMonomer]!.aggValue ?? currentPosStats![currentMonomer]!.count;
    const positionCol = viewer.positionColumns.find((col) => col.name === currentPosition)!;
    const colorCache: { [_: string]: number } = positionCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] ?? {};
    let color: number = DG.Color.white;
    // const colorColStats = colorCol!.stats;
    if (colorCache[currentMonomer] != null)
      color = colorCache[currentMonomer];
    else if (viewer instanceof MonomerPosition) {
      viewer.cacheInvariantMapColors();
      color = (positionCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] ?? {})[currentMonomer] ?? DG.Color.white;
    }
    // } else {
    //   const positionColData = positionCol.getRawData();
    //   const positionColCategories = positionCol.categories;

    //   const colorColData = colorCol!.getRawData();
    //   const colorValuesIndexes: number[] = [];
    //   for (let i = 0; i < positionCol.length; ++i) {
    //     if (positionColCategories[positionColData[i]] === currentMonomer)
    //       colorValuesIndexes.push(i);
    //   }
    //   const cellColorDataCol = DG.Column.float('color', colorValuesIndexes.length)
    //     .init((i) => colorColData[colorValuesIndexes[i]]);
    //   let aggColor = cellColorDataCol.aggregate(colorAgg!);
    //   // if the target activity is low, we might wat to reverse the color scale
    //   if (viewer.activityTarget === C.ACTIVITY_TARGET.LOW)
    //     aggColor = colorColStats.max - aggColor + colorColStats.min;
    //   color = DG.Color.scaleColor(aggColor, colorColStats.min, colorColStats.max);
    //   colorCache[currentMonomer] = aggColor;
    //   positionCol.temp[C.TAGS.INVARIANT_MAP_COLOR_CACHE] = colorCache;
    // }

    CR.renderInvariantMapCell(canvasContext, currentMonomer, currentPosition,
      (viewer as MonomerPosition).invariantMapSelection, value, bound, color);
  } else
    CR.renderMutationCliffCell(canvasContext, currentMonomer, currentPosition, viewer, bound);


  args.preventDefault();
  canvasContext.restore();
}

/**
 * Sets common grid properties.
 * @param grid - viewer grid.
 */
function setViewerGridProps(grid: DG.Grid): void {
  const gridProps = grid.props;
  gridProps.allowEdit = false;
  gridProps.allowRowSelection = false;
  gridProps.allowBlockSelection = false;
  gridProps.allowColSelection = false;
  gridProps.showRowHeader = false;
  gridProps.showCurrentRowIndicator = false;
  gridProps.showReadOnlyNotifications = false;
  gridProps.rowHeight = 20;
}
