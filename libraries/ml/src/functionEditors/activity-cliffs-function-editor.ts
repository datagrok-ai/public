import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ColumnInputOptions} from '@datagrok-libraries/utils/src/type-declarations';
import {DimReductionBaseEditor, DimReductionEditorOptions, DimReductionParams} from './dimensionality-reduction-editor';
import {IDimReductionParam} from '../multi-column-dimensionality-reduction/multi-column-dim-reducer';
import {MCLMethodName} from '../MCL';
import {DEFAULT_MIN_ACTIVITY_DIFFERENCE, MIN_ACTIVITY_DIFFERENCE_TOOLTIP} from '../viewers/activity-cliffs';

const ACTIVITY_COLUMN_NAME = /activ|potency|inhib|affinity|ic50|ec50|\bp?k[id]\b/i;
const ID_COLUMN_NAME = /(^|[\s_-])id$/i;

export type ActivityCliffsParams = DimReductionParams & {
    activities: DG.Column;
    similarityThreshold: number;
    minActivityDifference: number;
}

export class MCLOptions {
    maxIterations: IDimReductionParam =
    {uiName: 'Max iterations', value: 0, tooltip: `Maximum iterations for MCL process.Default is 
      0 which will construct the clusters with plain sparse matrix. Values greater than 0 will 
      perform MCL with the given number of iterations and will result in trans-cluster activity cliff lines.`};
    useWebGPU: IDimReductionParam<boolean> = {
      uiName: 'Use WebGPU', value: false, tooltip: 'Use WebGPU for MCL calculation. (Experimental)',
      type: 'boolean',
    }
    constructor() {}
}

export class ActivityCliffsEditor extends DimReductionBaseEditor {
    activitiesInput: DG.InputBase;
    activitiesInputRoot: HTMLElement;
    similarityInput: DG.InputBase;
    minActivityDifferenceInput: DG.InputBase<number | null>;

    constructor(editorSettings: DimReductionEditorOptions = {}) {
      super({...editorSettings, enableMCL: true});
      const numericalColumns = Array.from(this.tableInput.value!.columns.numericalNoDateTime);
      this.activitiesInput = ui.input.column('Activities', {table: this.tableInput.value!,
        value: ActivityCliffsEditor.getDefaultActivityColumn(numericalColumns),
        filter: (col: DG.Column) => numericalColumns.includes(col)} as ColumnInputOptions);
      this.activitiesInputRoot = this.activitiesInput.root;
      this.similarityInput = ui.input.int('Similarity cutoff', {value: 80});
      this.minActivityDifferenceInput = ui.input.float('Min activity difference',
        {value: DEFAULT_MIN_ACTIVITY_DIFFERENCE, tooltipText: MIN_ACTIVITY_DIFFERENCE_TOOLTIP});
      this.methodsParams[MCLMethodName] = new MCLOptions() as any;
    }

    onTableInputChanged() {
      super.onTableInputChanged();
      if (this.activitiesInputRoot) {
        ui.empty(this.activitiesInputRoot);
        const numericalColumns = Array.from(this.tableInput.value!.columns.numerical);
        this.activitiesInput = ui.input.column('Activities', {table: this.tableInput.value!,
          value: ActivityCliffsEditor.getDefaultActivityColumn(numericalColumns),
          filter: (col: DG.Column) => numericalColumns.includes(col)} as ColumnInputOptions);
        Array.from(this.activitiesInput.root.children).forEach((it) => this.activitiesInputRoot.append(it));
      }
    }

    /** A column named like an activity or potency (not an id, such as ChEMBL's `activity_id`), else the first float
     * one: integer columns are mostly ids, plate positions and counts. */
    static getDefaultActivityColumn(columns: DG.Column[]): DG.Column | null {
      return columns.find((col) => ACTIVITY_COLUMN_NAME.test(col.name) && !ID_COLUMN_NAME.test(col.name)) ??
        columns.find((col) => col.type === DG.COLUMN_TYPE.FLOAT || col.type === DG.COLUMN_TYPE.QNUM) ??
        columns[0] ?? null;
    }

    public getEditor(): HTMLElement {
      return ui.div([
        this.tableInput,
        this.colInputRoot,
        this.preprocessingFunctionInputRoot,
        this.preprocessingFuncSettingsDiv,
        this.activitiesInputRoot,
        this.similarityMetricInputRoot,
        this.methodInput,
        this.methodSettingsDiv,
        this.similarityMetricInputRoot,
        this.similarityInput,
        this.minActivityDifferenceInput,
      ], {style: {minWidth: '320px'}, classes: 'ui-form dim-reduction-dialog-form'});
    }

    public getParams(): ActivityCliffsParams {
      return {
        ...super.getParams(),
        activities: this.activitiesInput.value!,
        similarityThreshold: this.similarityInput.value!,
        minActivityDifference: this.minActivityDifferenceInput.value ?? DEFAULT_MIN_ACTIVITY_DIFFERENCE,
      };
    }

    public getInput() {
      return {...super.getInput(),
        activityCol: this.activitiesInput.value!.name, simThreshold: this.similarityInput.value,
        minActivityDifference: this.minActivityDifferenceInput.value};
    }

    public async applyInput(input: ReturnType<typeof this.getInput>) {
      super.applyInput(input);
      const actCol = this.tableInput.value?.col(input.activityCol);
      if (actCol)
        this.activitiesInput.value = actCol;
      this.similarityInput.value = input.simThreshold;
      // history from before the input has none
      this.minActivityDifferenceInput.value = input.minActivityDifference ?? DEFAULT_MIN_ACTIVITY_DIFFERENCE;
    }
}
