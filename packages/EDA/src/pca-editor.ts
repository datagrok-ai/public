import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {ParamsEditorLike} from '@datagrok-libraries/utils/src/func-call-params-editor';

export type PcaParams = {
  table: DG.DataFrame | null,
  features: DG.Column[],
  components: number | null,
  center: boolean,
  scale: boolean,
};

const DEFAULT_COMPONENTS = 2;

const isFeature = (col: DG.Column) => col.isNumerical;

/** Returns an error message for the selected features, or null if PCA can run on them. */
export function pcaFeaturesError(features: DG.Column[]): string | null {
  if (features.length === 0)
    return 'Select at least one feature';
  const withMissing = features.filter((col) => col.stats.missingValueCount > 0).map((col) => `'${col.name}'`);
  if (withMissing.length === 1)
    return `The column ${withMissing[0]} has missing values`;
  if (withMissing.length > 1)
    return `The columns ${withMissing.join(', ')} have missing values`;
  return null;
}

/** Returns an error message for the given number of components, or null if it suits the features. */
export function pcaComponentsError(components: number | null, featuresCount: number): string | null {
  if (featuresCount === 0)
    return null; // reported by the features validator
  if (components === null || components < 1)
    return 'Components must be at least 1';
  if (components > featuresCount)
    return `Components must not exceed the number of features (${featuresCount})`;
  return null;
}

/** The PCA dialog: validates Components against the selected features, so OK is disabled for invalid inputs. */
export class PcaEditor implements ParamsEditorLike<PcaParams> {
  readonly tableInput: DG.InputBase<DG.DataFrame | null>;
  readonly featuresInput: DG.InputBase<DG.Column[]>;
  readonly componentsInput: DG.InputBase<number | null>;
  readonly centerInput: DG.InputBase<boolean>;
  readonly scaleInput: DG.InputBase<boolean>;
  private readonly root: HTMLElement;

  constructor(table: DG.DataFrame | null) {
    this.tableInput = ui.input.table('Table', {
      value: table ?? undefined,
      items: grok.shell.tables,
      onValueChanged: (df) => this.onTableChanged(df),
    });

    this.featuresInput = ui.input.columns('Features', {
      table: table ?? undefined,
      filter: isFeature,
      nullable: false,
      value: table ? table.columns.toList().filter(isFeature) : [],
      onValueChanged: () => this.componentsInput.validate(),
    });
    this.featuresInput.addValidator(() => pcaFeaturesError(this.featuresInput.value ?? []));

    this.componentsInput = ui.input.int('Components', {
      value: DEFAULT_COMPONENTS,
      min: 1,
      showPlusMinus: true,
      nullable: false,
      tooltipText: 'Number of components.',
    });
    this.componentsInput.addValidator(() =>
      pcaComponentsError(this.componentsInput.value, this.featuresInput.value?.length ?? 0));

    this.centerInput = ui.input.bool('Center', {
      value: false,
      tooltipText: 'Indicating whether the variables should be shifted to be zero centered.',
    });
    this.scaleInput = ui.input.bool('Scale', {
      value: false,
      tooltipText: 'Indicating whether the variables should be scaled to have unit variance.',
    });

    this.root = ui.form([this.tableInput, this.featuresInput, this.componentsInput, this.centerInput, this.scaleInput]);
    this.featuresInput.validate();
    this.componentsInput.validate();
  }

  private onTableChanged(df: DG.DataFrame | null): void {
    if (df === null)
      return;
    ui.input.setColumnsInputTable(this.featuresInput, df, isFeature);
    this.featuresInput.value = df.columns.toList().filter(isFeature);
    this.featuresInput.validate();
    this.componentsInput.validate();
  }

  getEditor(): HTMLElement {
    return this.root;
  }

  getParams(): PcaParams {
    return {
      table: this.tableInput.value,
      features: this.featuresInput.value ?? [],
      components: this.componentsInput.value,
      center: this.centerInput.value,
      scale: this.scaleInput.value,
    };
  }
}
