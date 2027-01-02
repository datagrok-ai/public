import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import {BaseViewApp} from '@datagrok-libraries/tutorials/src/demo-base-view';

// eslint-disable-next-line max-len
import {addColorCoding, addSparklines, createDynamicForm, getQueryParams, performChemicalPropertyPredictions, properties, setProperties, updateColumnProperties} from './admetica-utils';
import {Model, Subgroup} from './constants';
import '../css/admetica.css';

export class AdmeticaViewApp extends BaseViewApp {
  protected STORAGE_NAME: string = 'admetica-sketcher-values';
  private _gen = 0;

  // the returned function tells whether a newer calculation, another tab or a close replaced this one
  private _start(): () => boolean {
    const gen = ++this._gen;
    const run = this.run;
    return () => gen !== this._gen || run !== this.run;
  }

  constructor(parentCall: DG.FuncCall | null) {
    super(parentCall);

    this.formGenerator = () => this.customFormGenerator();
    this.uploadCachedData = () => this.customFormGenerator(true);
    this.filePath = 'System:AppData/Admetica/demo_files/mol1K-demo-app.csv';
    this.tableName = 'Admetica';
  }

  protected async processFileData(): Promise<void> {
    const outdated = this._start();
    await setProperties();
    await grok.data.detectSemanticTypes(this.tableView!.dataFrame);
    if (outdated())
      return;
    const models = properties.subgroup.flatMap((subg: Subgroup) => subg.models).map((model: Model) => model);
    const queryParams = models.map((model: Model) => model.name);
    const molCol = this.tableView!.dataFrame.columns.bySemType(DG.SEMTYPE.MOLECULE);
    if (!molCol)
      return;
    const molColName = molCol.name;
    const molIdx = this.tableView!.dataFrame.columns.names().findIndex((c) => c === molColName);
    let i = molIdx + 2;

    await addColorCoding(this.tableView!.dataFrame, queryParams);
    await addSparklines(this.tableView!.dataFrame, queryParams, i, 'ADMET');
    i += 1;

    for (const model of models)
      updateColumnProperties(this.tableView?.grid.col(model.name)!, model);

    if (outdated())
      return;

    const uniqueSubgroupNames: string[] = Array.from(
      new Set(properties.subgroup.map((subg: any) => subg.name)),
    );

    for (const subgroupName of uniqueSubgroupNames) {
      const subgroupModels = properties.subgroup
        .filter((subg: any) => subg.name === subgroupName)
        .flatMap((subg: any) => subg.models.map((model: any) => model.name));

      await addSparklines(this.tableView!.dataFrame, subgroupModels, i, subgroupName);
      i += 1;
    }

    if (outdated())
      return;
    this.tableView!.grid.scrollToCell(molColName, 0);
  }

  private async customFormGenerator(cached: boolean = false): Promise<HTMLElement | null> {
    const outdated = this._start();
    const models = await getQueryParams();
    if (outdated())
      return null;

    if (cached) {
      const sampleData = await this.loadCachedData();
      if (outdated())
        return null;
      this.tableView!.dataFrame = sampleData;
      this.tableView!.dataFrame.name = this.tableName;
    }
    else {
      try {
        await performChemicalPropertyPredictions(
          this.tableView!.dataFrame.getCol('smiles'),
          this.tableView!.dataFrame,
          models,
          undefined,
          false,
          false,
          true,
        );
      } catch (e: any) {
        const errorWidget = new DG.Widget(ui.divText(e?.message ?? String(e), 'admetica-rdkit-error'));
        return errorWidget.root;
      }
    }

    if (outdated())
      return null;
    const molIdx = this.tableView?.dataFrame.columns.names().indexOf('smiles');
    await addSparklines(this.tableView!.dataFrame, models, molIdx! + 1);

    if (outdated())
      return null;
    const form = createDynamicForm(this.tableView!.dataFrame, models, 'smiles', true);
    const ribbon = form.root.querySelector('.d4-ribbon');
    if (ribbon)
      ribbon.remove();
    return form.root;
  }

  private async loadCachedData(): Promise<DG.DataFrame> {
    const datasetPath = 'System:AppData/Admetica/demo_files/sketcher-demo-app.csv';
    const csvText = await grok.dapi.files.readAsText(datasetPath);
    const sampleData = DG.DataFrame.fromCsv(csvText);

    await grok.data.detectSemanticTypes(sampleData);
    return sampleData;
  }

  protected async setFunction() {
    const table = this.tableView!.dataFrame;
    const models = await getQueryParams();
    await performChemicalPropertyPredictions(
      table.columns.bySemType(DG.SEMTYPE.MOLECULE)!,
      table,
      models,
      undefined,
      false,
      false,
    );
  }
}
