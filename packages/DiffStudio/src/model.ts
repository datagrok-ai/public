// Items for Model catalog

import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

// @ts-ignore
import '../css/app-styles.css';
import {DiffStudio} from './app';
import {UiOptions} from './app-types';

export type ModelInfo = {
  equations: string;
  info: string;
  uiOptions: UiOptions;
};

/** Diff Studio model  */
export class Model {
  private model: string;
  private uiOptions: UiOptions;
  private info: string;

  constructor(modelInfo: ModelInfo) {
    this.model = modelInfo.equations;
    this.uiOptions = modelInfo.uiOptions;
    this.info = modelInfo.info;
  }

  private showHelpPanel(): void {
    grok.shell.windows.context.visible = true;
    grok.shell.windows.showContextPanel = false;
    grok.shell.windows.help.visible = true;

    // Last: showing the panel switches it to the view's help, which would replace the demo info
    const helpMD = ui.markdown(this.info);
    helpMD.classList.add('diff-studio-demo-app-div-md');
    grok.shell.windows.help.showHelp(ui.div([helpMD], 'diff-studio-demo-app-div-help'));
  }

  public run(): Promise<void> {
    const solver = new DiffStudio(true, undefined, undefined, undefined, this.uiOptions);
    return solver.runModel(this.model);
  }

  public async runDemo(): Promise<void> {
    const solver = new DiffStudio(true, undefined, undefined, undefined, this.uiOptions);
    await solver.runModel(this.model);
    this.showHelpPanel();
  }
}; // Model
