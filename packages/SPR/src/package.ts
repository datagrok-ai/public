import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {DF_TAG_NAMES} from './parsers/constants';
import {isX100Content, parseX100Content} from './parsers/x100-parser';
import {isT200Content, parseT200Content} from './parsers/t200-parser';
import {isBlrBytes, parseBlrContent} from './parsers/blr-parser';
import {discoverLayoutFile, LayoutDiscoveryResult, readLayoutXlsx, mergeLayoutMetadata} from './parsers/layout-reader';
import {attachSensorgram} from './sensorgram-viewer';
import {
  addLayoutRibbon,
  buildContextPanelWidget,
  isSprSensorgramColumn,
  markX100SensorgramDf,
} from './layout-attach';
import {setBindingPackage} from './crux/binding-service';
import {attachKinetics, fitAndShow, givenWindow, kineticsOptions, sensorgramOf} from './kinetics/attach-kinetics';
import {buildKineticsDf} from './kinetics/kinetics-df';
import {runKinetics} from './kinetics/run-kinetics';
import {KineticModel} from './kinetics/types';

export const _package = new DG.Package();
setBindingPackage(_package);
export * from './package.g';

/** Adds the long DF + sensorgram + wide DF to the shell. Shared by every successful parse.
 *  The scatter plot is an enhancement, not a precondition: catching here keeps the wide
 *  view reachable even if `attachSensorgram` throws on a hostile concentration column.
 *  Views are named by the source file's stem. Kinetics attach last: the fit runs in a worker
 *  after the views have painted. Returns the long-DF view so callers can attach format-specific
 *  UI (e.g. the X100 layout ribbon). */
function openSensorgramViews(longDf: DG.DataFrame, wideDf: DG.DataFrame, stem: string): DG.TableView {
  longDf.name = `${stem} Sensorgram`;
  wideDf.name = `${stem} Wide`;
  const tv = grok.shell.addTableView(longDf);
  tv.name = `${stem} — Sensorgram`;
  try {
    attachSensorgram(tv);
  } catch (e) {
    console.error('SPR: Failed to attach sensorgram scatter plot:', e);
    grok.shell.warning(`SPR: Sensorgram scatter plot unavailable (${describeError(e)}). ` +
      'Long-format and wide-format grids are still open.');
  }
  grok.shell.addTableView(wideDf).name = `${stem} — Wide`;
  grok.shell.v = tv;
  try {
    attachKinetics(tv, stem);
  } catch (e) {
    console.error('SPR: Failed to set up kinetics:', e);
  }
  return tv;
}

/** The file name without its extension: what the views of an import are named after. */
function fileStem(name: string): string {
  return name.replace(/\.[^.]+$/, '');
}

/** Builds a human-readable error string from any thrown value. */
function describeError(e: unknown): string {
  return e instanceof Error ? e.message : String(e);
}

/** Emits a warning describing why no layout XLSX could be merged. */
function warnLayoutMissing(discovery: LayoutDiscoveryResult): void {
  if (discovery.listError) {
    console.warn('SPR: Failed to list sibling files in', discovery.folderPath, discovery.listError);
    grok.shell.warning(
      `SPR: Could not search for layout XLSX in ${discovery.folderPath}. ` +
      'Concentration and Analyte columns will be empty.');
  } else if (discovery.folderPath === null) {
    grok.shell.warning(
      'SPR: File has no server path, so no layout XLSX could be discovered. ' +
      'Concentration and Analyte columns will be empty.');
  } else if (discovery.xlsxSiblings.length === 0) {
    grok.shell.warning(
      `SPR: No XLSX files found in ${discovery.folderPath}. ` +
      'Place a "<run>_layout.xlsx" next to the CSV to populate Concentration and Analyte.');
  } else {
    grok.shell.warning(
      `SPR: No layout XLSX matched in ${discovery.folderPath} ` +
      `(found: ${discovery.xlsxSiblings.join(', ')}). Concentration and Analyte columns will be empty.`);
  }
}

/** Wraps async work in the placeholder-view lifecycle: close on success, show the error inline on failure. */
function runInPlaceholder(view: DG.View, label: string, work: () => Promise<void>): void {
  work().then(() => view.close()).catch((e) => {
    console.error(`SPR: Error processing ${label} file:`, e);
    view.root.appendChild(ui.divText(`Error processing ${label} file: ${describeError(e)}`));
  });
}

export class SPRPackage {
  // Check functions -- string content, used by fileViewer/fileHandler's fileViewerCheck
  @grok.decorators.func({
    name: 'checkIsBiacoreX100',
    description: 'Checks if CSV content is a Biacore X100 export',
  })
  static checkIsBiacoreX100(content: string): boolean {
    return isX100Content(content);
  }

  @grok.decorators.func({
    name: 'checkIsBiacoreT200',
    description: 'Checks if TXT content is a Biacore T200 export',
  })
  static checkIsBiacoreT200(content: string): boolean {
    return isT200Content(content);
  }

  // Predicate consumed by `condition` on `sprLayoutPanel`. Keeps the widget scoped
  // to columns we tagged in `markX100SensorgramDf`, so it doesn't leak to other tables.
  @grok.decorators.func({
    name: 'isSprSensorgramColumn',
    description: 'True for columns belonging to an SPR sensorgram long-format DataFrame.',
  })
  static isSprSensorgramColumn(col: DG.Column): boolean {
    return isSprSensorgramColumn(col);
  }

  // Context-panel widget: status + "Attach layout..." button. Renders whenever the user
  // selects a sensorgram column in the grid (column tag matches via `condition`).
  @grok.decorators.panel({
    name: 'SPR Layout',
    condition: 'SPR:isSprSensorgramColumn(col)',
  })
  static sprLayoutPanel(col: DG.Column): DG.Widget {
    return buildContextPanelWidget(col);
  }

  // fileViewer: Alt-O and file share -- receives FileInfo, can discover layout XLSX
  @grok.decorators.fileViewer({fileViewer: 'csv', fileViewerCheck: 'SPR:checkIsBiacoreX100'})
  static previewBiacoreX100(file: DG.FileInfo): DG.View {
    const view = DG.View.create();
    view.name = 'SPR Sensorgram';
    runInPlaceholder(view, 'X100', async () => {
      const content = await file.readAsString();
      const {longDf, wideDf, cycleNumbers} = parseX100Content(content);

      // Mark before any merge attempt so the ribbon + context-panel widget render even when
      // the auto-discovery branch can't find an XLSX -- otherwise the "Attach layout..." UI
      // would be invisible exactly when the user needs it most.
      markX100SensorgramDf(longDf, wideDf, cycleNumbers);

      // Layout XLSX merge from same folder
      try {
        const discovery = await discoverLayoutFile(file);
        if (discovery.layoutFile) {
          const xlsxBytes = await discovery.layoutFile.readAsBytes();
          const metadata = await readLayoutXlsx(xlsxBytes);
          mergeLayoutMetadata(longDf, wideDf, metadata, cycleNumbers, discovery.layoutFile.fileName);
        } else
          warnLayoutMissing(discovery);
      } catch (e) {
        console.warn('SPR: Layout merge error:', e);
      }

      const tv = openSensorgramViews(longDf, wideDf, fileStem(file.name));
      addLayoutRibbon(tv);
    });
    return view;
  }

  // fileViewer: Alt-O and file share for T200
  @grok.decorators.fileViewer({fileViewer: 'txt', fileViewerCheck: 'SPR:checkIsBiacoreT200'})
  static previewBiacoreT200(file: DG.FileInfo): DG.View {
    const view = DG.View.create();
    view.name = 'SPR Sensorgram';
    runInPlaceholder(view, 'T200', async () => {
      const content = await file.readAsString();
      const {longDf, wideDf} = parseT200Content(content);
      openSensorgramViews(longDf, wideDf, fileStem(file.name));
    });
    return view;
  }

  // fileViewer: Alt-O and file share for a Biacore T200 Control result file (.blr). Binary, so
  // there is no fileHandler: drag-and-drop hands the handler a string. The extension is Biacore's
  // own, and `isBlrBytes` still guards the parse.
  @grok.decorators.fileViewer({fileViewer: 'blr'})
  static previewBiacoreBlr(file: DG.FileInfo): DG.View {
    const view = DG.View.create();
    view.name = 'SPR Sensorgram';
    runInPlaceholder(view, 'Biacore .blr', async () => {
      const bytes = new Uint8Array(await file.readAsBytes());
      if (!isBlrBytes(bytes))
        throw new Error('not a Biacore result file (no compound-file signature)');
      const {longDf, wideDf} = parseBlrContent(bytes);
      const units = longDf.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS);
      if (units !== 'M') {
        grok.shell.warning(`SPR: ${file.name} states its concentrations in "${units}", which is not a molar unit. ` +
          'They are kept as written, and KD is reported in that unit.');
      }
      openSensorgramViews(longDf, wideDf, fileStem(file.name));
    });
    return view;
  }

  // fileHandler: drag-and-drop for T200 TXT (no CSV fileHandler -- conflicts with built-in CSV handler).
  // Opens views directly and returns [] so the platform's default post-processing doesn't double-open them.
  @grok.decorators.fileHandler({ext: 'txt', fileViewerCheck: 'SPR:checkIsBiacoreT200'})
  static async importBiacoreT200(fileContent: string): Promise<DG.DataFrame[]> {
    try {
      const {longDf, wideDf} = parseT200Content(fileContent);
      openSensorgramViews(longDf, wideDf, 'SPR');
    } catch (e) {
      console.error('SPR: Error processing T200 file:', e);
      grok.shell.warning(`SPR: Failed to parse T200 file: ${describeError(e)}`);
    }
    return [];
  }

  @grok.decorators.func({
    name: 'fitKinetics',
    // one literal: the wrapper generator drops a description joined with +
    description: 'Global kinetic fit of a sensorgram: ka, kd, KD with its 95% interval, Rmax and QC per analyte',
  })
  static async fitKinetics(
    @grok.decorators.param({options: {
      description: 'A sensorgram long table (Time, Response, Cycle, Concentration, Analyte)'}})
      sensorgram: DG.DataFrame,
    @grok.decorators.param({type: 'string', options: {initialValue: 'one_to_one',
      choices: ['one_to_one', 'one_to_one_mtl', 'one_to_one_if', 'two_to_one', 'heterogeneous_ligand']}}) model: string,
    @grok.decorators.param({type: 'double', options: {optional: true,
      description: 'Injection start, s (detected if empty)'}})
      injectionStart?: number,
    @grok.decorators.param({type: 'double', options: {optional: true,
      description: 'Injection end, s (detected if empty)'}})
      injectionEnd?: number,
  ): Promise<DG.DataFrame> {
    const options = kineticsOptions(sensorgram);
    options.model = (model || 'one_to_one') as KineticModel;
    if (injectionStart != null || injectionEnd != null)
      options.window = givenWindow(sensorgram, injectionStart, injectionEnd);
    const run = await runKinetics(sensorgram, options);
    return buildKineticsDf(run.result, run.units, `${sensorgram.name} Kinetics`);
  }

  @grok.decorators.func({
    name: 'refitKinetics',
    description: 'Re-runs the last kinetic fit of the current sensorgram, or of the one a Kinetics table is from',
  })
  static async refitKinetics(): Promise<void> {
    const df = sensorgramOf(grok.shell.t);
    if (df)
      await fitAndShow(df);
    else
      grok.shell.warning('SPR: open a sensorgram, or the Kinetics table of an open one, to re-fit it');
  }
}
