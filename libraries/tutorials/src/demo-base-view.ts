import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import '../css/demo.css';
import {Subscription} from 'rxjs';
import {FileInputUtils} from './utils/file-input-utils';

interface ISplash {
  close: () => void;
  el: HTMLElement;
}

let idx = 0;

export abstract class BaseViewApp {
  protected abstract STORAGE_NAME: string;
  protected readonly KEY = 'sketcherValue';

  parentCall: DG.FuncCall | null;
  tableView?: DG.TableView;
  container: HTMLElement = ui.divH([], {classes: 'demo-app-container'});
  formContainer: HTMLElement = ui.box(null, {classes: 'demo-content-container', style: {height: '100%'}});
  modeContainer: HTMLElement = ui.box(null, {classes: 'demo-mode-container', style: {height: '100%'}});
  sketcherDiv: HTMLElement = ui.div([], {classes: 'demo-content-container', style: {border: 'none'}});
  sketcherInstance: grok.chem.Sketcher | undefined;
  sketcher?: HTMLElement;

  filePath: string = '';
  addPath: boolean = true;
  addTabControl: boolean = true;
  persistSketcherValue: boolean = true;
  mode: string = 'sketch';
  tableName: string = '';
  target: DG.ChoiceInput<string | null> | null = null;

  sketcherValue: { [k: string]: string } = {'aspirin': 'CC(Oc1ccccc1C(O)=O)=O'};
  runningProcesses: (() => Promise<void>)[] = [];
  subs: Subscription[] = [];

  private debounceTimeout: number | null = null;
  /** Number of the current calculation; the result of an older one is not shown. */
  protected run = 0;
  private closed = false;
  private lastFile?: File;
  private uploaded?: {table: DG.DataFrame, state: 'new' | 'calculating' | 'calculated' | 'failed'};

  constructor(parentCall: DG.FuncCall | null) {
    this.parentCall = parentCall;

    const styleSheet = document.styleSheets[0];
    styleSheet.insertRule(`
      @keyframes fadeIn {
        from { opacity: 0; }
        to { opacity: 1; }
      }
    `, styleSheet.cssRules.length);

    this.container.appendChild(this.modeContainer);
    this.container.appendChild(this.formContainer);
  }

  /** Generate a form based on user input. */
  protected async formGenerator(): Promise<HTMLElement | null> {
    return null;
  }

  /** Called when a file is processed. */
  protected async setFunction(): Promise<void> {}

  /** Aborts any ongoing processing. */
  protected async abort(): Promise<void> {}

  /** Uploads cached data if available. */
  protected async uploadCachedData(): Promise<HTMLElement | null> {
    return null;
  }

  protected cached(): boolean {
    return true;
  }

  /** Adds custom elements to the form. */
  protected async customInit(): Promise<void> {}

  async init(): Promise<void> {
    await grok.functions.call('Chem:initChemAutostart');
    this.sketcherInstance = new grok.chem.Sketcher();
    const [name, defaultSmiles] = Object.entries(this.sketcherValue)[0];
    const storedSmiles = (this.persistSketcherValue ?
      grok.userSettings.getValue(this.STORAGE_NAME, this.KEY) :
      null) ?? defaultSmiles;

    this.sketcherInstance.onChanged.subscribe(async () => {
      const newSmiles: string = this.sketcherInstance!.getSmiles();
      this.sketcherInstance!.molInput.value = (newSmiles !== defaultSmiles) ? '' : name;
      if (this.persistSketcherValue)
        grok.userSettings.put(this.STORAGE_NAME, {[this.KEY]: newSmiles});
      await this.onChanged(newSmiles);
    });

    this.sketcherInstance.molInput.value = name;
    this.sketcherInstance.setSmiles(storedSmiles);
    this.sketcher = this.sketcherInstance.root;
    this.sketcherDiv.appendChild(this.sketcher);

    if (this.addTabControl) {
      const modeTabs: DG.TabControl = ui.tabControl();
      modeTabs.onTabChanged.subscribe((tab: DG.TabPane) => this.handleModeChange(tab));
      modeTabs.addPane('Sketch', () => this.createSketchPane());
      modeTabs.addPane('File', () => this.fileInputPane());
      this.modeContainer.appendChild(modeTabs.root);
    } else {
      this.mode = 'sketch';
      this.modeContainer.appendChild(this.createSketchPane());
    }

    await this.customInit();
    this.prepareTableView();
    this.addSubs();
  }

  private async handleModeChange(tab: DG.TabPane): Promise<void> {
    this.mode = tab.header.innerText.split(' ')[0].toLowerCase();
    this.startRun();
    this.clearTable();
    this.clearForm();

    if (this.mode === 'sketch')
      this.activateSketchMode();
    else
      this.activateFileMode();
  }

  private activateSketchMode(): void {
    this.formContainer.style.visibility = 'visible';
    this.formContainer.style.position = 'relative';

    if (this.tableView?.grid) {
      this.tableView.grid.root.style.visibility = 'hidden';
      this.tableView.dockManager.dock(this.container, DG.DOCK_TYPE.TOP, null, '', 0.99);
    }

    this.sketcherInstance!.onChanged.next();
  }

  private createSketchPane(): HTMLElement {
    this.mode = 'sketch';
    this.formContainer.style.visibility = 'visible';
    this.formContainer.style.position = 'relative';

    if (this.tableView?.grid) {
      this.tableView.grid.root.style.visibility = 'hidden';
      this.tableView.dockManager.dock(this.container, DG.DOCK_TYPE.TOP, null, '', 0.99);
    }

    return this.sketcherDiv;
  }

  private fileInputPane(): HTMLElement {
    this.mode = 'file';
    this.formContainer.style.visibility = 'hidden';
    this.formContainer.style.position = 'absolute';
    return FileInputUtils.createFileInputPane(async (file: File) => await this.processFile(file));
  }

  private prepareTableView() {
    const table = DG.DataFrame.create(1);
    this.tableView = DG.TableView.create(table, false);
    if (this.parentCall)
      this.tableView.parentCall = this.parentCall;

    this.tableView.dataFrame.name = this.tableName;
    const name = `${this.tableName}_${++idx}`;
    this.tableName = name;

    setTimeout(async () => {
      this.tableView!._onAdded();
      this.tableView!.dataFrame.currentRowIdx = 0;
      this.tableView!.grid.root.style.visibility = 'hidden';
      await this.refresh(table, this.container, 0.99);
      if (this.addPath)
        this.tableView!.path = '';
    }, 300);
  }

  private clearTable() {
    if (this.tableView) {
      this.tableView.dataFrame = DG.DataFrame.create(1);
      this.tableView.dataFrame.name = this.tableName;
    }
  }

  private clearForm() {
    const choiceElement = this.formContainer.querySelector('.d4-flex-row.ui-div');
    choiceElement?.remove();
    ui.empty(this.formContainer);
    if (choiceElement)
      this.formContainer.appendChild(choiceElement);
  }

  /** Cancels the pending calculation and outdates the running one. */
  private startRun(): number {
    if (this.debounceTimeout)
      clearTimeout(this.debounceTimeout);
    return ++this.run;
  }

  async onChanged(smiles: string) {
    const run = this.startRun();
    if (this.closed)
      return;
    if (!smiles) {
      this.clearForm();
      return;
    }

    this.debounceTimeout = window.setTimeout(async () => {
      if (this.abort && this.runningProcesses.length > 0) {
        await this.abort();
        this.runningProcesses = [];
        if (run !== this.run)
          return;
      }

      const newProcessAbort = this.addNewProcess(smiles, run);
      this.runningProcesses.push(newProcessAbort);

      try {
        await newProcessAbort();
      } finally {
        this.runningProcesses = this.runningProcesses.filter((proc) => proc !== newProcessAbort);
      }
    }, 1000);
  }

  private addNewProcess(smiles: string, run: number): () => Promise<void> {
    return async () => {
      if (!this.tableView) return;

      this.clearTable();
      const {dataFrame, grid} = this.tableView;

      const col = dataFrame.columns.getOrCreate('smiles', DG.TYPE.STRING);
      await grok.data.detectSemanticTypes(dataFrame);
      if (run !== this.run)
        return;
      col.set(0, smiles);
      col.semType = DG.SEMTYPE.MOLECULE;
      dataFrame.currentCell = dataFrame.cell(0, 'smiles');
      grok.shell.o = DG.SemanticValue.fromTableCell(dataFrame.currentCell);

      const isCachedUploadAvailable =
        typeof this.uploadCachedData === 'function' &&
        smiles === Object.values(this.sketcherValue)[0] &&
        this.cached();

      const splashScreen = this.buildSplash(this.formContainer, 'Calculating...');

      let form: HTMLElement | null = null;
      try {
        if (isCachedUploadAvailable)
          form = await this.uploadCachedData();
        else if (this.formGenerator)
          form = await this.formGenerator();
        else
          console.warn('No form generator provided.');
      } catch (e) {
        form = ui.divText('The calculation failed');
        throw e;
      } finally {
        splashScreen.close();
        grid.invalidate();
        if (run === this.run) {
          this.clearForm();
          if (form)
            this.formContainer.appendChild(form);
        }
      }
    };
  }

  private async activateFileMode(): Promise<void> {
    this.formContainer.style.visibility = 'hidden';
    this.formContainer.style.position = 'absolute';

    if (!this.tableView?.grid) return;
    const {grid, dockManager} = this.tableView!;
    if (grid && dockManager) {
      grid.root.style.visibility = 'visible';
      dockManager.dock(this.container, DG.DOCK_TYPE.TOP, null, '', 0.2);

      const run = this.run;
      const df = this.uploaded?.table ?? await openMoleculeDataset(this.filePath);
      await grok.data.detectSemanticTypes(df);
      if (run !== this.run)
        return;

      df.name = this.tableName;
      this.tableView!.dataFrame = df;

      if (this.uploaded?.state === 'new')
        await this.calculateUploaded();
      else if (!this.uploaded || this.uploaded.state === 'calculated')
        await this.processFileData();
    }
  }

  private async processFile(file: File) {
    if (!file) return;

    const extension = file.name.split('.').pop()!.toLowerCase();
    if (!['csv'].includes(extension)) {
      grok.shell.info(`The file extension ${extension} is not supported!`);
      return;
    }

    this.lastFile = file;
    const csvData = await file.text();
    const table = DG.DataFrame.fromCsv(csvData);
    await grok.data.detectSemanticTypes(table);
    if (this.closed || this.lastFile !== file)
      return;
    table.name = this.tableName;
    this.uploaded = {table, state: 'new'};
    // read after a switch to the Sketch tab: the File tab shows and calculates it when it is opened
    if (this.mode !== 'file')
      return;
    this.startRun();
    this.tableView!.dataFrame = table;
    await this.calculateUploaded();
  }

  /** Calculates the uploaded table, which the view shows now. */
  private async calculateUploaded(): Promise<void> {
    const uploaded = this.uploaded!;
    uploaded.state = 'calculating';
    const splashScreen = this.buildSplash(this.tableView!.grid.root, 'Calculating...');
    try {
      if (this.setFunction)
        await this.setFunction();
      else
        console.warn('No form generator provided.');
      uploaded.state = 'calculated';
      if (this.mode === 'file' && this.uploaded === uploaded)
        await this.processFileData();
    } catch (e) {
      uploaded.state = 'failed';
    } finally {
      splashScreen.close();
    }
  }

  protected async processFileData(): Promise<void> {}

  private refresh(table: DG.DataFrame, modeContainer: HTMLElement, ratio: number) {
    if (table.rowCount > 0)
      this.tableView?.dockManager.dock(modeContainer, DG.DOCK_TYPE.TOP, null, '', ratio);
  }

  private buildSplash(root: HTMLElement, description: string): ISplash {
    const indicator = ui.loader();
    const panel = ui.divV([indicator, ui.p(description)], {classes: 'demo-splash-panel'});
    const loaderEl = ui.div([panel], {classes: 'demo-splash-container'});
    root.append(loaderEl);
    return {el: loaderEl, close: () => loaderEl.remove()};
  }

  private addSubs() {
    const root = this.tableView?.root;
    if (!root) return;

    this.subs.push(
      ui.onSizeChanged(root).subscribe(() => {
        this.container.style.width = `${root.clientWidth}px`;

        const d4 = root.querySelector('.d4-root') as HTMLElement | null;
        const splitter = root.querySelector('.splitter-container-column') as HTMLElement | null;

        if (d4) d4.style.width = '100%';
        if (splitter) splitter.style.width = '100%';
      }),
    );

    this.subs.push(grok.events.onViewRemoved.subscribe((view) => {
      if (view.id === this.tableView?.id) {
        this.closed = true;
        this.startRun();
        this.subs.forEach((v) => v.unsubscribe());
      }
    }));
  }
}

async function openMoleculeDataset(name: string): Promise<DG.DataFrame> {
  const table = DG.DataFrame.fromCsv(await grok.dapi.files.readAsText(name));
  return table;
}
