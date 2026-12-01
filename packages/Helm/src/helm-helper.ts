/* eslint-disable max-len */
import {
  App, HelmAtom, HelmMol, MonomersFuncs,
  IHelmEditorOptions, IHelmWebEditor,
} from '@datagrok-libraries/bio/src/helm/types';
import {errInfo} from '@datagrok-libraries/bio/src/utils/err-info';
import {ILogger} from '@datagrok-libraries/bio/src/utils/logger';
import {
  HelmInputBase, IHelmHelper, IHelmInputInitOptions,
} from '@datagrok-libraries/bio/src/helm/helm-helper';
import {IMonomerLib, IMonomerLibBase} from '@datagrok-libraries/bio/src/types/monomer-library';
import {ISeqHelper} from '@datagrok-libraries/bio/src/utils/seq-helper';
import type {RDModule} from '@datagrok-libraries/chem-meta/src/rdkit-api';

import {HelmInput} from './widgets/helm-input';
import {getHoveredMonomerFromEditorMol} from './utils/get-hovered';
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
/* eslint-enable max-len */

import {_package} from './package';

// hwe migration (Phases 3-7): every editor / parse / calc path now runs through
// the standalone `@datagrok-libraries/hwe` library via its Datagrok adapter
// (`HelmHelperAdapter` over `HelmService`). The legacy forked Pistoia HELM Web
// Editor (`org.helm.webeditor` / JSDraw2 / Dojo) is gone — this class no longer
// touches any of those globals.
import {HelmHelperAdapter, bridgeMonomerLib, HelmService, PolymerTypes} from '@datagrok-libraries/hwe';
import type {IMonomerLibBaseLike} from '@datagrok-libraries/hwe';
import {NOTATION} from '@datagrok-libraries/bio/src/utils/macromolecule';
import {ISeqHandler} from '@datagrok-libraries/bio/src/utils/macromolecule/seq-handler';

export class HelmHelper implements IHelmHelper {
  private static instanceCount: number = 0;

  constructor(
    public readonly seqHelper: ISeqHelper,
    private readonly logger: ILogger,
    // The module of Chem's engine in effect (from `getChemModule()`: Crux, or RDKit
    // in RDKit mode; RDKit.js's shape), forwarded to hwe so the editor can render
    // monomer structures (atom / palette / RNA-builder tooltips and the bond-props
    // dialog). hwe consumes only `get_mol(...).get_svg(...)` and `delete()`. Kept for the
    // session: a later switch of the engine setting, or Crux loaded on Chem's retry after
    // a failed first load (this is RDKit's module then), takes effect after a reload.
    private readonly chemModule?: RDModule,
  ) {
    // Watchdog for singleton
    if ((++HelmHelper.instanceCount) > 1)
      throw new Error(`HelmHelper must be a single.`);
  }

  // -- hwe editor adapter --
  // The adapter owns one `HelmService` reading Bio's monomer library through
  // `bridgeMonomerLib`, so the editor / parser / calculators resolve exactly
  // the same monomers as the rest of the platform. Built lazily on first use
  // (after `completeInit` has populated `_package._libHelper`).
  private _editorAdapter: HelmHelperAdapter | null = null;
  private get editorAdapter(): HelmHelperAdapter {
    if (this._editorAdapter === null) {
      const monomerLib = _package._libHelper!.getMonomerLib() as unknown as IMonomerLibBaseLike;
      const paneProviders: Map<string, (helm: string) => Promise<HTMLElement>> = new Map();
      paneProviders.set('FASTA', async (helm) => this._toFastaProvider(helm));
      paneProviders.set('BILN', async (helm) => this._toBilnProvider(helm));
      paneProviders.set('Molecular Structure', async (helm) => this._atomicLevelProvider(helm));
      paneProviders.set('Composition Analysis', async (helm) => this._compositionAnalysisProvider(helm));


      const service = new HelmService({monomerLib: bridgeMonomerLib(monomerLib),
        rdkitModule: this.chemModule, extraPanes: paneProviders});
      this._editorAdapter = new HelmHelperAdapter({service, seqHelper: this.seqHelper});
    }
    return this._editorAdapter;
  }

  createHelmInput(name?: string, options?: IHelmInputInitOptions): HelmInputBase {
    try {
      const monomerLib: IMonomerLibBase = _package._libHelper!.getMonomerLib();
      return HelmInput.create(this, monomerLib, name, options);
    } catch (err: any) {
      const [errMsg, errStack] = errInfo(err);
      this.logger.error(`Helm: HelmHelper.createHelmInput(), Error: ${errMsg}`, undefined, errStack);
      throw err;
    }
  }

  createHelmWebEditor(host?: HTMLDivElement, options?: Partial<IHelmEditorOptions>): IHelmWebEditor {
    return this.editorAdapter.createHelmWebEditor(host, {
      ...(options?.width !== undefined ? {width: options.width} : {}),
      ...(options?.height !== undefined ? {height: options.height} : {}),
    }) as unknown as IHelmWebEditor;
  }

  /**
   * Returns the standalone hwe editor (palette + toolbar + canvas +
   * Sequence/HELM/Properties/Atomic tabs) wrapped in a `LegacyAppWrapper` that
   * presents the legacy Pistoia `App` shape — `canvas.getHelm(true)`,
   * `canvas.helm.jsd.m.atoms[i].selected`, `sequence` / `notation` /
   * `properties.parent`, etc. — so the existing dialog consumers swap in
   * unchanged.
   */
  createWebEditorApp(host: HTMLDivElement, helm?: string): App {
    return this.editorAdapter.createWebEditorApp(host, helm) as unknown as App;
  }

  /** Monomer lookup funcs over {@link monomerLib} (SequenceTranslator's PolyTool enumeration uses them). */
  public buildMonomersFuncsFromLib(monomerLib: IMonomerLib): MonomersFuncs {
    return this.editorAdapter.buildMonomersFuncsFromLib(
      monomerLib as unknown as IMonomerLibBaseLike) as unknown as MonomersFuncs;
  }

  public getHoveredAtom(x: number, y: number, mol: HelmMol, height: number): HelmAtom | null {
    return getHoveredMonomerFromEditorMol(x, y, mol, height);
  }

  public getMolfiles(helmStrList: string[]): string[] {
    return this.editorAdapter.getMolfiles(helmStrList);
  }

  private _singeHelmDf: DG.DataFrame | null = null;
  private _getSingleHelmDf(helm: string) {
    if (this._singeHelmDf === null) {
      const col = DG.Column.fromStrings('helm', [helm]);
      col.setTag('quality', DG.SEMTYPE.MACROMOLECULE);
      col.setTag('units', 'helm');
      col.setTag('.alphabetIsMultichar', 'true');
      col.setTag('alphabet', 'UN');
      // set the width of widget in tag.
      const ww = Math.floor(window.innerWidth * 0.6);
      col.setTag('.toAtomicWidgetWidth', ww.toString());
      this._singeHelmDf = DG.DataFrame.fromColumns([col]);
    }
    this._singeHelmDf.col('helm')!.set(0, helm);
    return this._singeHelmDf;
  }

  private _singleHelmSh: ISeqHandler | null = null;
  private _getSingleHelmDfSh(helm: string) {
    if (!this._singleHelmSh) {
      const df = this._getSingleHelmDf(helm);
      this._singleHelmSh = this.seqHelper.getSeqHandler(df.col('helm')!);
    }
    return this._singleHelmSh;
  }

  private async _atomicLevelProvider(helm: string) {
    const df = this._getSingleHelmDf(helm);
    const semValue = DG.SemanticValue.fromTableCell(df.cell(0, 'helm')!);
    const w: DG.Widget = await grok.functions.call('Bio:toAtomicLevelPanel', {sequence: semValue}) as DG.Widget;
    return w.root;
  }

  private async _compositionAnalysisProvider(helm: string) {
    const df = this._getSingleHelmDf(helm);
    const semValue = DG.SemanticValue.fromTableCell(df.cell(0, 'helm')!);
    const w: DG.Widget = await grok.functions.call('Bio:compositionAnalysisWidget', {sequence: semValue}) as DG.Widget;
    return w.root;
  }

  private _toBilnProvider(helm: string) {
    const parseResult = this.editorAdapter.service.parse(helm);
    if (parseResult.mol.chains.length < 1 || parseResult.mol.chains.some((c) => c.polymerType !== PolymerTypes.PEPTIDE))
      return ui.divText('Unsupported sequence for BILN');
    const sh = this._getSingleHelmDfSh(helm);
    const ta = ui.input.textArea('', {});
    ta.value = sh.getConverter(NOTATION.BILN)(helm);
    ta.input.setAttribute('disabled', 'true');
    ta.input.style.width = '100%';
    return ta.input;
  }

  private _toFastaProvider(helm: string) {
    const parseResult = this.editorAdapter.service.parse(helm);
    if (parseResult.mol.chains.length !== 1 ||
      parseResult.mol.atoms.length !== parseResult.mol.bonds.filter((b) => b.kind !== 'hbond').length + 1
    )
      return ui.divText('Unsupported sequence for FASTA');
    const sh = this._getSingleHelmDfSh(helm);
    const ta = ui.input.textArea('', {});
    ta.value = sh.getConverter(NOTATION.FASTA)(helm);
    ta.input.setAttribute('disabled', 'true');
    ta.input.style.width = '100%';
    return ta.input;
  }
}
