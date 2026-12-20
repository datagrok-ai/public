import * as ui from 'datagrok-api/ui';
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {category, test, before, expect, uiSettled} from '@datagrok-libraries/test/src/test';
import {previewMolstarUI} from '../viewers/molstar-viewer/utils';
import {molecule3dFileExtensions} from '../viewers/molstar-viewer/consts';

import {_package} from '../package-test';

const validFileNames = ['1bdq.pdb', '1bdq.sdf', 'dc.mol2',
  '4tkx.mmcif', 'example.xyz', 'grofile.gro', 'pdbqt.pdbqt'];

const demoFilesPreviewList: string[] = [
  /* Not supported either Molstar or NGL
  '1crn.mtl', 'ala3.dcd', 'DPDP.nc', 'gpcr.xtc',
  /**/

  /* Not supported with Molstar, but supported with NGL
  '1blu.mmtf', '1crn.obj', '1crn_apbs.pqr', '3pqr.pqr', '3pqr.cns', 'DPDP.prmtop', 'gpcr.top',
   */

  /* Support is disable because of too common purpose file extenseion
  '3pqr_validation.xml',
  /**/

  // Supported with Molstar
  '1blu.pdb', '1crn.gro', '1crn.pdb', '1crn.ply',
  '1lee.ccp4', '2vts-docking.sdf', '2vts-protein.pdb', '3ek3-2fofc.cub',
  '3PQR.cif', '3str-2fofc.brix', '3str-2fofc.dsn6',
  'adrenalin.mol2', 'ala3.pdb', 'bromobenzene.pdb', 'd1h4vb1.ent', 'd1nj1a1.ent',
  'DPDP.pdb', 'esp.dx', 'esp.mol', 'ligands.sd',
  'popc.gro'];
const demoFilesPath: string = 'bio/ngl-formats';

category('MolstarPreview', () => {
  validFileNames.forEach((fn) => {
    test(`open-${fn.substring(fn.indexOf('.'), fn.length)}`, async () => {
      const folderName: string = `System:AppData/${_package.name}/samples`;
      const file = (
        await grok.dapi.files.list(folderName, false, fn))[0];

      const {view, loadingPromise} = previewMolstarUI(file);
      grok.shell.newView('Molstar Preview', [view]);
      await loadingPromise;
    });
  });

  // every extension a Mol* previewer is registered for must be one previewMolstarUI can load
  test('fileViewer-extensions', async () => {
    const previewFuncs = DG.Func.find({package: _package.name})
      .filter((f) => f.name.startsWith('previewBiostructure') && !!f.options['fileViewer']);
    expect(previewFuncs.length > 0, true);
    const unsupported = previewFuncs.flatMap((f) => (f.options['fileViewer'] as string).split(','))
      .filter((ext) => !(ext in molecule3dFileExtensions));
    expect(unsupported.join(','), '');
  });

  // tests that opening csv through molstar causes exception. visually, error balloon should appear
  test('negative-openCsvFile', async () => {
    const logPrefix = `BsV: Tests.MolstarPreview.negative-openCsvFile()`;
    _package.logger.debug(`${logPrefix}, start`);
    let noException = true;
    const folderName: string = `System:AppData/${_package.name}/samples`;
    _package.logger.debug(`${logPrefix}, folderName: '${folderName}'`);

    const fileList = await grok.dapi.files.list(folderName, false, 'dock.csv');
    _package.logger.debug(`${logPrefix}, fileList:\n${fileList.map((fi) => fi.fullPath).join('\n')}`);
    const file = fileList[0];

    try {
      _package.logger.debug(`${logPrefix}, before previewMolstarUI`);
      const {view, loadingPromise} = previewMolstarUI(file);
      _package.logger.debug(`${logPrefix}, after previewMolstarUI, get view`);
      grok.shell.newView('Molstar Preview', [view]);
      _package.logger.debug(`${logPrefix}, after view added`);
      await loadingPromise;
      _package.logger.debug(`${logPrefix}, after loadingPromise awaited`);
    } catch (e) {
      _package.logger.debug(`${logPrefix}, exception caught`);
      noException = false;
    }
    _package.logger.debug(`${logPrefix}, expect checks`);
    expect(noException, false);
    _package.logger.debug(`${logPrefix}, end`);
  });

  category('MolstarPreview: DemoFiles', () => {
    let demoFilesNqName: string | undefined;

    before(async () => {
      const fileConnList = await grok.dapi.connections.include('params,entityTags')
        .filter('friendlyName="Demo Files"')
        .list();

      if (fileConnList.length > 0) demoFilesNqName = fileConnList[0].nqName; // break without an error
    });

    for (const fn of demoFilesPreviewList) {
      test(fn, async () => {
        if (!demoFilesNqName) return;

        const fiPath: string = `${demoFilesNqName}/${demoFilesPath}`;
        const fiList: DG.FileInfo[] = await grok.dapi.files.list(fiPath, false, fn);
        if (fiList.length === 0) throw new Error(`File not found '${fiPath}/${fn}'.`);

        const {view, loadingPromise} = previewMolstarUI(fiList[0]);
        grok.shell.newView(`Molstar Preview: `, [view]);
        // grok.shell.addView(view); // ???
        await loadingPromise;
        await uiSettled(`Molstar preview of ${fn}`);
      }, {timeout: 15000 /* loading file */});
    }
  });
});
