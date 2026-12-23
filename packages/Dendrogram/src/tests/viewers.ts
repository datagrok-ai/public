import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';

import $ from 'cash-dom';

import {awaitCheck, category, test, testViewer} from '@datagrok-libraries/test/src/test';

import {TreeHelper} from '../utils/tree-helper';

import {_package} from '../package-test';


// category('viewers', () => {
//   const viewers = DG.Func.find({package: 'Dendrogram', meta: {role: 'viewer'}}).map((f) => f.friendlyName);
//   for (const v of viewers) {
//     test(v, async () => {
//       const df = await (async () => {
//         const newickStr: string = await _package.files.readAsText('data/tree95.nwk');
//         const treeHelper = new TreeHelper();
//         return treeHelper.newickToDf(newickStr, 'tree95');
//       })();
//       await testViewer(v, df, {detectSemanticTypes: true});
//     });
//   }
// });

category('viewers: Dendrogram', () => {
  test('malformed newick shows an error', async () => {
    const newickStr: string = await _package.files.readAsText('data/tree95.nwk');
    const df = new TreeHelper().newickToDf(newickStr, 'tree95');
    const tv = grok.shell.addTableView(df);
    try {
      const viewer = (await df.plot.fromType('Dendrogram', {nodeColumnName: 'node'})) as DG.JsViewer;
      tv.dockManager.dock(viewer, DG.DOCK_TYPE.RIGHT);
      // A top-level ',' used to dereference an empty ancestors stack
      viewer.setOptions({newick: 'a,b;'});
      const errorEl = viewer.root.querySelector('.d4-viewer-error');
      if (!errorEl || !errorEl.textContent!.includes('Invalid Newick'))
        throw new Error(`No 'Invalid Newick' error shown for 'a,b;'`);
      viewer.setOptions({newick: newickStr});
      if (viewer.root.querySelector('.d4-viewer-error') || !viewer.root.querySelector('canvas'))
        throw new Error('The tree is not drawn again for a valid newick');
    } finally {
      tv.close();
    }
  });
});
