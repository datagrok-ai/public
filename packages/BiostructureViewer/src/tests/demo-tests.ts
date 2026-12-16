import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {NEVER} from 'rxjs';
import {after, category, test} from '@datagrok-libraries/test/src/test';

import {_package} from '../package-test';

category('demo', () => {
  after(async () => {
    grok.shell.closeAll();
  });

  test('demoBioProteins grid draws late', async () => {
    const proto = DG.Grid.prototype;
    const desc = Object.getOwnPropertyDescriptor(proto, 'onAfterDrawContent');
    if (!desc?.get) throw new Error('DG.Grid.prototype.onAfterDrawContent getter not found');
    const realGet = desc.get;
    // Only the demo's grid (its table has the 'pdb' column) draws late; other grids keep their draw event
    Object.defineProperty(proto, 'onAfterDrawContent', {configurable: true, get: function(this: DG.Grid) {
      return this.dataFrame?.col('pdb') ? NEVER : realGet.call(this);
    }});
    try {
      await grok.functions.call(`${_package.name}:demoBioProteins`, {});
    } finally {
      Object.defineProperty(proto, 'onAfterDrawContent', desc);
    }
  }, {timeout: 60000});
});
