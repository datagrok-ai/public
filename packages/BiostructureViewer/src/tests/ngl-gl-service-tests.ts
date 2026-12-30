import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {Subject} from 'rxjs';

import {before, after, category, expect, test, testEvent, waitUntil} from '@datagrok-libraries/test/src/test';
import {
  NglGlServiceBase, getNglGlService, NglGlProps, NglGlAux
} from '@datagrok-libraries/bio/src/viewers/ngl-gl-service';
import {RenderTask} from '@datagrok-libraries/bio/src/utils/cell-renderer-async-base';

import {_package} from '../package-test';

category('NglGlService', () => {
  let nglSvc: NglGlServiceBase;

  before(async () => {
    nglSvc = await getNglGlService();
    await nglSvc.reset();
  });

  after(async () => {
    await nglSvc.reset();
  });

  test('pdb', async () => {
    /** Tests rendering errors after NglGlService.reset() */
    _package.logger.debug('tests NglGlService/pdb, start');
    const pdbStr = await _package.files.readAsText('samples/1bdq.pdb');
    expect(pdbStr.length > 0, true, 'Empty test file.');
    let consumerId: number | null = null;
    const event = new Subject<void>();
    await testEvent(event,
      () => {
        _package.logger.debug('tests NglGlService/pdb, event handler');
      },
      () => {
        const task: RenderTask<NglGlProps, NglGlAux> = {
          name: 'test1',
          props: {
            pdb: pdbStr,
            backColor: DG.Color.fromHtml('#FFFFFF'),
            width: 300, height: 300,
          },
          onAfterRender: (canvas: HTMLCanvasElement) => {
            event.next();
          },
        };
        nglSvc.reset();
        consumerId = nglSvc.render(consumerId, task, 0);
      }, 15000, 'render pdb timeout');

    expect(nglSvc.errorCount, 0, 'There was errors in NglGlService.');
    expect(consumerId != null, true, 'consumerId not assigned');
    _package.logger.debug('tests NglGlService/pdb, end');
  }, {timeout: 25000});

  test('no WebGL', async () => {
    /** The browser may give no WebGL context, the service must fail the task once and stay usable */
    const pdbStr = await _package.files.readAsText('samples/1bdq.pdb');
    const getTask = (name: string): RenderTask<NglGlProps, NglGlAux> => ({
      name: name,
      props: {pdb: pdbStr, backColor: DG.Color.fromHtml('#FFFFFF'), width: 300, height: 300},
      onAfterRender: () => {},
    });
    await nglSvc.reset();
    const getContextOrig = HTMLCanvasElement.prototype.getContext;
    HTMLCanvasElement.prototype.getContext = function(this: HTMLCanvasElement, type: string, ...args: any[]) {
      return type.includes('webgl') ? null : getContextOrig.call(this, type, ...args);
    } as any;
    try {
      const consumerId = nglSvc.render(null, getTask('noWebGL1'), 'noWebGL1');
      await waitUntil(() => nglSvc.errorCount > 0, () => `errorCount: ${nglSvc.errorCount}`, 15000);
      nglSvc.render(consumerId, getTask('noWebGL2'), 'noWebGL2');
      expect(nglSvc.isBusy(consumerId), false, 'task queued without WebGL');
    } finally {
      HTMLCanvasElement.prototype.getContext = getContextOrig;
    }
    await nglSvc.reset();
    expect(nglSvc.errorCount, 0, 'errorCount after reset');
  }, {timeout: 25000});

  test('no WebGL, queued tasks', async () => {
    const pdbStr = await _package.files.readAsText('samples/1bdq.pdb');
    const getTask = (name: string): RenderTask<NglGlProps, NglGlAux> => ({
      name: name,
      props: {pdb: pdbStr, backColor: DG.Color.fromHtml('#FFFFFF'), width: 300, height: 300},
      onAfterRender: () => {},
    });
    await nglSvc.reset();
    const getContextOrig = HTMLCanvasElement.prototype.getContext;
    HTMLCanvasElement.prototype.getContext = function(this: HTMLCanvasElement, type: string, ...args: any[]) {
      return type.includes('webgl') ? null : getContextOrig.call(this, type, ...args);
    } as any;
    try {
      const consumerId = nglSvc.render(null, getTask('queued1'), 'queued1');
      nglSvc.render(consumerId, getTask('queued2'), 'queued2');
      nglSvc.render(consumerId, getTask('queued3'), 'queued3');
      const otherConsumerId = nglSvc.render(null, getTask('queued4'), 'queued4');
      await waitUntil(() => !nglSvc.isBusy(consumerId) && !nglSvc.isBusy(otherConsumerId),
        () => `errorCount: ${nglSvc.errorCount}`, 15000);
      expect(nglSvc.errorCount, 1, 'queued tasks failed more than once');
      expect(nglSvc.render(null, getTask('queued5'), 'queued5') !== otherConsumerId, true, 'consumer id reused');
    } finally {
      HTMLCanvasElement.prototype.getContext = getContextOrig;
    }
    await nglSvc.reset();
  }, {timeout: 25000});
});
