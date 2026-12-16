import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

category('Packages: Notebooks', () => {
  const skipReason = typeof process !== 'undefined' ? 'NodeJS environment' :
    DG.Func.find({package: 'Notebooks', name: 'convertNotebook'}).length === 0 ? 'Notebooks is not installed' : undefined;

  test('Failed conversion reports the status and the response body', async () => {
    // The converter answers a bad request without Jupyter running. grok.dapi.docker creates a new data
    // source on each access, so its container calls are replaced on the prototype and restored after.
    const containers = Object.getPrototypeOf(grok.dapi.docker.dockerContainers);
    const {run, fetchProxy} = containers;
    containers.run = async () => {};
    containers.fetchProxy = async (_: string, path: string) => path.startsWith('/notebook/helper/notebooks/convert') ?
      new Response('Unknown format: "unknown"', {status: 400}) : new Response('{}', {status: 200});
    let error: any = null;
    try {
      await grok.functions.call('Notebooks:convertNotebook', {notebook: '{}', format: 'unknown', execute: false});
    } catch (e) {
      error = e;
    } finally {
      containers.run = run;
      containers.fetchProxy = fetchProxy;
    }
    const message = `${error?.message ?? error}`;
    expect(message.includes('400'), true, `no status in "${message}"`);
    expect(message.includes('Unknown format: "unknown"'), true, `no response body in "${message}"`);
  }, {skipReason});
}, {owner: 'aparamonov@datagrok.ai'});
