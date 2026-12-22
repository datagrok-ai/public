import * as DG from 'datagrok-api/dg';
import {category, expect, test, waitUntil, waitUntilAsync} from '@datagrok-libraries/test/src/test';

async function createView(): Promise<DG.ViewBase> {
  const funcs = DG.Func.find({package: 'Notebooks'});
  const viewFunc = funcs.find((f) => f.outputs[0]?.propertyType === DG.TYPE.VIEW);
  expect(viewFunc != null, true, `no view function among ${funcs.map((f) => f.name).join(', ')}`);
  // no params: the view does not start rendering (and the Jupyter container) on its own
  return await viewFunc!.apply({params: null, path: ''});
}

async function startJupyter(): Promise<void> {
  const containers = grok.dapi.docker.dockerContainers;
  const container = await containers.filter('Notebooks-jupyter-notebook').first();
  await containers.run(container.id, true);
  await waitUntilAsync(async () => (await containers.fetchProxy(container.id, '/notebook/api')).ok,
    'Jupyter did not answer after the container start', 120000, 1000);
}

category('Notebook view', () => {
  test('Missing notebook', async () => {
    const view = await createView();
    const notebookView = view as any;
    notebookView.id = crypto.randomUUID();
    let error: any = null;
    try {
      // a given html skips the conversion, so this reaches the notebook lookup without the container
      await notebookView.buildHtml('<html></html>');
    } catch (e) {
      error = e;
    } finally {
      view.close();
    }
    expect(`${error?.message}`.includes('does not exist, or you do not have access to it'), true,
      `error: ${error?.message ?? error}`);
  });
});

// a cold container start takes up to a couple of minutes
category('Notebook view: Docker', () => {
  test('Kernel socket of a missing kernel never opens', async () => {
    await startJupyter();
    const view = await createView();
    const settings = (view.constructor as any).getSettings();
    view.close();
    // what JupyterLab opens for a kernel the container no longer has: Jupyter answers 404
    const url = new URL(`api/kernels/${crypto.randomUUID()}/channels?session_id=${crypto.randomUUID()}`, settings.wsUrl);
    const ws = new settings.WebSocket(url.toString());
    let opened = false;
    const closed = new Promise((resolve) => ws.onclose = resolve);
    ws.onopen = () => opened = true;
    await closed;
    expect(opened, false, 'the socket opened though the proxy could not reach the kernel');
  }, {timeout: 180000});

  test('Closing the editor closes its kernel connection', async () => {
    await startJupyter();
    const table = grok.shell.addTableView(grok.data.demo.demog(10));
    const before = new Set(grok.shell.views);
    let notebook: DG.Notebook | null = null;
    try {
      await DG.Func.find({name: 'CmdOpenInNotebook'})[0].apply();
      let view: any = null;
      await waitUntil(() => (view = Array.from(grok.shell.views).find((v) => !before.has(v) && v.type === 'Notebook')) != null,
        'Open in Notebook did not open the editor', 30000);
      await waitUntil(() => view.notebook != null, 'the editor did not load its notebook', 30000);
      notebook = view.notebook;
      await waitUntil(() => view.nbContext?.sessionContext.session?.kernel?.connectionStatus === 'connected',
        'the editor did not connect to its kernel', 120000);
      const sessionContext = view.nbContext.sessionContext;
      view.nbContext.model.dirty = false;
      view.close();
      expect(Array.from(grok.shell.views).includes(view), false, 'the editor did not close');
      expect(sessionContext.isDisposed, true, 'the kernel connection outlived the editor');
    } finally {
      if (notebook != null)
        await grok.dapi.notebooks.delete(notebook);
      table.close();
    }
  }, {timeout: 300000});
});
