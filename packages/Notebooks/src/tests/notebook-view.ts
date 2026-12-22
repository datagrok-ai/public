import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

category('Notebook view', () => {
  async function createView(): Promise<DG.ViewBase> {
    const funcs = DG.Func.find({package: 'Notebooks'});
    const viewFunc = funcs.find((f) => f.outputs[0]?.propertyType === DG.TYPE.VIEW);
    expect(viewFunc != null, true, `no view function among ${funcs.map((f) => f.name).join(', ')}`);
    // no params: the view does not start rendering (and the Jupyter container) on its own
    return await viewFunc!.apply({params: null, path: ''});
  }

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

  test('Kernel socket of a missing kernel never opens', async () => {
    const view = await createView();
    const settings = (view.constructor as any).getSettings();
    view.close();
    // what JupyterLab opens for a kernel the container no longer has
    const url = new URL(`api/kernels/${crypto.randomUUID()}/channels?session_id=${crypto.randomUUID()}`, settings.wsUrl);
    const ws = new settings.WebSocket(url.toString());
    let opened = false;
    const closed = new Promise((resolve) => ws.onclose = resolve);
    ws.onopen = () => opened = true;
    await closed;
    expect(opened, false, 'the socket opened though the proxy could not reach the kernel');
    // without a running container the proxy gives up on its start, which can take two minutes
  }, {timeout: 180000});
});
