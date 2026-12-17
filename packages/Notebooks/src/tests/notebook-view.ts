import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

category('Notebook view', () => {
  test('Missing notebook', async () => {
    const funcs = DG.Func.find({package: 'Notebooks'});
    const viewFunc = funcs.find((f) => f.outputs[0]?.propertyType === DG.TYPE.VIEW);
    expect(viewFunc != null, true, `no view function among ${funcs.map((f) => f.name).join(', ')}`);
    // no params: the view does not start rendering (and the Jupyter container) on its own
    const view: DG.ViewBase = await viewFunc!.apply({params: null, path: ''});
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
