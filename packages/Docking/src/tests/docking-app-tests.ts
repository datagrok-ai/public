import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import {category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {BaseViewApp} from '@datagrok-libraries/tutorials/src/demo-base-view';

/** Calculations end when the test lets them. */
class TestApp extends BaseViewApp {
  protected STORAGE_NAME = 'test-base-view-app';
  calculations: {[smiles: string]: () => void} = {};

  constructor() {
    super(null);
    this.tableView = grok.shell.addTableView(DG.DataFrame.create(1));
  }

  protected formGenerator(): Promise<HTMLElement | null> {
    const smiles = this.tableView!.dataFrame.get('smiles', 0);
    return new Promise((resolve) => this.calculations[smiles] = () => resolve(ui.divText(smiles)));
  }

  async calculate(smiles: string): Promise<void> {
    this.onChanged(smiles);
    await waitUntil(() => this.calculations[smiles] != null, `${smiles} is not calculated`, 10000);
  }
}

category('Docking app', () => {
  test('A late result does not replace that of a newer molecule', async () => {
    const app = new TestApp();
    try {
      await app.calculate('CCO');
      await app.calculate('CCN');
      app.calculations['CCN']();
      await waitUntil(() => app.formContainer.textContent === 'CCN', 'No result', 10000);
      app.calculations['CCO']();
      // the app handles the result in the microtasks of this turn
      await DG.delay(0);
      expect(app.formContainer.textContent, 'CCN');
    } finally {
      app.tableView!.close();
    }
  });
});
