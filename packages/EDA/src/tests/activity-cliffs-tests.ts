import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {VectorMetricsNames} from '@datagrok-libraries/ml/src/typed-metrics';
import {runActivityCliffs} from '@datagrok-libraries/ml/src/viewers/activity-cliffs';

// tests for the activity cliffs viewer of the ml library

/** Clicks a cliff line, calls [afterClick] and returns what the callbacks the click defers threw. */
async function errorsAfterCliffClick(afterClick: (tv: DG.TableView, seqCol: DG.Column) => void): Promise<string> {
  const rowCount = 50;
  const df = DG.DataFrame.create(rowCount);
  df.name = 'cliffs';
  const axesNames = ['Embed_X_1', 'Embed_Y_1'];
  df.columns.addNewFloat(axesNames[0]).init((i) => i);
  df.columns.addNewFloat(axesNames[1]).init((i) => (i * 7) % rowCount);
  const seqCol = df.columns.addNewString('point').init((i) => `${i}`);
  const activities = df.columns.addNewFloat('activity').init((i) => i % 5);
  const tv = grok.shell.addTableView(df);
  const sp = tv.scatterPlot({x: axesNames[0], y: axesNames[1]});
  // neighbours in x are cliffs: 0.1 apart, of different activities
  const entries = Array.from({length: rowCount}, (_, i) => new Float32Array([i / 10]));
  const errors: any[] = [];
  const scheduled: (number | undefined)[] = [];
  const ran: (number | undefined)[] = [];
  const count = (timeouts: (number | undefined)[], timeout: number) => timeouts.filter((t) => t === timeout).length;
  const setTimeoutOrig = window.setTimeout;
  try {
    await runActivityCliffs(sp, df, seqCol, {entries, options: {}}, activities, axesNames, 80,
      VectorMetricsNames.Euclidean as any, {}, DG.SEMTYPE.TEXT, {}, () => ui.div(), () => ui.div());
    const lineArea = () => Object.keys(sp.getWidgetStatus().hitAreas).find((k) => /^line \d+$/.test(k));
    await waitUntil(() => lineArea() !== undefined, 'the cliffs are not drawn');
    (sp.root.querySelector('.cliffs_grid') as HTMLElement).click();
    // the callbacks the click defers, with what they throw
    (window as any).setTimeout = (handler: Function, timeout?: number, ...args: any[]) => {
      scheduled.push(timeout);
      return setTimeoutOrig(() => {
        try {
          handler(...args);
        } catch (e) {
          errors.push(e);
        } finally {
          ran.push(timeout);
        }
      }, timeout);
    };
    const box = sp.getWidgetStatus().hitAreas[lineArea()!];
    const canvas = sp.getInfo()['canvas'] as HTMLCanvasElement;
    const rect = canvas.getBoundingClientRect();
    const at = {clientX: rect.left + box.x + box.width / 2, clientY: rect.top + box.y + box.height / 2, bubbles: true};
    canvas.dispatchEvent(new MouseEvent('mousemove', at));
    canvas.dispatchEvent(new MouseEvent('mousedown', at));
    expect(count(scheduled, 500) > 0, true);
    afterClick(tv, seqCol);
    // the click's 500 ms callback, and the 1000 ms scroll of the table's grid it defers when it makes the cliff current
    await waitUntil(() => count(ran, 500) === count(scheduled, 500) && count(ran, 1000) === count(scheduled, 1000),
      'the deferred callbacks did not run', 5000);
    return errors.map((e) => `${e}`).join('; ');
  } finally {
    (window as any).setTimeout = setTimeoutOrig;
    grok.shell.closeAll();
  }
}

category('Activity cliffs', () => {
  test('View closed after a cliff click', async () => {
    expect(await errorsAfterCliffClick((tv) => tv.close()), '');
  });

  test('Sequence column removed after a cliff click', async () => {
    expect(await errorsAfterCliffClick((tv, seqCol) => tv.dataFrame.columns.remove(seqCol.name)), '');
  });
});
