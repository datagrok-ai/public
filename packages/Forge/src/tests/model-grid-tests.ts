import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {DEFAULT_VALIDATION} from '../training/k-fold';
import {ModelCards} from '../ui/model-cards';
import {MAX_MODEL_ROWS, ModelGrid} from '../ui/model-grid';
import {emptyEngine, sessionRun, unsteadySizes} from './test-data';

const WAIT_MS = 20000;

category('UI: Compared models', () => {
  test('ModelCards: the grid\'s size and scroll bars settle and stay still over animation frames, at any width and ' +
    'row count', async () => {
    const accuracy = (number: number) => ({accuracy: 0.9 - number / 1000});
    const run = (number: number) => sessionRun(number, {engine: emptyEngine(`forge-test-${number}`),
      hyperparameters: {}, metrics: {train: accuracy(number), validation: accuracy(number)},
      foldMetrics: [{accuracy: 0.89}, {accuracy: 0.91}], settingsStatus: 'Auto-tuned'});
    const cards = new ModelCards(() => {}, () => {}, () => {});
    cards.update(ModelCards.keyOf('label', 'classification', DEFAULT_VALIDATION, 42), true);
    const host = document.createElement('div');
    host.append(cards.group.root);
    document.body.append(host);
    const grid = cards.grid;
    const frame = () => new Promise((resolve) => requestAnimationFrame(resolve));
    const sizeOf = () => `${grid.root.offsetWidth}x${grid.root.offsetHeight} ` +
      `v${grid.vertScroll.root.style.display !== 'none'} h${grid.horzScroll.root.style.display !== 'none'}`;
    try {
      for (const width of [260, 330, 400, 470]) {
        for (const n of [3, 12, MAX_MODEL_ROWS, MAX_MODEL_ROWS + 1]) {
          host.style.width = `${width}px`;
          cards.clear();
          cards.showFound(Array.from({length: n}, (_, i) => run(i + 1)));
          await waitUntil(() => grid.colHeaderHeight > 0 && grid.root.offsetHeight > 0, 'No grid', WAIT_MS);
          for (let last = ''; last !== sizeOf(); await frame())
            last = sizeOf();
          expect(await unsteadySizes([grid.root], sizeOf), '', `${width} px, ${n} rows`);
        }
      }
    } finally {
      host.remove();
    }
  });

  test('ModelGrid: Score shows the validation value, the order and the one Best follow the cautious value: a lower ' +
    'value with a smaller standard error ranks first; a tie at 3 decimals has one Best, the first', async () => {
    const run = (number: number, value: number, folds?: number[]) => sessionRun(number,
      {engine: emptyEngine(`forge-test-${number}`), hyperparameters: {},
        metrics: {train: {accuracy: value}, validation: {accuracy: value}},
        foldMetrics: folds?.map((accuracy) => ({accuracy}))});
    // The wide one's cautious value is 0.9 less about 0.06, below the plain one's value (no fold scores: SE 0).
    const wide = run(1, 0.9, [0.7, 1, 0.8, 1, 1]);
    const narrow = run(2, 0.88, [0.88, 0.88, 0.88, 0.88, 0.88]);
    const plain = run(3, 0.85);
    const grid = new ModelGrid(() => {}, () => {});
    grid.show([wide, narrow, plain], 'accuracy', undefined);
    expectArray(grid.rows.map((r) => `${r.run.number} ${r.score} ${r.isBest}`),
      ['2 0.88 true', '3 0.85 false', '1 0.9 false']);
    expect((ModelGrid.scoreOf(wide, 'accuracy') ?? NaN) < 0.85, true, 'the wide model\'s cautious value');

    // Cautious values equal at 3 decimals (0.9301, 0.9304, 0.9302): one Best, the first in the order.
    const ties = [run(4, 0.9301), run(5, 0.9304), run(6, 0.9302)];
    grid.show(ties, 'accuracy', undefined);
    expectArray(grid.rows.map((r) => `${r.run.number} ${r.isBest}`), ['5 true', '6 false', '4 false']);
    grid.show([...ties, run(7, 0.9304)], 'accuracy', undefined);
    expectArray(grid.rows.map((r) => `${r.run.engine.name} ${r.isBest}`),
      ['forge-test-5 true', 'forge-test-7 false', 'forge-test-6 false', 'forge-test-4 false']);
    grid.show([run(8, 0.5)], 'accuracy', undefined);
    expect(grid.rows[0].isBest, false, 'one row alone is Best');
  });
});
