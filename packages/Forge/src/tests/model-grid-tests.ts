import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {DEFAULT_VALIDATION} from '../training/k-fold';
import {SearchRecord} from '../training/search';
import {ModelCards} from '../ui/model-cards';
import {MAX_MODEL_ROWS, ModelGrid} from '../ui/model-grid';
import {SessionRun} from '../ui/runs-panel';
import {emptyEngine, sessionRun, unsteadySizes} from './test-data';

const WAIT_MS = 20000;

category('UI: Compared models', () => {
  test('ModelCards: the grid\'s size and scroll bars settle and stay still over animation frames, at any width and ' +
    'row count', async () => {
    const accuracy = (number: number) => ({accuracy: 0.9 - number / 1000});
    const run = (number: number) => sessionRun(number, {engine: emptyEngine(`forge-test-${number}`),
      hyperparameters: {}, metrics: {train: accuracy(number), validation: accuracy(number)},
      settingsStatus: 'Auto-tuned'});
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
          cards.showFound(Array.from({length: n}, (_, i) => run(i + 1)), 'forge-test-search');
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

  test('ModelCards: found rows show only on their search data; hidden ones keep their checks and count; a new Find ' +
    'replaces only its data\'s rows', async () => {
    const accuracy = (number: number) => ({accuracy: 0.9 - number / 1000});
    const run = (number: number) => sessionRun(number, {engine: emptyEngine(`forge-test-${number}`),
      hyperparameters: {}, metrics: {train: accuracy(number), validation: accuracy(number)},
      settingsStatus: 'Auto-tuned'});
    const dropped: SessionRun[] = [];
    let refits = 0;
    const cards = new ModelCards(() => {}, (...runs) => dropped.push(...runs), () => refits++);
    cards.update(ModelCards.keyOf('label', 'classification', DEFAULT_VALIDATION, 42), true);
    const [a, b, c, d] = [run(1), run(2), run(3), run(4)];
    const numbers = (runs: SessionRun[]) => runs.map((r) => r.number).sort((x, y) => x - y);

    cards.showFound([a, b], 'k1');
    expectArray(numbers(cards.found), [1, 2]);
    expect(`${cards.isProtected(a)} ${cards.isCounted(a)}`, 'true false', 'a shown found row');
    cards.setChecked([a], true);

    const refitsBefore = refits;
    cards.setSearchKey('k2');
    expect(`${cards.found.length} ${cards.rows.length}`, '0 0', 'hidden rows are listed');
    expect(`${cards.isProtected(a)} ${cards.isCounted(a)}`, 'false true', 'a hidden found row');
    expectArray(numbers(cards.rowRuns), [1, 2]);
    expect(refits > refitsBefore, true, 'no refit when found rows hide');
    expect(dropped.length, 0, 'hidden rows are dropped');

    cards.showFound([c], 'k2');
    expectArray(numbers(cards.found), [3]);

    cards.setSearchKey('k1');
    expectArray(numbers(cards.found), [1, 2]);
    expectArray(numbers(cards.checked), [1]);

    cards.showFound([d], 'k1');
    expectArray(numbers(cards.found), [4]);
    expectArray(numbers(cards.rowRuns), [3, 4]);
    expectArray(numbers(dropped), [1, 2]);
  });

  test('ModelCards: a data change that hides checked found rows compares only the shown ones; the grid\'s current ' +
    'row is the model made current on leaving', async () => {
    const [a, b, c, f1, f2] = [scored(1, 0.9), scored(2, 0.8), scored(3, 0.7), scored(4, 0.95), scored(5, 0.94)];
    const compared: number[][] = [];
    let isComparing = false;
    // The view's syncComparison: compare two checked rows or more while comparing, else leave for another model.
    const sync = () => {
      const checked = cards.checked;
      compared.push(checked.map((run) => run.number));
      if (checked.length >= 2) {
        isComparing = true;
        cards.setComparing({count: checked.length, verdict: undefined});
      } else if (isComparing) {
        isComparing = false;
        cards.setComparing(null);
        cards.setCurrent(b);
      }
    };
    const cards: ModelCards = new ModelCards(() => {}, () => {}, () => {}, () => sync());
    cards.update(KEY, true);
    cards.setCurrent(a);
    for (const run of [a, b, c])
      cards.pin(run);
    cards.showFound([f1, f2], 'k1');
    const h2 = () => cards.heading.querySelector(':scope > h2')?.textContent;

    cards.setChecked([a, b, f1], true);
    sync();
    expect(h2(), 'Comparing 3 models');
    cards.setSearchKey('k2');
    expectArray(compared[compared.length - 1], [1, 2]);
    expect(h2(), 'Comparing 2 models', 'the comparison kept a hidden found row');

    cards.setSearchKey('k1');
    cards.setChecked([b], false);
    sync();
    expect(h2(), 'Comparing 2 models');
    cards.setSearchKey('k2');
    expectArray(compared[compared.length - 1], [1]);
    expect(`${cards.current?.number} ${cards.grid.dataFrame.currentRowIdx}`,
      `2 ${cards.rows.findIndex((r) => r.run === b)}`, 'the grid\'s current row is not the current model\'s');
  });

  test('ModelGrid: Score shows the validation value, the order and the one Best follow it: a higher value ranks ' +
    'first, a minimized metric the lower; a tie at 3 decimals is broken by the name, Best on the first', async () => {
    const run = (number: number, value: number) => sessionRun(number,
      {engine: emptyEngine(`forge-test-${number}`), hyperparameters: {},
        metrics: {train: {accuracy: value, mae: value}, validation: {accuracy: value, mae: value}}});
    const higher = run(1, 0.9);
    const lower = run(2, 0.88);
    const lowest = run(3, 0.85);
    const grid = new ModelGrid(() => {}, () => {});
    grid.show([lower, lowest, higher], 'accuracy', undefined);
    expectArray(grid.rows.map((r) => `${r.run.number} ${r.score} ${r.isBest}`),
      ['1 0.9 true', '2 0.88 false', '3 0.85 false']);
    expect(ModelGrid.scoreOf(higher, 'accuracy'), 0.9, 'the plain validation value');
    grid.show([lower, lowest, higher], 'mae', undefined);
    expectArray(grid.rows.map((r) => r.run.number), [3, 2, 1]);

    // Values equal at 3 decimals (0.9301, 0.9304, 0.9302): ordered by the name, one Best, the first.
    const ties = [run(5, 0.9304), run(6, 0.9302), run(4, 0.9301)];
    grid.show(ties, 'accuracy', undefined);
    expectArray(grid.rows.map((r) => `${r.run.number} ${r.isBest}`), ['4 true', '5 false', '6 false']);
    grid.show([run(8, 0.5)], 'accuracy', undefined);
    expect(grid.rows[0].isBest, false, 'one row alone is Best');
  });

  test('ModelCards: a Compare cell, Ctrl and Shift check rows without a restore; the header checks all or none; ' +
    'the current row stays, none while comparing', async () => {
    const restored: SessionRun[] = [];
    let changes = 0;
    const cards = cardsWith([], (run) => restored.push(run), () => changes++);
    const [a, b, c] = [scored(1, 0.9), scored(2, 0.8), scored(3, 0.7)];
    cards.setCurrent(b);
    for (const run of [a, b, c])
      cards.pin(run);
    const numbers = () => cards.checked.map((run) => run.number);
    expectArray(cards.rows.map((r) => r.run.number), [1, 2, 3]);
    expect(cards.grid.dataFrame.currentRowIdx, 1);

    cards.click(0, 'Compare');
    expectArray(numbers(), [1]);
    expect(changes, 0, 'the view heard of the check inside the grid\'s click');
    await Promise.resolve();
    expect(`${restored.length} ${cards.grid.dataFrame.currentRowIdx} ${changes}`, '0 1 1');
    cards.click(0, 'Compare');
    expectArray(numbers(), []);

    cards.click(2, 'Model', {ctrl: true});
    expectArray(numbers(), [3]);
    cards.click(0, 'Model', {shift: true});
    expectArray(numbers(), [1, 2, 3]);
    expect(`${restored.length} ${cards.grid.dataFrame.currentRowIdx}`, '0 1', 'a check restored a model');
    cards.setChecked([a, b, c], false);
    cards.click(0, 'Model', {ctrl: true});
    cards.click(1, 'Score', {shift: true});
    expectArray(numbers(), [1, 2]);
    cards.click(0, 'Model', {shift: true});
    expectArray(numbers(), [1, 2]);

    cards.setChecked([a, b, c], false);
    expect(cards.headerState(), 'none');
    cards.clickHeader();
    expect(`${cards.headerState()} ${numbers().length}`, 'all 3');
    cards.clickHeader();
    expect(`${cards.headerState()} ${numbers().length}`, 'none 0');
    cards.click(1, 'Compare');
    expect(cards.headerState(), 'some');

    const chipOf = () => cards.heading.querySelector<HTMLElement>('.forge-verdict');
    const hasStatus = () => cards.heading.querySelector('.forge-card-status:not(.forge-verdict)') !== null;
    cards.setComparing({count: 2, verdict: undefined});
    expect(cards.grid.dataFrame.currentRowIdx, -1, 'a current row while comparing');
    expect(cards.heading.querySelector('h2')?.textContent, 'Comparing 2 models');
    expect(`${chipOf() === null} ${hasStatus()}`, 'true false', 'a verdict or a status without a verdict');
    cards.setComparing({count: 2, verdict: {color: 'warn', text: 'Good model not proven', reason: 'x'}});
    expect(`${chipOf()?.dataset.forgeVerdict} ${chipOf()?.textContent} ${hasStatus()}`,
      'warn !Good model not proven false');
    cards.setComparing({count: 2, verdict: {color: 'good', text: 'Good model found'}});
    expect(`${chipOf()?.dataset.forgeVerdict} ${hasStatus()}`, 'good false', 'the same count kept the old verdict');
    cards.setComparing(null);
    expect(cards.grid.dataFrame.currentRowIdx, 1);
    cards.click(2, 'Model');
    expect(restored.length === 1 && restored[0] === c, true, 'a plain click did not restore');
  });

  test('ModelCards: checks come back after a key change, go with unpin (not as the user\'s check) and follow ' +
    'replacePinned', async () => {
    const changes: boolean[] = [];
    const cards = cardsWith([scored(1, 0.9), scored(2, 0.8)], () => {}, (isCheck) => changes.push(isCheck));
    const [a, b] = cards.rows.map((r) => r.run);
    const numbers = () => cards.checked.map((run) => run.number);
    cards.setChecked([a, b], true);
    cards.update(ModelCards.keyOf('other', 'classification', DEFAULT_VALIDATION, 42), true);
    expect(`${cards.rows.length} ${cards.checked.length}`, '0 0');
    cards.update(KEY, true);
    expectArray(numbers(), [1, 2]);

    cards.unpin(a);
    expectArray(changes, [false]);
    cards.pin(a);
    expectArray(numbers(), [2]);
    cards.replacePinned(b, {...b, number: 9});
    expectArray(numbers(), [9]);
  });

  test('ModelCards: with two shown rows checked the shown model\'s heading starts with the breadcrumb Comparing <N> ' +
    'models', async () => {
    let compares = 0;
    const cards = cardsWith([scored(1, 0.9), scored(2, 0.8)], () => {}, () => {}, () => compares++);
    const [a, b] = cards.rows.map((r) => r.run);
    cards.setCurrent(a);
    const crumb = () => cards.heading.querySelector<HTMLElement>('.forge-heading-crumb');
    const h2 = () => cards.heading.querySelector(':scope > h2')?.textContent;
    expect(`${crumb() === null} ${h2()}`, 'true forge-test-1', 'a breadcrumb without checks');
    cards.setChecked([a], true);
    expect(crumb() === null, true, 'a breadcrumb with one check');
    cards.setChecked([b], true);
    expect(`${cards.heading.firstElementChild === crumb()} ` +
      `${crumb()?.querySelector('.forge-compare-link')?.textContent} ` +
      `${crumb()?.querySelector('.forge-heading-separator') !== null} ${h2()}`,
    'true Comparing 2 models true forge-test-1');
    crumb()?.querySelector<HTMLElement>('.forge-compare-link')?.click();
    expect(compares, 1, 'the link did not ask to compare');
    cards.setComparing({count: 2, verdict: undefined});
    expect(`${crumb() === null} ${h2()}`, 'true Comparing 2 models', 'a breadcrumb while comparing');
  });

  test('ModelCards: labelOf tells same-named models apart by a unique origin, else by run number', async () => {
    const forest = (number: number, overrides: Partial<SessionRun> = {}) =>
      sessionRun(number, {engine: emptyEngine('Random Forest'), ...overrides});
    const found = (number: number) => forest(number, {search: recordOf('best'), settingsStatus: 'Auto-tuned'});
    const labels = (runs: SessionRun[]) => {
      const cards = cardsWith(runs);
      return runs.map((run) => cards.labelOf(run));
    };
    const RF = 'Random Forest';
    expectArray(labels([found(1), forest(2)]), [`${RF} (found)`, RF]);
    expectArray(labels([forest(1, {settingsStatus: 'Auto-tuned'}), forest(2)]), [`${RF} (tuned)`, RF]);
    expectArray(labels([forest(1, {search: recordOf('tune')}), forest(2)]), [`${RF} (tuned)`, RF]);
    expectArray(labels([found(1), forest(3), forest(7)]), [`${RF} (found)`, `${RF} (1)`, `${RF} (2)`]);
    expectArray(labels([forest(7), forest(3)]), [`${RF} (2)`, `${RF} (1)`]);
    expectArray(labels([found(5), found(2), forest(3)]), [`${RF} (3)`, `${RF} (1)`, `${RF} (2)`]);
    expectArray(labels([found(1), forest(2, {settingsStatus: 'Auto-tuned'})]), [`${RF} (found)`, `${RF} (tuned)`]);
    expectArray(labels([forest(1), scored(2, 0.5)]), [RF, 'forge-test-2']);
  });
});

const KEY = ModelCards.keyOf('label', 'classification', DEFAULT_VALIDATION, 42);

function scored(number: number, accuracy: number): SessionRun {
  return sessionRun(number, {engine: emptyEngine(`forge-test-${number}`), hyperparameters: {},
    metrics: {train: {accuracy}, validation: {accuracy}}});
}

function recordOf(mode: 'best' | 'tune'): SearchRecord {
  return {mode, metric: 'accuracy', seed: 1, trials: 2, completed: 2, pruned: 0, failed: 0, elapsedMs: 1,
    stopped: 'trials', leaders: []};
}

/** A {@link ModelCards} of the data of {@link KEY} with [runs] added with "+". */
function cardsWith(runs: SessionRun[], onRestore: (run: SessionRun) => void = () => {},
  checksChanged: (isCheck: boolean) => void = () => {}, compare: () => void = () => {}): ModelCards {
  const cards = new ModelCards(onRestore, () => {}, () => {}, () => {},
    {checksChanged, compare, rankChanged: () => {}});
  cards.update(KEY, true);
  for (const run of runs)
    cards.pin(run);
  return cards;
}
