import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {NO_NAME} from '../storage/model-fields';
import {DEFAULT_VALIDATION} from '../training/k-fold';
import {SearchRecord} from '../training/search';
import {ModelCards} from '../ui/model-cards';
import {MAX_MODEL_ROWS, ModelGrid} from '../ui/model-grid';
import {RunInfo} from '../ui/run-info';
import {SessionRun} from '../ui/runs-panel';
import {emptyEngine, isDisabled, sessionRun, unsteadySizes} from './test-data';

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
    const sync = () => {
      // The view's syncComparison: compare two checked rows or more while comparing, else leave for another model.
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
    cards.rename(a, 'Mine');
    expect(h2(), 'Mine', 'the heading does not show the row\'s name');
    cards.setComparing({count: 2, verdict: undefined});
    expect(`${crumb() === null} ${h2()}`, 'true Comparing 2 models', 'a breadcrumb while comparing');
  });

  test('ModelCards: a row is named once when added: the method\'s name, else the smallest free number', async () => {
    const [a, b, c] = [forest(1), forest(2), forest(3)];
    const cards = cardsWith([a, b, c]);
    const names = (runs: SessionRun[]) => runs.map((run) => cards.nameOf(run));
    expectArray(names([a, b, c]), [RF, `${RF} (1)`, `${RF} (2)`]);
    cards.unpin(a);
    expectArray(names([b, c]), [`${RF} (1)`, `${RF} (2)`]);
    const d = forest(4);
    cards.pin(d);
    expect(cards.nameOf(d), RF, 'the free name was not given');
    const e = found(5);
    cards.pin(e);
    expect(cards.nameOf(e), `${RF} (3)`, 'the origin counts in the name');
  });

  test('ModelCards: found rows\' names: a hidden search\'s row holds its name, a new Find frees its own, "+" keeps ' +
    'one', async () => {
    const [rfA, rfB, rfC, rfHand] = [found(1), found(2), found(3), forest(4)];
    const cards = cardsWith([]);
    cards.showFound([rfA], 'k1');
    expect(cards.nameOf(rfA), RF);
    cards.setSearchKey('k2');
    cards.pin(rfHand);
    expect(cards.nameOf(rfHand), `${RF} (1)`, 'a hidden found row\'s name was given again');
    cards.setSearchKey('k1');
    expect(cards.rename(rfA, 'Mine'), true);
    cards.pin(rfA);
    expect(`${cards.nameOf(rfA)} ${cards.isFound(rfA)}`, 'Mine false', '"+" lost the found row\'s name');
    cards.showFound([rfB], 'k1');
    expect(cards.nameOf(rfB), RF);
    cards.showFound([rfC], 'k1');
    expect(`${cards.nameOf(rfC)} ${cards.rowRuns.includes(rfB)}`, `${RF} false`,
      'the replaced row\'s name is not free');
  });

  test('ModelCards: rename refuses an empty or taken name; the cell edit and the dialog share the rule', async () => {
    let renames = 0;
    const cards = cardsWith([scored(1, 0.9), scored(2, 0.8)], () => {}, () => {}, () => {}, () => renames++);
    const [a, b] = cards.rows.map((r) => r.run);
    const cellOf = (run: SessionRun) => cards.grid.dataFrame.get('Model', cards.rows.findIndex((r) => r.run === run));
    expect(cards.renameProblem(a, '  '), NO_NAME);
    expect(cards.renameProblem(a, cards.nameOf(b)), 'Another model in Compared models has this name.');
    expect(cards.renameProblem(a, cards.nameOf(a)) === null, true, 'its own name is refused');

    expect(cards.rename(a, '  New '), true);
    expect(`${cards.nameOf(a)} ${cellOf(a)} ${cards.renamedNameOf(a)} ${renames}`, 'New New New 1');
    expect(cards.renamedNameOf(b) === undefined, true, 'a row never renamed has a renamed name');

    cards.setCurrent(a);
    const row = cards.rows.findIndex((r) => r.run === a);
    cards.grid.dataFrame.set('Model', row, '');
    cards.editCell(row, '');
    expect(`${cards.nameOf(a)} ${cellOf(a)}`, 'New New', 'an empty edit was taken or the cell kept it');
    cards.grid.dataFrame.set('Model', row, cards.nameOf(b));
    cards.editCell(row, cards.nameOf(b));
    expect(`${cards.nameOf(a)} ${cellOf(a)} ${renames}`, 'New New 1', 'a taken name was taken or the cell kept it');

    const newer = {...a, number: 9};
    cards.replacePinned(a, newer);
    expect(`${cards.nameOf(newer)} ${cards.renamedNameOf(newer)}`, 'New New', 'the row lost its name');

    const dialog = cards.openRenameDialog(newer);
    try {
      const ok = dialog.getButton('OK');
      const input = dialog.input('Name');
      input.value = '';
      expect(isDisabled(ok), true, 'OK takes an empty name');
      input.value = 'X';
      expect(isDisabled(ok), false, 'OK refuses a free name');
    } finally {
      dialog.close();
    }
  });

  test('ModelCards: only the current model\'s row is renamed in place, never while comparing', async () => {
    const cards = cardsWith([scored(1, 0.9), scored(2, 0.8)]);
    const [a, b] = cards.rows.map((r) => r.run);
    cards.setCurrent(a);
    const rowOf = (run: SessionRun) => cards.rows.findIndex((r) => r.run === run);
    expect(`${cards.canRename(rowOf(a))} ${cards.canRename(rowOf(b))}`, 'true false');
    cards.setComparing({count: 2, verdict: undefined});
    expect(cards.canRename(rowOf(a)), false, 'renamed in place while comparing');
  });

  test('ModelCards: an edit of another row\'s Model cell is dropped; the grid keeps its rows', async () => {
    let renames = 0;
    const cards = cardsWith([scored(1, 0.9), scored(2, 0.8)], () => {}, () => {}, () => {}, () => renames++);
    const [a, b] = cards.rows.map((r) => r.run);
    cards.setCurrent(a);
    const row = cards.rows.findIndex((r) => r.run === b);
    const name = cards.nameOf(b);
    cards.grid.dataFrame.set('Model', row, 'Typed');
    cards.editCell(row, 'Typed');
    expect(`${cards.nameOf(b)} ${cards.grid.dataFrame.get('Model', row)} ${cards.grid.dataFrame.rowCount} ${renames}`,
      `${name} ${name} 2 0`, 'another row was renamed or the cell kept the typed value');
  });

  test('ModelGrid: the Model tooltip\'s origin line: the best model search, the settings search, else the kind',
    async () => {
      const lineOf = (run: SessionRun) => ModelGrid.modelTooltip(run, RF).children[1]?.textContent;
      const hand = forest(3);
      expectArray([lineOf(found(1)), lineOf(forest(2, {search: recordOf('tune')})), lineOf(hand)],
        ['Found by the best model search', 'Found by the settings search',
          RunInfo.headKind(hand) ?? RunInfo.NO_SETTINGS]);
    });

  test('ModelGrid: Remove... asks first', async () => {
    let removed = 0;
    const dialog = ModelGrid.confirmRemove('X', () => removed++);
    try {
      expect(removed, 0, 'removed before OK');
      dialog.getButton('OK').click();
      expect(removed, 1, 'OK did not remove');
    } finally {
      if (dialog.root.isConnected)
        dialog.close();
    }
  });
});

const RF = 'Random Forest';

function forest(number: number, overrides: Partial<SessionRun> = {}): SessionRun {
  return sessionRun(number, {engine: emptyEngine(RF), ...overrides});
}

function found(number: number): SessionRun {
  return forest(number, {search: recordOf('best'), settingsStatus: 'Auto-tuned'});
}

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
  checksChanged: (isCheck: boolean) => void = () => {}, compare: () => void = () => {},
  namesChanged: () => void = () => {}): ModelCards {
  const cards = new ModelCards(onRestore, () => {}, () => {}, () => {},
    {checksChanged, compare, rankChanged: () => {}, namesChanged});
  cards.update(KEY, true);
  for (const run of runs)
    cards.pin(run);
  return cards;
}
