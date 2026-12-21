import * as grok from 'datagrok-api/grok';
import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {RunInfo} from '../ui/run-info';
import {SessionRun} from '../ui/runs-panel';
import {FoundSearch} from '../ui/search-results';
import {TrainView} from '../ui/train-view';
import {balloonWith, cancelAtGate, cancelOnceShown, changeTable, chooseAuto, closeTrainView, columnsOf, comparedRows,
  deleteRunsOf, edaEngine, EngineGate, failingFits, findBest, gatedFits, isDisabled, isSettled, isShown, keptStatus,
  modelTipLine, openIris, openTrainView, searchBest, setTargetBack, taskBarEntries, taskBarEntry, TIMEOUT, trainState,
  twoClassTable, WAIT_MS, withEngine, withKeptModels} from './test-data';

const FOUND_METHODS = ['Decision Tree', 'LDA'];

/** The best model search [view] lists in **Compared models**; a test without one fails. */
function foundSearchOf(view: TrainView): FoundSearch {
  const search = view.foundSearch;
  if (search === undefined)
    throw new Error(`No search: runs ${view.runs.map((r) => r.engine.name).join(', ')}`);
  return search;
}

/** Shows [run] in [view] through its row ([show], by default a restore) and waits until it is shown. */
async function showFound(view: TrainView, run: SessionRun, show = () => view.restoreRun(run)): Promise<void> {
  show();
  await waitUntil(() => isSettled(view) && view.lastTraining?.run === run,
    () => `${run.engine.name} is not shown: ${trainState(view)}`, TIMEOUT);
}

category('UI: Best model search', () => {
  test('A found model whose kept model went trains again to the same predictions, records nothing and is kept again',
    async () => withKeptModels({}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await findBest(view, FOUND_METHODS);
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
        const count = view.runs.length;
        await showFound(view, other);
        const found = view.lastTraining?.result.outOfFold.prediction.toList() ?? [];
        await showFound(view, winner);
        TrainView.keptModels.release(other);
        await showFound(view, other);
        expect(view.runs.length, count, 'the retrain recorded a run');
        expectArray(view.lastTraining?.result.outOfFold.prediction.toList() ?? [], found);
        expect(found.length > 0, true, 'no predictions');
        expect(keptStatus(other), 'kept');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 2});

  test('"+" keeps a found row without the search\'s line; a second Find replaces the search\'s rows of Compared ' +
    'models, keeps the "+" one and releases the replaced ones', async () =>
    withKeptModels({}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await findBest(view, FOUND_METHODS);
        const cards = view.modelCards;
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
        expectArray(comparedRows(view), [`${winner.engine.name} (found)`, `${other.engine.name} (found)`]);
        const foundLine = 'Found by the best model search';
        expectArray([modelTipLine(view, winner), modelTipLine(view, other)], [foundLine, foundLine]);
        expect(isDisabled(cards.addButton), false, '"+" is disabled on a found row');
        cards.addButton.click();
        expect(`${cards.pinned[0] === winner} ${cards.isFound(winner)} ${modelTipLine(view, winner)}`,
          `true false ${RunInfo.headKind(winner) ?? RunInfo.NO_SETTINGS}`,
          '"+" did not keep the winner with its kind line');
        expect(isDisabled(cards.addButton), true, '"+" stays enabled on a kept row');
        expect(modelTipLine(view, other), foundLine, '"+" took the other row\'s line');
        await showFound(view, other);
        const count = view.runs.length;
        await findBest(view, FOUND_METHODS);
        expect(view.runs.length, count + 2);
        const found = foundSearchOf(view).models.map((m) => m.run);
        const rows = cards.rows.map((r) => r.run);
        expect(`${rows.includes(winner)} ${cards.isFound(winner)} ${rows.includes(other)}`, 'true false false',
          'the second Find did not replace the search\'s rows');
        expect(rows.filter((r) => r !== winner).every((r) => found.includes(r) && cards.isFound(r)), true,
          'a row is neither kept nor the second search\'s');
        expect(`${keptStatus(winner)} ${keptStatus(other)}`, 'kept undefined', 'kept models');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 3});

  test('Every found model of a Find over more methods than the count cap is kept, outside the cap', async () =>
    withKeptModels({maxCount: 2}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await chooseAuto(view);
        await searchBest(view, [...FOUND_METHODS, 'Naive Bayes'], {maxTrials: 3});
        const runs = foundSearchOf(view).models.map((m) => m.run);
        expect(runs.length, 3, 'not three found models');
        expectArray(runs.map(keptStatus), ['kept', 'kept', 'kept']);
        expect(view.modelCards.found.length, 3, 'not three search\'s rows in Compared models');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 3});

  test('A Features or Target change hides the search\'s rows of Compared models and Best model search and lets their ' +
    'kept models count; the change undone shows them again; the "+" rows stay', async () =>
    withKeptModels({}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        for (const change of ['Features', 'Target']) {
          await findBest(view, FOUND_METHODS);
          const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
          const features = view.featuresInput.value;
          view.modelCards.addButton.click();
          expect(view.modelCards.pinned.includes(winner), true, `${change}: "+" did not add the winner`);
          if (change === 'Features')
            view.featuresInput.value = columnsOf(iris, ['Sepal.Length', 'Sepal.Width', 'Petal.Width']);
          else
            view.targetInput.value = iris.getCol('Petal.Length');
          await waitUntil(() => view.foundSearch === undefined, `${change}: the search stays`, WAIT_MS);
          expect(`${view.modelCards.found.length} ${view.modelCards.pinned.includes(winner)}`, '0 true',
            `${change}: the search's rows stay or the "+" one went`);
          view.panes.render();
          expect(view.panes.hasSearchPane, false, `${change}: Best model search shown`);
          expect(`${keptStatus(other)} ${view.modelCards.isCounted(other)}`, 'kept true',
            `${change}: the hidden row's kept model`);
          if (change === 'Features')
            view.featuresInput.value = features;
          else
            setTargetBack(view, iris.getCol('Species'), features);
          await waitUntil(() => view.foundSearch !== undefined && isSettled(view),
            () => `${change} undone: no search, ${trainState(view)}`, WAIT_MS);
          expect(view.modelCards.found.includes(other), true, `${change} undone: the search's rows stay hidden`);
          view.panes.render();
          expect(view.panes.hasSearchPane, true, `${change} undone: no Best model search`);
          view.modelCards.unpin(winner);
        }
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 4});

  test('Under Auto, a Target change and back shows the search\'s winner with its found rows and Best model search, ' +
    'nothing recorded; a released winner trains again; Auto on the same data keeps Already searched; a new Find ' +
    'replaces the data\'s results', async () => withKeptModels({}, async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    const heading = () => view.modelCards.heading.textContent ?? '';
    const results = () => view.root.querySelector('.forge-results-body')?.textContent ?? '';
    try {
      await findBest(view, FOUND_METHODS);
      const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
      const labels = comparedRows(view);
      const count = view.runs.length;
      const features = view.featuresInput.value;
      const species = iris.getCol('Species');
      const toPetalWidth = () => setTargetBack(view, iris.getCol('Petal.Width'),
        columnsOf(iris, ['Sepal.Length', 'Sepal.Width', 'Petal.Length']));
      const restored = (what: string) => waitUntil(() => isSettled(view) && view.lastTraining?.run === winner,
        () => `${what}: the winner is not shown, ${trainState(view)}`, WAIT_MS);

      toPetalWidth();
      await chooseAuto(view);
      expect(`${heading().includes('Not searched yet')} ${view.foundSearch === undefined} ` +
        `${view.modelCards.found.length}`, 'true true 0', `other data: ${heading()}`);

      setTargetBack(view, species, features);
      await restored('the target back');
      expect(`${view.methodInput.value} ${view.modelCards.current === winner} ${view.modelCards.notTrained === null}`,
        `${winner.engine.name} true true`, 'the restored winner');
      expectArray(comparedRows(view), labels);
      view.panes.render();
      expect(`${view.panes.hasSearchPane} ${view.runs.length}`, `true ${count}`, 'Best model search or a record');

      await chooseAuto(view);
      expect(`${heading().includes('Already searched')} ${view.lastTraining === undefined}`, 'true true',
        `Auto on the same data: ${heading()}`);
      expect(results().startsWith('The best model is in the Compared models list.'), true, results());

      toPetalWidth();
      TrainView.keptModels.release(winner);
      setTargetBack(view, species, features);
      await restored('a released winner');
      expect(`${view.runs.length} ${keptStatus(winner)}`, `${count} kept`, 'the released winner');

      await chooseAuto(view);
      await searchBest(view, FOUND_METHODS);
      expect(view.runs.length, count + 2, 'the new Find\'s records');
      expect(view.modelCards.found.some((run) => run === winner || run === other), false,
        'the new Find kept the old rows');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }), {timeout: TIMEOUT * 3});

  test('Under Auto, removing the found rows of Compared models leaves only Click Find to run the search again. in ' +
    'the hint', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    const hint = () => view.root.querySelector('.forge-results-body')?.textContent ?? '';
    try {
      await findBest(view, FOUND_METHODS);
      await chooseAuto(view);
      await waitUntil(() => hint().startsWith('The best model is in the Compared models list.'),
        () => `after a Find: ${hint()}`, WAIT_MS);
      const cards = view.modelCards;
      for (const run of cards.found)
        cards.removeRow(cards.rows.findIndex((r) => r.run === run));
      await waitUntil(() => hint() === 'Click Find to run the search again.',
        () => `the found rows removed: ${hint()}`, WAIT_MS);
      const features = view.featuresInput.value;
      view.targetInput.value = iris.getCol('Petal.Width');
      setTargetBack(view, iris.getCol('Species'), features);
      await waitUntil(() => isSettled(view) && (cards.heading.textContent ?? '').includes('Already searched'),
        () => `The target back: ${cards.heading.textContent}, ${trainState(view)}`, WAIT_MS);
      expect(`${hint()} ${view.lastTraining === undefined} ${cards.found.length}`,
        'Click Find to run the search again. true 0', 'the removed rows came back');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT * 2});

  test('A cancel of Find in the search or while the found models train shows only Search cancelled.; nothing is ' +
    'recorded and the results stay', async () => {
    for (const phase of ['search', 'found models']) {
      const iris = await openIris();
      const gate = new EngineGate();
      // The search's fits, or the found models' once the view is in that phase.
      const armed = {isOn: false, phase: (): string | undefined => undefined};
      const view = await openTrainView(iris, withEngine(gatedFits(edaEngine('LDA'), gate,
        () => armed.isOn && (phase === 'search' || armed.phase() === 'finalists'))));
      armed.phase = () => view.findPhase;
      try {
        await chooseAuto(view);
        const before = view.runs.length;
        const rowsBefore = comparedRows(view);
        // The task bar entry and the balloon of the phase before are gone, so neither is taken for this one's.
        for (let b = balloonWith('Search cancelled.'); b !== null; b = balloonWith('Search cancelled.'))
          b.remove();
        await waitUntil(() => taskBarEntry('Finding best model') === undefined, 'An earlier Find stays in the task bar',
          WAIT_MS);
        armed.isOn = true;
        await cancelAtGate(gate, searchBest(view, FOUND_METHODS),
          () => cancelOnceShown('Finding best model', WAIT_MS));
        await waitUntil(() => balloonWith('Search cancelled.') !== null, `${phase}: no Search cancelled.`, WAIT_MS);
        expect(balloonWith('the best so far') === null, true, `${phase}: the best so far is trained`);
        expect(view.runs.length, before, `${phase}: a run was recorded`);
        expect(view.foundSearch === undefined && view.lastTraining === undefined, true, `${phase}: a model is shown`);
        expectArray(comparedRows(view), rowsBefore);
        expect(view.modelCards.heading.textContent?.includes('Not searched yet'), true,
          `${phase}: a cancelled Find reads as searched`);
      } finally {
        gate.open();
        await closeTrainView(view, [iris]);
      }
    }
  }, {timeout: TIMEOUT * 3});

  test('A Find of one method adds a row to Compared models, no Best model search; a Find whose found models all fail ' +
    'keeps the last search\'s rows and shows the error; a Table change clears them', async () => {
    const iris = await openIris();
    const error = 'forge-test: the found model fails';
    const failing = {isOn: false};
    const view = await openTrainView(iris, withEngine(failingFits(edaEngine('LDA'), error,
      () => failing.isOn && view.findPhase === 'finalists')));
    const other = grok.shell.addTable(twoClassTable(200));
    try {
      await findBest(view, ['LDA']);
      expectArray(comparedRows(view), ['LDA (found)']);
      view.panes.render();
      expect(view.panes.hasSearchPane, false, 'one found model shows Best model search');
      await findBest(view, FOUND_METHODS);
      const found = foundSearchOf(view);
      const rows = comparedRows(view);
      expect(found.models.length, 2);
      failing.isOn = true;
      await searchBest(view, ['LDA']);
      await waitUntil(() => balloonWith(error) !== null, 'The failure is not shown', WAIT_MS);
      expect(`${view.foundSearch === found} ${comparedRows(view).join()}`, `true ${rows.join()}`,
        'a Find without a found model changed Compared models');
      await changeTable(view, other);
      expect(`${view.foundSearch === undefined} ${view.modelCards.rows.length} ${isShown(view.modelCards.group.root)}`,
        'true 0 false', 'a Table change keeps the search\'s rows');
    } finally {
      await closeTrainView(view, [iris, other]);
      grok.shell.closeTable(other);
    }
  }, {timeout: TIMEOUT * 3});
});

/** Opens a Train view on iris whose LDA fits wait for a gate once armed; [prepare] readies the view and gives the
 * action that starts the work (a training or a search showing the task-bar entry [entryText]), which runs with the
 * gate armed; then closes the view and expects the entry gone while the work still waits at the gate. */
async function expectProgressClosedOnViewClose(entryText: string,
  prepare: (view: TrainView) => Promise<() => void>): Promise<void> {
  const iris = await openIris();
  const gate = new EngineGate();
  const armed = {isOn: false};
  const view = await openTrainView(iris, withEngine(gatedFits(edaEngine('LDA'), gate, () => armed.isOn)));
  let isClosed = false;
  try {
    const start = await prepare(view);
    const earlier = new Set(taskBarEntries());
    armed.isOn = true;
    start();
    const entryOf = () => taskBarEntry(entryText, earlier);
    await waitUntil(() => entryOf() !== undefined, () => `No ${entryText} progress: ${trainState(view)}`, WAIT_MS);
    await gate.started;
    const entry = entryOf()!;
    view.close();
    isClosed = true;
    await waitUntil(() => !entry.isConnected, `The ${entryText} progress stays while its work waits`, WAIT_MS);
    expect(view.isTraining, true, 'The work ended before the gate opened');
  } finally {
    gate.open();
    if (isClosed) {
      await waitUntil(() => !view.isTraining, 'A training outlives the view', TIMEOUT);
      await deleteRunsOf([iris]);
    } else
      await closeTrainView(view, [iris]);
  }
}

category('UI: Best model search', () => {
  test('A found model\'s retrain closes its task-bar progress at once when the view closes', async () =>
    withKeptModels({}, async () => {
      await expectProgressClosedOnViewClose('Training LDA model', async (view) => {
        await findBest(view, FOUND_METHODS);
        const runs = foundSearchOf(view).models.map((m) => m.run);
        const lda = runs.find((r) => r.engine.name === 'LDA');
        const other = runs.find((r) => r.engine.name !== 'LDA');
        if (lda === undefined || other === undefined)
          throw new Error(`The found models: ${runs.map((r) => r.engine.name).join(', ')}`);
        await showFound(view, other);
        TrainView.keptModels.release(lda);
        return () => view.restoreRun(lda);
      });
    }), {timeout: TIMEOUT * 2});

  test('A Find closes its task-bar progress at once when the view closes', async () =>
    expectProgressClosedOnViewClose('Finding best model', async (view) => {
      await chooseAuto(view);
      return () => void view.startSearch('best', {metric: 'balancedAccuracy', strategy: 'equal', maxTrials: 2,
        methods: FOUND_METHODS});
    }), {timeout: TIMEOUT * 2});
});
