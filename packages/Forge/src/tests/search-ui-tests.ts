import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, expectFloat, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {directionOf} from '../training/search';
import {ModelGrid} from '../ui/model-grid';
import {RunInfo} from '../ui/run-info';
import {SessionRun} from '../ui/runs-panel';
import {FoundSearch, SearchResults} from '../ui/search-results';
import {TrainView} from '../ui/train-view';
import {balloonWith, cancelAtGate, cancelOnceShown, changeTable, chooseAuto, closeTrainView, columnsOf, comparedRows,
  edaEngine, EngineGate, failingFits, findBest, gatedFits, isDisabled, isSettled, isShown, keptStatus, legendLayout,
  legendPlacement, MEASUREMENTS, modelTipLine, openIris, openTrainView, searchBest, taskBarEntry, TIMEOUT, trainState,
  twoClassTable, unsteadySizes, valuesOf, WAIT_MS, withEngine, withKeptModels} from './test-data';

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
  test('A Find of two methods records a run per found model, the winner current; Compared models, the Leaderboard ' +
    'and the heat map show the runs\' values; clicks show the same numbers every time and record nothing', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const before = view.runs.length;
      await findBest(view, FOUND_METHODS);
      expect(view.runs.length, before + 2, 'not one run per found model');
      const search = foundSearchOf(view);
      const {metric} = search.plan;
      const runs = search.models.map((m) => m.run);
      const [winner] = runs;
      expect(view.runs[0] === winner && view.modelCards.current === winner, true, 'the winner is not current');
      const cards = view.modelCards;
      expect(isShown(cards.group.root) && cards.group.isExpanded, true, 'Compared models hidden');
      expect(cards.rows.find((r) => r.isCurrentModel)?.run === winner, true, 'the winner\'s row is not current');
      expect(runs.every((r) => r.settingsStatus === 'Auto-tuned' && r.search !== undefined), true,
        'a found model is not Auto-tuned');
      const scores = runs.map((r) => ModelGrid.scoreOf(r, metric) ?? NaN);
      expectArray(cards.rows.map((r) => r.score ?? NaN), runs.map((r) => r.metrics?.validation[metric] ?? NaN));
      expect(cards.rows.every((r, i) => r.run === runs[i] && r.isFound), true, 'the rows are not the found models');
      expect(scores.every((s, i) => i === 0 || directionOf(metric) * (scores[i - 1] - s) >= -1e-6), true,
        `not ordered by the cautious score: ${scores.join(', ')}`);

      view.panes.render();
      expect(view.panes.hasSearchPane, true, 'no Best model search');
      const results = new SearchResults(search, winner, () => {});
      const board = results.leaderboard.dataFrame;
      expect(board.columns.names().includes('#'), false, 'the Leaderboard has a # column');
      for (const [i, run] of runs.entries()) {
        expectFloat(board.columns.byIndex(1).get(i), run.metrics?.validation[metric] ?? NaN, 1e-6, 'Leaderboard');
        expectFloat(board.columns.byIndex(3).get(i), scores[i], 1e-6, 'Leaderboard cautious');
      }
      expect(`${metric} ${results.chartTitle}`, 'balancedAccuracy Recall by class');
      expect(SearchResults.chartTermOf(search), 'classHeatMap');
      expect(results.chartRoot?.childElementCount, 1, 'the heat map has notes');
      const heat = results.chart;
      if (!(heat instanceof DG.Grid))
        throw new Error('The chart of a multiclass search is not a heat map');
      expect(heat.dataFrame.columns.names().includes('#'), false, 'the heat map has a # column');
      const blueWhiteRed = JSON.stringify([DG.Color.blue, DG.Color.white, DG.Color.red]);
      const classCols = heat.dataFrame.columns.toList().slice(2);
      const cellValues = classCols.flatMap((c) => c.toList()).filter((v): v is number => typeof v === 'number');
      for (const col of classCols) {
        expect(`${col.name} ${col.meta.colors.getType()} ${col.getTag(DG.TAGS.COLOR_CODING_LINEAR)}`,
          `${col.name} ${DG.COLOR_CODING_TYPE.LINEAR} ${blueWhiteRed}`, 'not blue-white-red, the best red');
      }
      for (const col of classCols) {
        expectFloat(Number(col.getTag(DG.TAGS.COLOR_CODING_SCHEME_MAX)), Math.max(...cellValues), 1e-6,
          `${col.name}: not one shared scale`);
      }
      const mainName = heat.dataFrame.columns.byIndex(1).name;
      expect(`${heat.dataFrame.col(mainName)?.meta.colors.getType()} ${heat.col(mainName)?.isTextColorCoded}`,
        `${DG.COLOR_CODING_TYPE.OFF} false`, 'the main column is colour-coded');
      const marked = classCols.flatMap((c) => runs.map((_, i) => heat.cell(c.name, i).customText ?? ''))
        .filter((t) => t.includes('▼'));
      expect(marked.length, 0, `cells marked ▼: ${marked.join(', ')}`);
      const widthOf = (name: string) => heat.columns.byName(name)?.width ?? NaN;
      const classWidth = Math.max(...classCols.map((c) => widthOf(c.name)));
      expect(widthOf(mainName) <= classWidth + 12, true,
        `${mainName} is ${widthOf(mainName)} px, the class columns up to ${classWidth} px`);
      expect(mainName.includes(' ') && heat.props.colHeaderHeight >= 36, true,
        `the header row is ${heat.props.colHeaderHeight} px for ${mainName}`);
      for (const [i, run] of runs.entries())
        expectFloat(heat.dataFrame.columns.byIndex(1).get(i), cards.rows[i].score ?? NaN, 1e-6, run.engine.name);
      expectArray(heat.dataFrame.columns.toList().slice(2).map((c) => c.name).sort(),
        iris.getCol('Species').categories);

      for (let k = 0; k < 3; k++) {
        for (const run of [runs[1], winner]) {
          await showFound(view, run, () => cards.clickRow(cards.rows.findIndex((r) => r.run === run)));
          expectFloat(view.lastTraining?.result.metrics.validation[metric] ?? NaN,
            cards.rows.find((r) => r.run === run)?.score ?? NaN, 1e-12, `${run.engine.name}, click ${k + 1}`);
          expect(cards.heading.textContent?.includes(run.engine.name), true, 'the heading');
          expect(cards.rows.find((r) => r.isCurrentModel)?.run === run, true, 'the found model\'s row is not current');
          expect(cards.grid.dataFrame.currentRowIdx, cards.rows.findIndex((r) => r.run === run), 'the current row');
        }
      }
      expect(view.runs.length, before + 2, 'a click recorded a run');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT * 3});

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

  test('A Features or Target change drops the search\'s rows of Compared models, Best model search and their kept ' +
    'models, but the rows added with "+"', async () => withKeptModels({}, async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      for (const change of ['Features', 'Target']) {
        await findBest(view, FOUND_METHODS);
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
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
        expect(`${keptStatus(winner)} ${keptStatus(other)}`, 'kept undefined', `${change}: kept models`);
        view.modelCards.unpin(winner);
        if (change === 'Features')
          view.featuresInput.value = columnsOf(iris, MEASUREMENTS);
      }
    } finally {
      await closeTrainView(view, [iris]);
    }
  }), {timeout: TIMEOUT * 4});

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
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT * 2});

  test('A Leaderboard hover shows only its model\'s curve; a hover over the chart fades the other curves and moves ' +
    'the Leaderboard; leaving restores them; Compared models are not linked to the chart', async () => {
    const table = grok.shell.addTable(twoClassTable(600));
    const view = await openTrainView(table);
    const host = DG.View.create();
    try {
      await findBest(view, FOUND_METHODS);
      const runs = foundSearchOf(view).models.map((m) => m.run);
      const panel = ui.div([view.panes.render()], 'grok-prop-panel');
      panel.style.width = '450px';
      host.append(panel);
      grok.shell.addView(host);
      await waitUntil(() => view.panes.searchResults?.chart instanceof DG.ScatterPlotViewer,
        'No ROC curves in Best model search', WAIT_MS);
      const results = view.panes.searchResults;
      const chart = results?.chart;
      if (results === null || results === undefined || !(chart instanceof DG.ScatterPlotViewer))
        throw new Error('No ROC curves in Best model search');
      expect(SearchResults.chartTermOf(foundSearchOf(view)), 'rocCurve');
      const leaderboardPane = view.panes.leaderboardPane;
      if (leaderboardPane === null)
        throw new Error('No Leaderboard pane');
      expect(`${leaderboardPane.expanded} ${results.leaderboard.root.isConnected}`, 'false false', 'Leaderboard open');
      const model = chart.dataFrame.getCol('Model');
      const alphas = () => {
        const colors: unknown = JSON.parse(model.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) ?? '{}');
        return colors !== null && typeof colors === 'object' ?
          Object.values(colors).map((c) => typeof c === 'number' ? c >>> 24 : -1) : [];
      };
      const curve = chart.dataFrame;
      const rowsOf = (run: SessionRun) => Array.from({length: curve.rowCount}, (_, i) => i)
        .filter((i) => `${model.get(i)}`.startsWith(`${run.engine.name} (AUC `));
      /** The chart frame's filter shows exactly [run]'s rows, or every row without one. */
      const showsOnly = (run: SessionRun | undefined) => {
        const shown = run === undefined ? curve.rowCount : rowsOf(run).length;
        return curve.filter.trueCount === shown && (run === undefined || rowsOf(run).every((i) => curve.filter.get(i)));
      };
      const axes = () => [chart.viewport.x, chart.viewport.y, chart.viewport.width, chart.viewport.height]
        .map((v) => v.toFixed(6)).join(' ');
      const unfiltered = axes();
      expect(['xMin', 'xMax', 'yMin', 'yMax', 'markerType', 'linesWidth'].map((p) => chart.props.get(p) ?? '')
        .join(' '), `    ${DG.MARKER_TYPE.DOT} 3`, 'the ROC look, or a custom axis range (range sliders shown)');
      expect(chart.props.get('legendPosition'), 'RightBottom');
      await waitUntil(() => legendPlacement(chart) === 'corner rightBottom',
        () => `the legend in the corner: ${legendPlacement(chart)}`, WAIT_MS);
      const height = chart.root.offsetHeight;
      expect(await unsteadySizes([chart.root, view.modelCards.grid.root]), '', 'the chart or Compared models tremble');
      const board = results.leaderboard.dataFrame;
      const compared = view.modelCards.grid.dataFrame;
      const comparedRow = view.modelCards.rows.findIndex((r) => r.run === runs[1]);
      compared.mouseOverRowIdx = comparedRow;
      board.mouseOverRowIdx = 0;
      await waitUntil(() => showsOnly(runs[0]),
        () => `a Leaderboard hover: ${curve.filter.trueCount} rows shown`, WAIT_MS);
      expect(alphas().every((a) => a === 255), true, 'a grid hover faded the curves');
      expect(`${axes()} ${chart.root.offsetHeight}`, `${unfiltered} ${height}`, 'a hover moved the axes or the height');
      board.mouseOverRowIdx = -1;
      await waitUntil(() => showsOnly(undefined),
        () => `the hover stays: ${curve.filter.trueCount} rows shown`, WAIT_MS);
      expect(`${compared.mouseOverRowIdx} ${board.mouseOverRowIdx} ${alphas().every((a) => a === 255)}`,
        `${comparedRow} -1 true`, 'Compared models and the chart are linked');
      compared.mouseOverRowIdx = -1;

      curve.mouseOverRowIdx = rowsOf(runs[1])[0];
      await waitUntil(() => board.mouseOverRowIdx === 1, 'a chart hover did not reach the Leaderboard', WAIT_MS);
      expect(alphas().filter((a) => a < 255).length, runs.length - 1, 'a chart hover did not fade the other curves');
      expect(`${showsOnly(undefined)} ${compared.mouseOverRowIdx}`, 'true -1',
        'a chart hover filtered the chart or reached Compared models');
      curve.mouseOverRowIdx = -1;
      await waitUntil(() => board.mouseOverRowIdx === -1 && alphas().every((a) => a === 255) &&
        showsOnly(undefined), () => `the chart hover stays: alphas ${alphas().join(', ')}`, WAIT_MS);
      const passes = () => Number(chart.root.querySelector('.d4-legend')?.getAttribute('data-legend-passes') ?? 0);
      const passesBefore = passes();
      panel.style.width = '220px';
      await waitUntil(() => passes() > passesBefore, 'a narrow pane did not place the legend again', WAIT_MS);
      expect(`${legendPlacement(chart)} ${chart.root.offsetHeight}`, `corner rightBottom ${height}`,
        'a narrow pane moved the legend or changed the chart\'s height');
      panel.style.width = '450px';

      leaderboardPane.expanded = true;
      await waitUntil(() => results.leaderboard.root.getBoundingClientRect().width > 0, 'The Leaderboard does not open',
        WAIT_MS);
      const chartWidth = chart.root.getBoundingClientRect().width;
      expect(chartWidth > 300 && Math.abs(chartWidth - results.leaderboard.root.getBoundingClientRect().width) < 3,
        true, `the chart is ${chartWidth} px, the Leaderboard ${results.leaderboard.root.offsetWidth} px`);
      board.mouseOverRowIdx = 1;
      await waitUntil(() => showsOnly(runs[1]), 'an open Leaderboard\'s hover did not reach the chart', WAIT_MS);
      board.mouseOverRowIdx = -1;
      view.panes.refresh();
      expect(view.panes.leaderboardPane?.expanded, true, 'a refill folded the Leaderboard');
      view.panes.render();
      expect(`${results.isAttached} ${view.panes.searchResults === results}`, 'false false', 'the old results live on');
    } finally {
      host.close();
      await closeTrainView(view, [table]);
      grok.shell.closeTable(table);
    }
  }, {timeout: TIMEOUT * 3});

  test('REC curves: the Y axis runs 0-100 with every curve and during a grid hover, by hidden anchor rows; the ' +
    'legend under the plot lists only the models and keeps the plot\'s height', async () => {
    const rows = 300;
    const a = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', valuesOf(rows, (i) => (i % 17) / 4));
    const b = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', valuesOf(rows, (i) => (i % 5) / 2));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', valuesOf(rows, (i) => 3 * (i % 17) / 4 + (i % 13) / 3));
    const table = DG.DataFrame.fromColumns([a, b, y]);
    table.name = `forge-test-rec-${Date.now()}`;
    grok.shell.addTable(table);
    const view = await openTrainView(table);
    const host = DG.View.create();
    try {
      view.targetInput.value = y;
      await chooseAuto(view);
      await searchBest(view, ['Linear Regression', 'XGBoost'], {metric: 'mae'});
      const runs = foundSearchOf(view).models.map((m) => m.run);
      const panel = ui.div([view.panes.render()], 'grok-prop-panel');
      panel.style.width = '450px';
      host.append(panel);
      grok.shell.addView(host);
      await waitUntil(() => view.panes.searchResults?.chart instanceof DG.ScatterPlotViewer,
        'No REC curves in Best model search', WAIT_MS);
      const results = view.panes.searchResults;
      const chart = results?.chart;
      if (results === null || results === undefined || !(chart instanceof DG.ScatterPlotViewer))
        throw new Error('No Best model search');
      expect(results.chartTitle, 'REC curves');
      expect(SearchResults.chartTermOf(foundSearchOf(view)), 'recCurve');
      const frame = chart.dataFrame;
      const within = frame.getCol('Rows within, %');
      const yRange = () => {
        const {y: top, height} = chart.viewport;
        return `${Math.min(top, top + height) <= 0} ${Math.max(top, top + height) >= 100}`;
      };
      expect(`${within.min} ${within.max}`, '0 100', 'the anchors do not span 0-100');
      expect(frame.filter.trueCount, frame.rowCount - 2, 'the anchor rows are not filtered out');
      expect(yRange(), 'true true', 'the REC Y axis is not 0-100');
      const viewport = `${chart.viewport.y} ${chart.viewport.height}`;
      const labels = runs.map((run) => frame.getCol('Model').categories.find((c) =>
        c.startsWith(`${run.engine.name} (MAE `)) ?? `${run.engine.name}: no label`);
      expectArray([...frame.getCol('Model').categories].sort(), [...labels].sort());
      await waitUntil(() => chart.root.querySelectorAll('.d4-legend-value').length > 0, 'No legend', WAIT_MS);
      const legend = Array.from(chart.root.querySelectorAll('.d4-legend-value'), (e) => e.textContent ?? '');
      expect(legend.every((text) => labels.includes(text) || text === 'Mean model'), true, legend.join(' | '));
      expect(chart.props.get('legendPosition'), 'Bottom');
      const layout = () => legendLayout(chart, 300);
      await waitUntil(() => layout() === 'true true', () => `plot 300, legend at the bottom: ${layout()}`, WAIT_MS);
      const fitted = () => {
        const legendElement = chart.root.querySelector<HTMLElement>('.d4-legend');
        const splitter = legendElement?.previousElementSibling;
        return legendElement === null ? NaN : 300 + legendElement.offsetHeight +
          (splitter instanceof HTMLElement ? splitter.offsetHeight : 0);
      };
      panel.style.width = '220px';
      await waitUntil(() => layout() === 'true true' && Math.abs(chart.root.offsetHeight - fitted()) <= 1,
        () => `a narrow pane's legend: ${layout()}, ${chart.root.offsetHeight} px of ${fitted()}`, WAIT_MS);
      panel.style.width = '450px';

      results.leaderboard.dataFrame.mouseOverRowIdx = 0;
      await waitUntil(() => frame.filter.trueCount > 0 && frame.filter.trueCount < frame.rowCount - 2,
        'a Leaderboard hover did not filter the REC curves', WAIT_MS);
      expect(frame.filter.get(frame.rowCount - 1) || frame.filter.get(frame.rowCount - 2), false,
        'a hover shows the anchor rows');
      expect(`${chart.viewport.y} ${chart.viewport.height}`, viewport, 'a hover moved the REC Y axis');
      results.leaderboard.dataFrame.mouseOverRowIdx = -1;
      await waitUntil(() => frame.filter.trueCount === frame.rowCount - 2, 'the hover filter stays', WAIT_MS);
    } finally {
      host.close();
      await closeTrainView(view, [table]);
      grok.shell.closeTable(table);
    }
  }, {timeout: TIMEOUT * 3});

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
