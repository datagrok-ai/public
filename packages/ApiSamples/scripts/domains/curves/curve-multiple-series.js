// Puts several series in one curve cell; seriesOptions holds what they share, each series can override it

const doses = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100];
const run = (name, ic50, color) => ({name, pointColor: color, fitLineColor: color,
  points: doses.map((x) => ({x, y: 100 / (1 + (x / ic50) ** 1.5)}))});

const value = JSON.stringify({
  chartOptions: {logX: true, xAxisName: 'Dose, uM', yAxisName: 'Response, %', showStatistics: ['auc']},
  seriesOptions: {fitFunction: 'sigmoid', showPoints: 'points'},
  series: [run('Run 1', 0.5, '#1f77b4'), run('Run 2', 2, '#ff7f0e'), run('Run 3', 8, '#2ca02c')],
});

const col = DG.Column.fromStrings('runs', [value]);
col.semType = 'fit';
col.meta.cellRenderer = 'fit';
const tv = grok.shell.addTableView(DG.DataFrame.fromColumns([col]));
tv.grid.props.rowHeight = 300;
tv.grid.col('runs').width = 400;
