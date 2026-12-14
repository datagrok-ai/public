// Stores dose-response curves as Curves JSON in a string column and shows them in a grid

const doses = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100];
const curve = (ic50) => JSON.stringify({
  chartOptions: {logX: true, xAxisName: 'Dose, uM', yAxisName: 'Response, %'},
  series: [{name: 'Run 1', fitFunction: 'sigmoid', droplines: ['IC50'],
    points: doses.map((x) => ({x, y: 100 / (1 + (x / ic50) ** 1.5)}))}],
});

const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('compound', ['C1', 'C2', 'C3'])]);
const curves = df.columns.addNewString('curve').init((i) => curve([0.5, 3, 20][i]));
curves.semType = 'fit'; // curve data: Curves' panels and functions accept the column
curves.meta.cellRenderer = 'fit'; // the grid draws it with the Curves renderer right away

const tv = grok.shell.addTableView(df);
tv.grid.props.rowHeight = 160;
tv.grid.col('curve').width = 240;
if (tv.grid.col('curve').cellType !== 'fit')
  throw new Error('The curve column is not drawn by the Curves renderer');
