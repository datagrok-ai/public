// Reads fitted IC50 and R squared of each curve into new columns with Curves' addCurveStatistic

const doses = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100];
const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('compound', ['C1', 'C2', 'C3'])]);
const curves = df.columns.addNewString('curve').init((i) => JSON.stringify({chartOptions: {logX: true},
  series: [{fitFunction: 'sigmoid', points: doses.map((x) => ({x, y: 100 / (1 + (x / [0.5, 3, 20][i]) ** 1.5)}))}]}));
curves.semType = 'fit';

// statistic: rSquared, auc, interceptX (the IC50), interceptY, slope, top or bottom; the column is added to the table
const ic50 = await grok.functions.call('Curves:addCurveStatistic',
  {table: df, curvesCol: curves, statistic: 'interceptX', seriesNumber: 0});
await grok.functions.call('Curves:addCurveStatistic', {table: df, curvesCol: curves, statistic: 'rSquared', seriesNumber: 0});

if (Math.abs(ic50.get(0) - 0.5) > 0.05)
  throw new Error(`Unexpected IC50 ${ic50.get(0)}`);
grok.shell.addTableView(df);
