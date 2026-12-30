// Numbers and small charts of the rows behind bars, labels and markers.
// A slot is a list of `aggregation(column)`: a number, such as avg(age), or a chart: pie, hist, sparkline.

const df = grok.data.demo.demog();
const tv = grok.shell.addTableView(df);

tv.addViewer(DG.VIEWER.BAR_CHART, {
  splitColumnName: 'race',
  orientation: 'horizontal',
  categoryLabelSummary: ['hist(age)'],
  afterBarSummary: ['pie(sex)', 'avg(weight)'],
});

tv.addViewer(DG.VIEWER.LINE_CHART, {
  xColumnName: 'race',
  yColumnNames: ['height', 'weight'],
  xLabelSummary: ['hist(age)'],
  markerSummary: ['pie(disease)'],
});

tv.addViewer(DG.VIEWER.BOX_PLOT, {
  categoryColumnNames: ['race'],
  valueColumnName: 'height',
  xLabelSummary: ['pie(sex)', 'hist(age)'],
});
