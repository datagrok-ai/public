// Draws each row's points joined by a line, with no fitted curve (a mass-loss profile, not a dose-response)

const masses = [[1203.4, 1074.3, 945.2, 816.1, 702.9], [988.1, 830.9, 717.8, 588.7]];
const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('peptide', ['P1', 'P2'])]);
const profile = df.columns.addNewString('mass loss').init((i) => JSON.stringify({
  // connectDots + showFitLine: false turns fitting off; the points are drawn and joined in x order
  series: [{connectDots: true, showFitLine: false, points: masses[i].map((y, x) => ({x, y}))}],
}));
profile.semType = 'fit';
profile.meta.cellRenderer = 'fit';
// options shared by every cell go in the column's '.%fit' tag; a cell's own JSON overrides them
profile.setTag('.%fit', JSON.stringify({chartOptions: {xAxisName: 'Monomers removed', yAxisName: 'Mass, Da'}}));

const tv = grok.shell.addTableView(df);
tv.grid.props.rowHeight = 180;
tv.grid.col('mass loss').width = 300;
