// One curve outside a grid as a DG.GridCellWidget: drawn by the Curves renderer, with its mouse interactions.
// The renderer is registered first so a cell of type 'fit' finds it; the widget is killed when its host goes.
const fit = await grok.functions.call('Curves:_FitChartCellRenderer');
DG.GridCellRenderer.register(fit);

const curve = {chartOptions: {xAxisName: 'Dose, uM', yAxisName: 'Response, %', logX: true},
  series: [{name: 'Run 1', fitFunction: 'sigmoid', showPoints: 'points', markerType: 'circle', droplines: ['IC50'],
    points: [0.01, 0.1, 1, 10, 100].map((x, i) => ({x, y: [98, 91, 52, 9, 2][i]}))}]};
const cell = DG.GridCell.fromValue(JSON.stringify(curve));
cell.cellType = 'fit';
const widget = DG.GridCellWidget.fromGridCell(cell, {width: 420, height: 280});
if (widget.gridCell.renderer?.name !== 'fit')
  throw new Error('the Curves renderer was not found');

const view = grok.shell.newView('Curve widget', [widget.root]);
// detach() releases the platform widget and its resize observer; removing its root does not
DG.Widget.registerCleanup(view.root, () => 'detach' in widget ? widget.detach() : window.grok_Widget_Kill?.(widget.root));
