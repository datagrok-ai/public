// Draws one Curves JSON value on your own canvas, outside any grid

const curve = {
  chartOptions: {logX: true, title: 'Compound C1', xAxisName: 'Dose, uM', yAxisName: 'Response, %'},
  // off a grid no column defaults apply: keep chartOptions (at least {}) and name the markers,
  // or the renderer throws, or draws only the line
  series: [{fitFunction: 'sigmoid', droplines: ['IC50'], showPoints: 'points', markerType: 'circle',
    points: [0.03, 0.1, 0.3, 1, 3, 10, 30, 100].map((x) => ({x, y: 100 / (1 + (x / 0.5) ** 1.5)}))}],
};

// Get the renderer from Curves' function (it loads the package) and keep it for later draws.
// Not DG.GridCellRenderer.byName('fit'): null until a grid shows a curve column, and then a grid-bound proxy
// that throws on a cell outside a grid.
const renderer = await grok.functions.call('Curves:_FitChartCellRenderer');

const w = 360, h = 260, dpr = window.devicePixelRatio;
const canvas = ui.canvas(w * dpr, h * dpr);
canvas.style.width = `${w}px`;
canvas.style.height = `${h}px`;
const g = canvas.getContext('2d');
g.scale(dpr, dpr); // sharp on high-DPI screens; the renderer works in CSS pixels
renderer.render(g, 0, 0, w, h, DG.GridCell.fromValue(JSON.stringify(curve)), null);

grok.shell.newView('Curve on a canvas', [canvas]);
