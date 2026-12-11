// A HELM value outside the grid, drawn by Helm's renderer through a cell of the table's own grid
// (the renderer keeps its state on the column, so the cell must come from a grid showing that column)
const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('helm', [
  'PEPTIDE1{[D-Pyr].Y.C.A.T.P.F.G.T.S.R.T}$PEPTIDE1,PEPTIDE1,3:R3-12:R2$$$V2.0', // a ring: HELM holds commas
  'PEPTIDE1{A.C.D.E.F.G.H.I.K.L.M.N}$$$$V2.0',
])]);
await grok.data.detectSemanticTypes(df);
const tv = grok.shell.addTableView(df);
await new Promise((r) => setTimeout(r, 1500)); // the grid draws once, which loads Helm's renderer

const widget = DG.GridCellWidget.fromGridCell(tv.grid.cell('helm', 0), {width: 480, height: 180});
if (widget.gridCell.renderer?.name !== 'helm')
  throw new Error('Helm\'s renderer was not found');
const node = tv.dockManager.dock(widget.root, 'right', null, 'HELM widget', 0.4);
// the widget follows another row by getting that row's cell; detach it when you drop it
DG.Widget.registerCleanup(tv.root, () => 'detach' in widget ? widget.detach() : window.grok_Widget_Kill?.(widget.root));
