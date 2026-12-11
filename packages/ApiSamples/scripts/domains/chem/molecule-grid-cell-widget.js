// A computed molecule outside a grid, drawn by Chem's renderer in a DG.GridCellWidget. Chem's renderer keeps state
// on the column, so the value goes into a column of the plugin's own table (with the source column's tags, so the
// user's rendering settings apply) and the cell comes from a grid made over that table (it is never shown)
const source = DG.Column.fromStrings('smiles', ['CC(=O)Oc1ccccc1C(=O)O']);
source.semType = DG.SEMTYPE.MOLECULE;
source.meta.units = 'smiles';

const molfile = grok.chem.convert('CC(=O)Oc1ccccc1C(=O)O', 'smiles', 'molblock'); // "computed": not in any table
const holder = DG.Column.fromStrings('molecule', [molfile]);
for (const [k, v] of source.tags)
  holder.setTag(k, v);
holder.semType = DG.SEMTYPE.MOLECULE;
holder.meta.units = 'molblock';
// renderers load when a grid first paints such a column; this grid never paints, so register Chem's once
DG.GridCellRenderer.register(await grok.functions.call('Chem:chemCellRenderer'));
const grid = DG.Grid.create(DG.DataFrame.fromColumns([holder]));

const widget = DG.GridCellWidget.fromGridCell(grid.cell('molecule', 0), {width: 300, height: 200});
if (widget.gridCell.renderer?.name !== 'Molecule')
  throw new Error(`expected Chem's renderer, got ${widget.gridCell.renderer?.name}`);
const view = grok.shell.newView('Molecule widget', [widget.root]);
// release the widget and the grid when the view goes: removing their elements does not
DG.Widget.registerCleanup(view.root, () => {
  if ('detach' in widget)
    widget.detach();
  else
    window.grok_Widget_Kill?.(widget.root); // a platform before GridCellWidget.detach
  grid.detach();
});
