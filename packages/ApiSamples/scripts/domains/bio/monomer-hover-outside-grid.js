// Hovering a monomer lights its atoms in the molecule, outside the table view (a card, a panel)
//
// Bio links a sequence column to its molecule column within one grid: hovering a monomer in the grid highlights
// that monomer's atoms in the same row's molecule. To get this outside the table view, give the value a one-row
// table of its own, linked by Bio's "To Atomic Level", and show the sequence in a small grid over it. The molecule
// column stays hidden in that grid, and a GridCellWidget draws its cell. A GridCellWidget is a picture: it passes
// no mouse moves to Helm's renderer, so the sequence must be drawn by the grid.
//
// A plugin reads and clears the page's hovered monomer with getMonomerHover and setMonomerHover from
// @datagrok-libraries/chem-meta; in a script they are window.$monomerHover.

const helm = 'PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$'; // meA is a non-natural monomer
const width = 420;

const seq = DG.Column.fromStrings('helm', [helm]); // any Macromolecule notation works (FASTA, separator, BILN, ...)
seq.semType = DG.SEMTYPE.MACROMOLECULE;
seq.meta.units = 'helm';
const df = DG.DataFrame.fromColumns([seq]);
df.id = 'monomer-hover-sample'; // the link tells hovered tables apart by id, and a table made in code has none

// adds the molecule column and the link (Chem and Bio do the work); nonlinear: false draws rings as Bio's molfile
const before = new Set(df.columns.names());
await grok.functions.call('Bio:toAtomicLevelColumn',
  {table: df, seqCol: seq, sequence: seq, nonlinear: false, highlight: true});
const mol = df.columns.toList().find((c) => !before.has(c.name) && c.semType === DG.SEMTYPE.MOLECULE);
if (!mol?.get(0))
  throw new Error('Bio built no structure');
mol.setTag('.sequence-src-highlight-monomers', 'false'); // plain at rest; only the hovered monomer is lit

// the sequence, drawn by Helm's renderer in a grid without chrome; the molecule column hidden in it
const grid = DG.Grid.create(df);
Object.assign(grid.props, {showColumnLabels: false, showRowHeader: false, showRowGridlines: false,
  showColumnGridlines: false, showCurrentRowIndicator: false, showMouseOverRowIndicator: false,
  showCurrentCellOutline: false, allowEdit: false, allowRowSelection: false, allowColResizing: false,
  allowContentPanning: false, extendLastColumn: false, rowHeight: 60});
grid.col(mol.name).visible = false;
// the grid resets the width on its first paint, and keeps its row height when the box shrinks: pin both
const pin = grid.onBeforeDrawContent.subscribe(() => {
  if (grid.col('helm').width !== width || grid.props.rowHeight !== 60) {
    grid.col('helm').width = width;
    grid.props.rowHeight = 60;
    grid.invalidate();
  }
});
grid.root.style.width = `${width}px`;
grid.root.style.height = '60px';

// the molecule: Chem's renderer drawing the grid's hidden molecule cell
const widget = DG.GridCellWidget.fromGridCell(grid.cell(mol.name, 0), {width, height: 260});

// Bio redraws the grid's own (hidden) molecule cell when the hovered monomer changes and when its atoms are ready,
// not the widget: follow that redraw, and redraw the widget only on a change (the widget's drawing fires it too)
let shown = 'none';
const sync = () => {
  const hover = window.$monomerHover;
  const ours = hover?.dataFrameId === df.id && hover.seqPosition >= 0;
  const now = ours ? `${hover.seqPosition}:${hover.getSubstruct() === undefined ? 'pending' : 'ready'}` : 'none';
  if (now !== shown) {
    shown = now;
    widget.render();
  }
};
const rendered = grid.onCellRendered.subscribe((args) => {
  if (args.cell.gridColumn.name === mol.name)
    sync();
});
const leave = () => { // the mouse leaving between two monomers: the hover ends here
  if (window.$monomerHover?.dataFrameId === df.id)
    window.$monomerHover = null;
  sync();
};
grid.root.addEventListener('pointerleave', leave);

const dialog = ui.dialog('Hover a monomer').add(ui.divV([grid.root, widget.root])).show();

// release everything with the dialog: subscriptions, the platform widgets (removing their elements does not), and
// the table's columns, which end what Helm's and Bio's renderers keep for them
dialog.onClose.subscribe(() => {
  pin.unsubscribe();
  rendered.unsubscribe();
  grid.root.removeEventListener('pointerleave', leave);
  if (window.$monomerHover?.dataFrameId === df.id)
    window.$monomerHover = null;
  if ('detach' in widget)
    widget.detach();
  else
    window.grok_Widget_Kill?.(widget.root); // a platform before GridCellWidget.detach
  window.grok_Widget_Kill?.(grid.root);
  for (const name of df.columns.names())
    df.columns.remove(name);
});
