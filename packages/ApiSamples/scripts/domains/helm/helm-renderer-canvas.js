// Draws HELM values on your own canvas with Helm's grid renderer (the same picture the grid shows)

const renderer = await grok.functions.call('Helm:helmCellRenderer');
// the renderer keeps its state on the column of the cell it draws: hold the value in a one-row table
const holder = DG.DataFrame.fromColumns([DG.Column.fromStrings('helm', [''])]);
holder.col('helm').semType = DG.SEMTYPE.MACROMOLECULE;
holder.col('helm').meta.units = 'helm';
const cell = DG.Grid.create(holder).cell('helm', 0);

// a canvas sized for the screen's pixel ratio (this renderer scales by it itself, so the context scale is ignored)
const [w, h, dpr] = [500, 200, window.devicePixelRatio];
const canvas = ui.canvas(w * dpr, h * dpr);
canvas.style.width = `${w}px`;
canvas.style.height = `${h}px`;
const g = canvas.getContext('2d');
g.scale(dpr, dpr);
const draw = (helm) => {
  holder.set('helm', 0, helm);
  g.clearRect(0, 0, w, h);
  renderer.render(g, 0, 0, w, h, cell, cell.style);
};

// the first draw for a column starts the renderer's init (monomer library, Helm) and paints nothing
const libHelper = await grok.functions.call('Bio:getMonomerLibHelper');
await libHelper.awaitLoaded();
draw('PEPTIDE1{A}$$$$V2.0');
await new Promise((resolve) => setTimeout(resolve, 50));
const t0 = performance.now();
draw('PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0'); // from now on every draw is immediate
const ms = performance.now() - t0;
if (!g.getImageData(0, 0, canvas.width, canvas.height).data.some((v) => v > 0))
  throw new Error('nothing was drawn');
grok.shell.newView(`HELM, drawn in ${ms.toFixed(1)} ms`, [canvas]);
