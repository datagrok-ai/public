// Draws one FASTA sequence on your own canvas with Bio's sequence renderer (the picture the grid shows)

const df = DG.DataFrame.fromCsv(`seq
MKTAYIAKQRQISFVKSHFSRQ
GLFDIVKKVVGALGSL`);
await grok.data.detectSemanticTypes(df);

// the renderer keeps its state on the column of the cell it draws: take the cell from a grid over the table
const renderer = await grok.functions.call('Bio:fastaSequenceCellRenderer');
const grid = DG.Grid.create(df);
const cell = grid.cell('seq', grid.tableRowToGrid(0));

// a canvas sized for the screen's pixel ratio; this renderer draws in CSS pixels, so scale the context
const [w, h, dpr] = [400, 30, window.devicePixelRatio];
const canvas = ui.canvas(w * dpr, h * dpr);
canvas.style.width = `${w}px`;
canvas.style.height = `${h}px`;
const g = canvas.getContext('2d');
g.scale(dpr, dpr);

// the first draw for a column starts the renderer's init (it loads the monomer library) and paints nothing
const libHelper = await grok.functions.call('Bio:getMonomerLibHelper');
await libHelper.awaitLoaded();
renderer.render(g, 0, 0, w, h, cell, cell.style);
await new Promise((resolve) => setTimeout(resolve, 50));
renderer.render(g, 0, 0, w, h, cell, cell.style); // from now on every draw of this column is immediate
if (!g.getImageData(0, 0, canvas.width, canvas.height).data.some((v) => v > 0))
  throw new Error('nothing was drawn');
grok.shell.newView('Sequence', [canvas]);
