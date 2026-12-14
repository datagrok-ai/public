// Draws a molecule on your own canvas with Chem:canvasMol, by the engine Chem uses, with a scaffold highlighted

const canvas = ui.canvas(300, 200);
await grok.functions.call('Chem:canvasMol', {
  x: 0, y: 0, w: 300, h: 200, canvas,
  molString: 'CC(=O)Oc1ccccc1C(=O)O', scaffoldMolString: 'c1ccccc1',
  options: {normalizeDepiction: true, straightenDepiction: true}});
grok.shell.newView('canvasMol', [canvas]);
