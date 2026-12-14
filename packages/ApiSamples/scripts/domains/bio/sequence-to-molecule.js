// One HELM to a molecule with Bio (needs Chem), drawn on your own canvas with Chem

const helm = 'PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0'; // a disulfide-bridged ring
const t0 = performance.now();
const molfile = await grok.functions.call('Bio:toAtomicLevelSingleSeq', {sequence: helm}); // FASTA works too
if (!molfile.includes('V3000'))
  throw new Error('no molfile');
grok.shell.info(`Converted in ${(performance.now() - t0).toFixed(0)} ms (the first call also starts Chem's engine)`);

// w and h are CSS pixels; Chem sizes the canvas for the screen's pixel ratio
const canvas = ui.canvas();
await grok.functions.call('Chem:canvasMol', {x: 0, y: 0, w: 500, h: 400, canvas: canvas,
  molString: molfile, scaffoldMolString: '', options: {}, renderingOptions: {}});
grok.shell.newView('HELM to molecule', [canvas]);
