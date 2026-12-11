// Draws one HELM value outside the grid with Helm's web editor in view-only mode (the simplest route)

const helmHelper = await grok.functions.call('Helm:getHelmHelper');
const host = ui.div([], {style: {width: '500px', height: '200px'}});
const view = helmHelper.createHelmWebEditor(host, {viewonly: true, width: 500, height: 200});

// setHelm draws synchronously; call it again for the next value, for example when the current row changes
view.editor.setHelm('PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0');
const t0 = performance.now();
view.editor.setHelm('PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0');
const ms = performance.now() - t0;
if (host.querySelectorAll('svg *').length < 20)
  throw new Error('nothing was drawn');
grok.shell.newView(`HELM, drawn in ${ms.toFixed(1)} ms`, [host]);
