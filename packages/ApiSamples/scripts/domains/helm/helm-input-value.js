// A HELM input, set with setStringValue (the 'value' option leaves it empty) and read back

const helm = 'PEPTIDE1{[D-Pyr].Y.C.A.T.P.F.G.T.S.R.T}$PEPTIDE1,PEPTIDE1,3:R3-12:R2$$$V2.0';
const helmHelper = await grok.functions.call('Helm:getHelmHelper');
const input = helmHelper.createHelmInput('Peptide');
input.setStringValue(helm);
if (input.stringValue !== helm)
  throw new Error('the value was not set');
input.onChanged.subscribe(() => grok.shell.info(input.stringValue)); // not fired by setStringValue
grok.shell.newView('HELM input', [ui.inputs([input])]);
