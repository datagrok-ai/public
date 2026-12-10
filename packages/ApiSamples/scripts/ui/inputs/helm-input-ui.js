// HELM inputs. A call to a Helm function loads the Helm package, which also adds ui.input.helmAsync;
// the value is set with setStringValue (the 'value' option leaves the input empty)
const helmValue = 'PEPTIDE1{[D-Pyr].Y.C.A.T.P.F.G.T.S.R.T}$PEPTIDE1,PEPTIDE1,3:R3-12:R2$$$V2.0';
const view = grok.shell.newView('demo: inputs');

const fromFunction = await grok.functions.call('Helm:helmInput', {name: 'Macromolecule', options: {}});
fromFunction.setStringValue(helmValue);

const fromUi = await ui.input.helmAsync('Macromolecule');
fromUi.setStringValue(helmValue);

view.append(ui.inputs([fromFunction, fromUi]));
