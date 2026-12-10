// Properties of one molecule: Chem:getChemPropertyFunction, Chem:getMolecularFormula and Chem:getCLogP

const smiles = 'CC(=O)Oc1ccccc1C(=O)O';
const mw = await grok.functions.call('Chem:getChemPropertyFunction', {name: 'MW'});
const formula = await grok.functions.call('Chem:getMolecularFormula', {molecule: smiles});
const logP = await grok.functions.call('Chem:getCLogP', {smiles});
if (formula !== 'C9H8O4')
  throw new Error(`Unexpected formula ${formula}`);
grok.shell.info(`${formula}, MW ${mw(smiles).toFixed(2)}, cLogP ${logP.toFixed(2)}`);
