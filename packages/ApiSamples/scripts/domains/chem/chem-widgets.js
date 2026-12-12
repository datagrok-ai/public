// Chem's info panels for one molecule in your own UI: properties, drug-likeness, toxicity and the 2D structure

// these panels are built synchronously: wait for Chem's engine, or right after startup they come from the fallback
await grok.functions.call('Chem:getChemModule');
const smiles = 'CC(=O)Oc1ccccc1C(=O)O';
const value = DG.SemanticValue.fromValueType(smiles, DG.SEMTYPE.MOLECULE);
const structure = await grok.functions.call('Chem:structure2d', {molecule: smiles});
const properties = await grok.functions.call('Chem:properties', {smiles: value});
const drugLikeness = await grok.functions.call('Chem:drugLikeness', {smiles: value});
const toxicity = await grok.functions.call('Chem:toxicity', {smiles: value});

grok.shell.newView('Chem widgets', [ui.divH([
  ui.divV([ui.h2('Structure'), structure.root, ui.h2('Toxicity'), toxicity.root]),
  ui.divV([ui.h2('Properties'), properties.root]),
  ui.divV([ui.h2('Drug likeness'), drugLikeness.root]),
], {style: {gap: '24px'}})]);
