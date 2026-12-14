// Converts one molecule between notations: grok.chem.convert (sync) and Chem:convertMolNotation (async)

// a sync call throws until Chem is loaded: await one Chem call first (in your package, in its init)
await grok.functions.call('Chem:getChemModule');
const molblock = grok.chem.convert('CC(=O)Oc1ccccc1C(=O)O', DG.chem.Notation.Smiles, DG.chem.Notation.MolBlock);
// sourceNotation 'unknown' lets Chem recognize the input
const smarts = await grok.functions.call('Chem:convertMolNotation', {
  molecule: molblock, sourceNotation: DG.chem.Notation.Unknown, targetNotation: DG.chem.Notation.Smarts});
if (!molblock.includes('M  END') || !smarts.startsWith('['))
  throw new Error('Conversion failed');
grok.shell.info(smarts);
