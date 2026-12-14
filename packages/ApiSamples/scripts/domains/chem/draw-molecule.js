// Gets a molecule picture as an element: Chem:drawMolecule (awaited) and grok.chem.drawMolecule (filled when ready)

const caffeine = await grok.functions.call('Chem:drawMolecule', {molStr: 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C', w: 250, h: 180});
const ibuprofen = grok.chem.drawMolecule('CC(C)Cc1ccc(cc1)C(C)C(=O)O', 250, 180);
grok.shell.newView('drawMolecule', [ui.divH([caffeine, ibuprofen])]);
