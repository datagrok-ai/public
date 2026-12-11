// Chem's engine module from synchronous code (a cell renderer, a sort function): Chem:getChemModuleSync

// load Chem once, for example in your package's init; the sync module is RDKit's until Crux has loaded
await grok.functions.call('Chem:getChemModule');
const getChemModuleSync = DG.Func.find({package: 'Chem', name: 'getChemModuleSync'})[0];

function ringCount(smiles) {
  // ask each time, do not keep the module: it changes with Chem's settings
  const engine = getChemModuleSync.prepare().callSync().getOutputParamValue();
  const mol = engine.get_mol(smiles);
  if (mol === null)
    return null;
  try {
    return JSON.parse(mol.get_descriptors()).NumRings;
  } finally {
    mol.delete();
  }
}

const rings = ringCount('c1ccc2ccccc2c1');
if (rings !== 2)
  throw new Error(`Naphthalene has 2 rings, got ${rings}`);
grok.shell.info(`Naphthalene: ${rings} rings`);
