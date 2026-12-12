// Which chemical engine Chem uses (Crux or RDKit): Chem:chemicalEngine, and the setting in Chem's package settings

const engine = await grok.functions.call('Chem:chemicalEngine');
const chem = DG.Func.find({package: 'Chem', name: 'chemicalEngine'})[0].package;
const setting = chem.settings['ChemicalEngine'];
if (engine !== 'Crux' && engine !== 'RDKit')
  throw new Error(`Unexpected engine ${engine}`);
grok.shell.info(`Engine in effect: ${engine}; Chem setting "Chemical Engine": ${setting}`);
