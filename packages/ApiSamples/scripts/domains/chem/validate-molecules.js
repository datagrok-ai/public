// Checks molecules before use: Chem:validateMolecules gives the engine's error per row, empty when valid

const df = DG.DataFrame.fromCsv(`smiles
CCO
C1CC
c1ccccc1`);
const errors = await grok.functions.call('Chem:validateMolecules', {molecules: df.col('smiles')});
if (errors.isNone(0) !== true || !errors.get(1).includes('unclosed ring'))
  throw new Error('Unexpected validation result');
df.columns.add(errors);
grok.shell.addTableView(df);
// for one string: grok.chem.checkSmiles(s) (sync) or Chem:validateMolecule
