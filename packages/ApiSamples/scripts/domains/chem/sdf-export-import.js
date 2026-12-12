// Writes a table to SDF text with Chem:toSdf and reads SDF back into a table with Chem:importSdf

const df = DG.DataFrame.fromCsv(`smiles,name
CC(=O)Oc1ccccc1C(=O)O,aspirin
CN1C=NC2=C1C(=O)N(C(=O)N2C)C,caffeine`);
// molBlockFormat: 'molblock' (V2000) or 'v3Kmolblock'; other columns become SDF data fields
const sdf = await grok.functions.call('Chem:toSdf', {table: df, molecules: df.col('smiles'), molBlockFormat: 'molblock'});
const [imported] = await grok.functions.call('Chem:importSdf', {bytes: new TextEncoder().encode(sdf)});
if (imported.rowCount !== 2 || imported.get('name', 1) !== 'caffeine')
  throw new Error('SDF round trip failed');
grok.shell.addTableView(imported);
