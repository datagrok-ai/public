// Canonical SMILES, InChI and InChIKey: Chem:canonicalize, Chem:getInchis, Chem:getInchiKeys, back with Chem:InchiToMol

const df = DG.DataFrame.fromCsv(`smiles
OC(=O)c1ccccc1OC(C)=O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C`);
const inchis = await grok.functions.call('Chem:getInchis', {molecules: df.col('smiles')});
const keys = await grok.functions.call('Chem:getInchiKeys', {molecules: df.col('smiles')});
df.columns.add(inchis);
df.columns.add(keys);

const canonical = await grok.functions.call('Chem:canonicalize', {molecule: df.get('smiles', 0)});
const fromInchi = await grok.functions.call('Chem:InchiToMol', {id: inchis.get(0)});
if (canonical !== fromInchi || keys.get(0) !== 'BSYNRYMUTXBXSQ-UHFFFAOYSA-N')
  throw new Error(`Round trip failed: ${canonical} vs ${fromInchi}`);
grok.shell.addTableView(df);
