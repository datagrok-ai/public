// Runs a one-reactant reaction SMARTS on each molecule with Chem:applyReaction (the products column joins the table)

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)O
OC(=O)c1ccccc1
OC(=O)CCc1ccccc1`);
const products = await grok.functions.call('Chem:applyReaction', {
  table: df, molecules: df.col('smiles'), reaction: '[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O:3]C',
  removeSaltsAndWater: true});
if (products.get(0) !== 'COC(C)=O')
  throw new Error(`Unexpected product ${products.get(0)}`);
grok.shell.addTableView(df);
