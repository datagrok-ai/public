// The monomer library with its polymer types, monomer symbols and one monomer's record (it carries no mass)

const libHelper = await grok.functions.call('Bio:getMonomerLibHelper');
await libHelper.awaitLoaded();
const lib = libHelper.getMonomerLib();
grok.shell.info(`Monomers by polymer type: ${JSON.stringify(lib.getSummaryObj())}`);

const alanine = lib.getMonomer('PEPTIDE', 'A');
if (!alanine?.smiles || lib.getMonomer('PEPTIDE', 'no-such-monomer')) // an unknown symbol gives no monomer
  throw new Error('unexpected library lookup');
grok.shell.info(`A: ${alanine.name}, ${alanine.smiles}, caps ${alanine.rgroups.map((r) => `${r.label}-${r.capGroupName}`)}`);

// symbol, name and SMILES (with attachment points) of the first peptide monomers
const symbols = lib.getMonomerSymbolsByType('PEPTIDE').slice(0, 20);
const monomers = DG.DataFrame.fromObjects(symbols.map((s) => {
  const m = lib.getMonomer('PEPTIDE', s);
  return {symbol: m.symbol, name: m.name, monomerType: m.monomerType, naturalAnalog: m.naturalAnalog, smiles: m.smiles};
}));
grok.shell.addTableView(monomers);
