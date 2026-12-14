// HELM to molfile synchronously, with the atoms of each monomer (to highlight or cut a monomer in the molecule)

const helm = 'PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0';
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const libHelper = await grok.functions.call('Bio:getMonomerLibHelper');
await libHelper.awaitLoaded();
// the converter readies Chem's assembler once; its conversions are then synchronous
const converter = await seqHelper.getHelmToMolfileConverter(libHelper.getMonomerLib());

const t0 = performance.now();
const {molfile, monomers} = seqHelper.helmToAtomicLevelSingle(helm, converter);
const ms = performance.now() - t0;
if (!molfile.includes('V3000') || monomers.size !== 11)
  throw new Error(`unexpected conversion: ${monomers.size} monomers`);
// monomers: Map from the 0-based position to {symbol, biotype, atoms, bonds} (0-based atom and bond indices)
const rows = [...monomers.entries()].map(([pos, m]) => ({position: pos + 1, symbol: m.symbol, atoms: m.atoms.length}));
grok.shell.addTableView(DG.DataFrame.fromObjects(rows)).name = `${ms.toFixed(1)} ms per HELM`;
