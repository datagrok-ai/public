// Splits HELM into monomers (with a ring's connection) and takes a sub-sequence as HELM, through Bio's handler

const df = DG.DataFrame.fromCsv(`helm
"PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0"
"PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0"`);
await grok.data.detectSemanticTypes(df);
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const sh = seqHelper.getSeqHandler(df.col('helm'));

// one position per monomer; symbols come without the square brackets
const linear = sh.getSplitted(0);
const symbols = Array.from({length: linear.length}, (_, i) => linear.getOriginal(i));
// graphInfo.connections: 0-based monomer indices and R-group numbers
const [bridge] = sh.getSplitted(1).graphInfo.connections;
if (symbols[0] !== 'meA' || symbols.length !== 11 || bridge.monomerIndex1 !== 0 || bridge.monomerIndex2 !== 9)
  throw new Error('unexpected split');
grok.shell.info(`${symbols.join(' ')}; ring: ${bridge.monomerIndex1 + 1}:R${bridge.rGroup1}-${bridge.monomerIndex2 + 1}:R${bridge.rGroup2}`);

// positions 1-5 of every row, joined back to HELM by Bio (a connection stays when both its ends do: not the ring here)
const first5 = sh.getRegion(0, 4, 'first 5');
if (first5.get(0) !== 'PEPTIDE1{[meA].G.L.F.D}$$$$')
  throw new Error(`unexpected region ${first5.get(0)}`);
df.columns.add(first5);
grok.shell.addTableView(df);
