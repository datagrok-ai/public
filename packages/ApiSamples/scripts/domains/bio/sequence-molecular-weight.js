// Molecular weight and formula of HELM sequences (Bio makes the molecules, Chem computes the properties)

const helms = [
  'PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0',
  'PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0',
];
const molfiles = [];
for (const helm of helms)
  molfiles.push(await grok.functions.call('Bio:toAtomicLevelSingleSeq', {sequence: helm}));

// one call for all molecules: a table with a float column 'MW' (average mass)
const props = await grok.functions.call('Chem:getProperties',
  {molecules: DG.Column.fromStrings('molecule', molfiles), selected: ['MW']});
const mw = props.col('MW').toList();
if (Math.abs(mw[0] - 1289.59) > 0.1)
  throw new Error(`unexpected MW ${mw[0]}`);
for (let i = 0; i < helms.length; i++) {
  const formula = await grok.functions.call('Chem:getMolecularFormula', {molecule: molfiles[i]});
  grok.shell.info(`${helms[i]}: ${formula}, MW ${mw[i].toFixed(2)}`);
}
