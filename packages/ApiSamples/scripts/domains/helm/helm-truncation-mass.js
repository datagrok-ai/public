// Mass of a HELM and of the HELM with its last k monomers removed, k = 0 .. n-1

const helm = 'PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0';
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
// a one-row HELM column gives a sequence handler for this one value
const col = DG.Column.fromStrings('helm', [helm]);
col.semType = DG.SEMTYPE.MACROMOLECULE;
col.meta.units = 'helm';
const sh = seqHelper.getSeqHandler(col);
const n = sh.getSplitted(0).length;
// the library joins each region back to HELM: never cut HELM strings by hand
const shortened = Array.from({length: n}, (_, k) => sh.getRegion(0, n - 1 - k, 'region').get(0));

// masses from the HELM editor: synchronous, no Chem needed
const editor = (await grok.functions.call('Helm:getHelmHelper')).createHelmWebEditor(ui.div(), {viewonly: true}).editor;
const masses = shortened.map((h) => { editor.setHelm(h); return editor.getMolWeight(); });
// each step loses one residue (its amino acid minus water): W 186.2, V 99.1, K 128.2, ...
for (let k = 1; k < n; k++) {
  if (!(masses[k - 1] - masses[k] > 50 && masses[k - 1] - masses[k] < 200))
    throw new Error(`unexpected mass step at k = ${k}`);
}

const df = DG.DataFrame.fromColumns([DG.Column.fromList('int', 'removed', [...shortened.keys()]),
  DG.Column.fromStrings('helm', shortened), DG.Column.fromList('double', 'mass', masses)]);
await grok.data.detectSemanticTypes(df);
// the same masses through Bio's molecules and Chem: one call for all of them
const mols = await grok.functions.call('Bio:getMolFromHelm', {df: df, helmCol: df.col('helm')});
const chemMw = (await grok.functions.call('Chem:getProperties', {molecules: mols, selected: ['MW']})).col('MW');
if (masses.some((m, k) => Math.abs(m - chemMw.get(k)) > 0.1))
  throw new Error('the editor and Chem disagree');
const view = grok.shell.addTableView(df);
view.addViewer(DG.VIEWER.LINE_CHART, {xColumnName: 'removed', yColumnNames: ['mass']});
