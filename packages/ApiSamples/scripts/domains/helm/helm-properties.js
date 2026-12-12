// Formula and molecular weight of a HELM from the HELM editor, from Bio + Chem, and in Helm's Properties panel

const helm = 'PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0';

// the editor computes them from the monomer library, synchronously and without Chem
const helmHelper = await grok.functions.call('Helm:getHelmHelper');
const editor = helmHelper.createHelmWebEditor(ui.div(), {viewonly: true}).editor;
editor.setHelm(helm);
const [formula, mw] = [editor.getFormula(), editor.getMolWeight()];

// Bio builds the molecule, Chem weighs it
const molfile = await grok.functions.call('Bio:toAtomicLevelSingleSeq', {sequence: helm});
const props = await grok.functions.call('Chem:getProperties',
  {molecules: DG.Column.fromStrings('molecule', [molfile]), selected: ['MW']});
const chemMw = props.col('MW').get(0);
if (Math.abs(mw - chemMw) > 0.1)
  throw new Error(`the weights differ: ${mw} and ${chemMw}`);
grok.shell.info(`${formula}: MW ${mw.toFixed(3)} (editor), ${chemMw.toFixed(3)} (Bio + Chem)`);

// the Properties panel takes a semantic value made from a table cell
const df = DG.DataFrame.fromCsv(`helm\n"${helm}"`);
await grok.data.detectSemanticTypes(df);
const panel = await grok.functions.call('Helm:propertiesWidget', {sequence: DG.SemanticValue.fromTableCell(df.cell(0, 'helm'))});
grok.shell.newView('HELM properties', [panel.root]);
