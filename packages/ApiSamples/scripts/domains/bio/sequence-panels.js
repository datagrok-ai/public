// Bio's and Helm's context panels for one sequence (composition, molecular structure, properties)

const df = DG.DataFrame.fromCsv(`helm
"PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0"`);
await grok.data.detectSemanticTypes(df);

// panels need a semantic value made from a table cell: a bare value has no column to read the notation from
const value = DG.SemanticValue.fromTableCell(df.cell(0, 'helm'));
const panels = ui.accordion();
for (const [name, func] of [['Composition', 'Bio:compositionAnalysisWidget'],
  ['Molecular structure', 'Bio:toAtomicLevelPanel'], ['Properties', 'Helm:propertiesWidget']]) {
  const widget = await grok.functions.call(func, {sequence: value});
  panels.addPane(name, () => widget.root, true);
}
grok.shell.newView('Sequence panels', [panels.root]);
