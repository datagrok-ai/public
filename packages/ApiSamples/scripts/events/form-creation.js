// The default Form viewer shows 20 columns ranked by relevance.
// The list of columns can be modified to match other heuristics: here, only molecule columns of this table are shown.

const df = await grok.data.getDemoTable('chem/smiles.csv');
const view = grok.shell.addTableView(df);

const formSub = grok.events.onFormCreating.subscribe((data) => {
  if (data.columns.some((col) => col.dataFrame?.dart === df.dart))
    data.columns = data.columns.filter((col) => col.semType === DG.SEMTYPE.MOLECULE);
});

const viewSub = grok.events.onViewRemoved.subscribe((v) => {
  if (v.dart !== view.dart)
    return;
  formSub.unsubscribe();
  viewSub.unsubscribe();
});

view.addViewer(DG.VIEWER.FORM);
