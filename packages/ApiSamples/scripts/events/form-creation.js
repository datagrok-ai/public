// Assigning `columns` of the event arguments changes the fields of the default form being built.
const df = await grok.data.getDemoTable('chem/smiles.csv');
await grok.data.detectSemanticTypes(df);
const view = grok.shell.addTableView(df);

// The event fires for every default form, tile viewer and row tooltip, so only this table's forms are narrowed.
const formSub = grok.events.onFormCreating.subscribe((args) => {
  if (args.columns.some((col) => col.dataFrame?.dart === df.dart))
    args.columns = args.columns.filter((col) => col.semType === DG.SEMTYPE.MOLECULE);
});
const closeSub = grok.events.onViewRemoved.subscribe((v) => {
  if (v.dart !== view.dart)
    return;
  formSub.unsubscribe();
  closeSub.unsubscribe();
});

view.addViewer(DG.VIEWER.FORM);
