// Structural alerts (PAINS, BMS, Glaxo, ...) for a column: Chem:getStructuralAlerts, one bool column per alert set

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
O=C1C=CC(=O)C=C1
Nc1ccc(N=Nc2ccccc2)cc1`);
// alerts: names of the sets, as the output columns are named; an empty list computes all
const alerts = await grok.functions.call('Chem:getStructuralAlerts', {molecules: df.col('smiles'), alerts: ['PAINS', 'BMS']});
if (alerts.columns.length !== 2)
  throw new Error('Expected 2 alert columns');
for (const col of alerts.columns.toList())
  df.columns.add(col);
grok.shell.addTableView(df);
