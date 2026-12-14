// Mixtures: a column of Mixfile JSON is detected as ChemicalMixture and drawn by Chem; Chem:mixtureWidget shows one

const mixfile = (name, contents) => JSON.stringify({mixfileVersion: 0.01, name, contents});
const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('mixture', [
  mixfile('Vodka', [{name: 'ethanol', smiles: 'CCO', quantity: 40, units: '%'}, {name: 'water', smiles: 'O', quantity: 60, units: '%'}]),
  mixfile('Vinegar', [{name: 'acetic acid', smiles: 'CC(=O)O', quantity: 5, units: '%'}, {name: 'water', smiles: 'O', quantity: 95, units: '%'}]),
])]);
await grok.data.detectSemanticTypes(df);
if (df.col('mixture').semType !== 'ChemicalMixture')
  throw new Error('Not detected as a mixture');
const tv = grok.shell.addTableView(df);
tv.grid.props.rowHeight = 100;
tv.grid.col('mixture').width = 300;

const widget = await grok.functions.call('Chem:mixtureWidget', {mixture: df.get('mixture', 0)});
ui.dialog('Vodka').add(ui.div([widget.root], {style: {width: '520px'}})).show();
