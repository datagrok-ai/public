// Shows reactions: a column of reaction SMILES is detected as ChemicalReaction and drawn by Chem; Chem:reactionPanel draws one large

const df = DG.DataFrame.fromCsv(`reaction
"CC(=O)O.OCC>>CC(=O)OCC"
"Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(cc1)-c1ccccc1"`);
await grok.data.detectSemanticTypes(df);
if (df.col('reaction').semType !== DG.SEMTYPE.CHEMICAL_REACTION)
  throw new Error('Not detected as a reaction');
const tv = grok.shell.addTableView(df);
tv.grid.col('reaction').width = 500;
tv.grid.props.rowHeight = 120;

// the Reaction panel: the reaction with its atom mapping and reaction centre; Crux draws it, so wait for the engine
await grok.functions.call('Chem:getChemModule');
const panel = await grok.functions.call('Chem:reactionPanel', {reaction: df.get('reaction', 0)});
ui.dialog('Reaction').add(ui.div([panel.root], {style: {width: '500px'}})).show();
