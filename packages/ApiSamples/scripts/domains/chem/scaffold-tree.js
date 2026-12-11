// A scaffold tree: Chem:getScaffoldTree computes it as JSON, the Scaffold Tree viewer shows it (its treeEncode option)

const df = await grok.data.getDemoTable('chem/sar_small.csv');
const tv = grok.shell.addTableView(df);
// getScaffoldTree finds the molecules by their semantic type: detect it first
await grok.data.detectSemanticTypes(df);
const tree = await grok.functions.call('Chem:getScaffoldTree', {data: df, ringCutoff: 10, dischargeAndDeradicalize: false});
if (JSON.parse(tree).length === 0)
  throw new Error('Empty scaffold tree');
// without treeEncode the viewer opens empty, for the user to generate the tree
tv.addViewer('Scaffold Tree', {molecule: 'smiles', treeEncode: tree});
