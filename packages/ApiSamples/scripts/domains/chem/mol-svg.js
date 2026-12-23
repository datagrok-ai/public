// Gets SVG markup of a molecule from Chem's engine module (grok.chem.svgMol draws with OpenChemLib instead)

const engine = await grok.functions.call('Chem:getChemModule');
const mol = engine.get_mol('CC(=O)Oc1ccccc1C(=O)O');
let svg;
try {
  svg = mol.get_svg(300, 200);
} finally {
  mol.delete();
}
if (!svg.includes('<svg'))
  throw new Error('No SVG');
const host = ui.div();
host.innerHTML = svg;
grok.shell.newView('SVG', [host]);
