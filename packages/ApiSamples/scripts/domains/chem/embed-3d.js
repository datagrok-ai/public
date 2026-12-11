// 3D coordinates for a molecule: Chem:embed3d returns a molblock with a z coordinate for every atom

const molblock = await grok.functions.call('Chem:embed3d', {molecule: 'CC(=O)Oc1ccccc1C(=O)O'});
const zs = molblock.split('\n').slice(4, 17).map((line) => Number(line.substring(20, 30)));
if (!molblock.includes('3D') || zs.every((z) => z === 0))
  throw new Error('No 3D coordinates');
grok.shell.newView('embed3d', [ui.divText(molblock, {style: {whiteSpace: 'pre', fontFamily: 'monospace'}})]);
