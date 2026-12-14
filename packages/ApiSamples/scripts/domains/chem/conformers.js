// 3D conformers of a molecule: Chem:GenerateConformers returns a table of conformer molblocks

const conformers = await grok.functions.call('Chem:GenerateConformers', {
  molecule: 'CCCCO', num_conformers: 10, optimize: true, rms_threshold: 0.1, max_attempts: 1000, random_seed: 42});
if (conformers.rowCount === 0)
  throw new Error('No conformers');
grok.shell.addTableView(conformers);
