// Joins fragments at matching attachment points ([*:1] with [*:1]) with Chem:molzip, one result per item

const zipped = await grok.functions.call('Chem:molzip', {
  molecules: ['c1ccccc1[*:1].OC(=O)C[*:1]', 'CC(=O)N[*:1].c1ccc(cc1)[*:1]']});
if (zipped[0] !== 'O=C(O)Cc1ccccc1')
  throw new Error(`Unexpected ${zipped[0]}`);
grok.shell.info(zipped.join('<br>'));
