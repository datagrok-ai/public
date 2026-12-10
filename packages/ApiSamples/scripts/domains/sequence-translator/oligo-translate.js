// Translates an oligonucleotide between HELM and the formats of SequenceTranslator's library

const translate = (sequence, sourceFormat, targetFormat) => grok.functions.call(
  'SequenceTranslator:translateOligonucleotideSequence', {sequence, sourceFormat, targetFormat});

const axolabs = 'AfsCfsUfacgu';
const helm = await translate(axolabs, 'Axolabs', 'HELM');
const rows = [{format: 'Axolabs', sequence: axolabs}, {format: 'HELM', sequence: helm}];
for (const format of ['BioSpring', 'Mermade12'])
  rows.push({format, sequence: await translate(helm, 'HELM', format)});

if (await translate(helm, 'HELM', 'Axolabs') !== axolabs)
  throw new Error('HELM did not translate back to the same Axolabs sequence');
grok.shell.addTableView(DG.DataFrame.fromObjects(rows));
