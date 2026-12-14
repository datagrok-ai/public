// Joins sense and antisense strand molfiles into one duplex with SequenceTranslator's linkStrands, drawn by Chem

const toMolfile = async (bioSpring) => {
  const helm = await grok.functions.call('SequenceTranslator:translateOligonucleotideSequence',
    {sequence: bioSpring, sourceFormat: 'BioSpring', targetFormat: 'HELM'});
  // Bio builds the atoms from its monomer library, which has the natural nucleotides used here
  return await grok.functions.call('Bio:toAtomicLevelSingleSeq', {sequence: helm});
};

const sense = await toMolfile('ACGTACG');
const antisense = await toMolfile('CGTACGT');
const duplex = await grok.functions.call('SequenceTranslator:linkStrands',
  {strands: {senseStrands: [sense], antiStrands: [antisense]}}); // a V3000 molfile

const canvas = ui.canvas(1000, 450);
await grok.functions.call('Chem:canvasMol',
  {x: 0, y: 0, w: 1000, h: 450, canvas, molString: duplex, scaffoldMolString: ''});
grok.shell.newView('Duplex', [canvas]);
