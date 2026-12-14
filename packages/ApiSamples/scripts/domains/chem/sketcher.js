// Sketching a molecule: DG.chem.Sketcher with a preset molecule, its SMILES and molblock following each edit

const smilesInput = ui.input.string('SMILES');
const molfileInput = ui.input.textArea('Molfile');
const sketcher = new DG.chem.Sketcher();
sketcher.onChanged.subscribe(() => {
  smilesInput.value = sketcher.getSmiles();
  molfileInput.value = sketcher.getMolFile();
});
sketcher.setSmiles('CC(=O)Oc1ccccc1C(=O)O');

grok.shell.newView('sketcher', [
  ui.splitV([sketcher.root, ui.inputs([smilesInput, molfileInput])], {style: {height: '100%'}}),
]);
// the sketcher loads once it is on the page; wait for it before reading what it draws
await sketcher.sketcherReady();
