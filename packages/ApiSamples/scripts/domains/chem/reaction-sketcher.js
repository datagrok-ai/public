// The reaction sketcher in your own UI: Chem:reactionSketcherWidget with a preset reaction, read back as it is edited

const sketcher = await grok.functions.call('Chem:reactionSketcherWidget', {reaction: 'CC(=O)O.OCC>>CC(=O)OCC'});
// value: the reaction's text, in the notation it was opened with (reaction SMILES or SMARTS, an RXN block)
const status = ui.divText(`Opened: ${sketcher.value}`);
// onChanged gives the text after each change a person makes (setting value does not fire it)
sketcher.onChanged.subscribe((text) => status.textContent = `Edited: ${text}`);

const dialog = ui.dialog('Reaction')
  .add(ui.div([sketcher.root], {style: {width: '720px', height: '640px'}}))
  .add(status)
  .onOK(() => grok.shell.info(sketcher.value))
  .show();
dialog.onClose.subscribe(() => sketcher.detach());
