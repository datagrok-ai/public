// The dialog stays open while the OK handler works, and closes when it finishes

const name = ui.input.string('Name', {value: 'Demo'});

ui.dialog('Save')
  .add(name)
  .onOK(async () => {
    await new Promise((resolve) => setTimeout(resolve, 1000));
    grok.shell.info(`Saved ${name.value}`);
  }, {awaitHandler: true})
  .show();
