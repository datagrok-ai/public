// An application view is created asynchronously: createByType throws for it, createByTypeAsync waits for it
const view = await DG.View.createByTypeAsync('App', {appUrl: '/apps/Tutorials'});
grok.shell.addView(view);
