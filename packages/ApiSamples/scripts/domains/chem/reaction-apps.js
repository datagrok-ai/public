// Opens Chem's reaction apps as views: Reaction Sketcher (reactionsApp) and Reaction Enumerator (reactionEnumeratorApp)

const enumerator = await grok.functions.call('Chem:reactionEnumeratorApp');
grok.shell.addView(enumerator);
const sketcherApp = await grok.functions.call('Chem:reactionsApp');
grok.shell.addView(sketcherApp);
