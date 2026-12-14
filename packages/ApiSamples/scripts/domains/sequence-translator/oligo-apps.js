// Opens the Oligo Toolkit app; SequenceTranslator's app functions return a view that you add yourself

// oligoTranslatorApp, oligoPatternApp, oligoStructureApp and ptEnumeratorChemApp work the same way
const view = await grok.functions.call('SequenceTranslator:oligoToolkitApp');
grok.shell.addView(view);
