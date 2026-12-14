// Lists the molecular weight of each oligo code with SequenceTranslator's getCodeToWeightsMap

// getCodeToWeightsMap needs the oligo library loaded; getTranslationHelper loads it
await grok.functions.call('SequenceTranslator:getTranslationHelper');
const weights = await grok.functions.call('SequenceTranslator:getCodeToWeightsMap'); // {code: weight}

if (!(weights['Af'] > 0))
  throw new Error('No weight for the Axolabs code Af');
grok.shell.addTableView(DG.DataFrame.fromColumns([
  DG.Column.fromStrings('code', Object.keys(weights)),
  DG.Column.fromList('double', 'weight', Object.values(weights))]));
