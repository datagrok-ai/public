// Any macromolecule notation to HELM through Bio's sequence handler: FASTA, separator and HELM are built in;
// other notations (BILN, custom ones) need a notation provider plugin, so check before relying on them
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const providers = DG.Func.find({meta: {role: 'notationProviderConstructor'}}).map((f) => f.package.name);

const fasta = DG.Column.fromStrings('fasta', ['ACDEFGHIK', 'MKTAYIAKQ']);
const separator = DG.Column.fromStrings('separator', ['A-C-D-E-F-G', 'M-K-T-A-Y-I']);
for (const [col, units, tags] of [[fasta, 'fasta', {alphabet: 'PT'}], [separator, 'separator', {separator: '-', alphabet: 'PT'}]]) {
  col.semType = DG.SEMTYPE.MACROMOLECULE;
  col.meta.units = units;
  for (const [k, v] of Object.entries(tags))
    col.setTag(k, v);
}
const df = DG.DataFrame.fromColumns([fasta, separator]);

const helm = df.columns.toList().map((col) => {
  const sh = seqHelper.getSeqHandler(col); // throws for a notation no provider reads
  return {column: col.name, notation: sh.notation, helm: sh.getHelm(0)};
});
if (helm.some((h) => !h.helm.startsWith('PEPTIDE1{')))
  throw new Error('conversion to HELM failed');
grok.shell.info(ui.divV([`Notation providers: ${providers.join(', ') || 'none'}`,
  ...helm.map((h) => `${h.column} (${h.notation}): ${h.helm}`)]));
