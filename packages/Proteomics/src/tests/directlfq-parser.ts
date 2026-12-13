import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {_package} from '../package-test';
import {parseDirectLfqText, directLfqTooLargeMessage, DIRECTLFQ_MAX_BYTES} from '../parsers/directlfq-parser';
import {getGroups} from '../analysis/experiment-setup';
import {SEMTYPE} from '../utils/proteomics-types';
import {floatRaw} from '../utils/raw-buffers';

// Fixtures from tools/generate-directlfq-fixtures.mjs: 30 proteins x 6 runs (Ctrl/Treat x 3),
// P0-P2 4x up in Treat, every run with its own loading factor; one decoy / unused / low-confidence
// protein that must not reach the table.
const fixture = (name: string) => _package.files.readAsText(`demo/${name}`);

/** Mean log2 difference Treat − Ctrl of one protein, over the `log2(...)` columns. */
function log2Fc(df: DG.DataFrame, protein: string, ctrl: string[], treat: string[]): number {
  const row = df.col('Primary Protein ID')!.toList().indexOf(protein);
  const mean = (cols: string[]) => cols.reduce((s, c) => s + floatRaw(df.col(c)!)[row], 0) / cols.length;
  return mean(treat) - mean(ctrl);
}

category('directLFQ import', () => {
  test('Spectronaut precursor report', async () => {
    const df = await parseDirectLfqText(await fixture('directlfq-spectronaut-precursor.tsv'));
    expect(df.rowCount, 30);
    expect(df.getTag('proteomics.source'), 'spectronaut');
    expect(df.getTag('proteomics.quantification'), 'directlfq');
    expect(df.getTag('proteomics.directlfq_input'), 'spectronaut_precursor');
    expect(df.col('PG.ProteinGroups')!.semType, SEMTYPE.PROTEIN_ID);
    expect(df.col('PG.Genes')!.semType, SEMTYPE.GENE_SYMBOL);
    expect(df.col('Primary Protein ID')!.toList().includes('DECOY1'), false);
    expect(df.col('Primary Protein ID')!.toList().includes('UNUSED1'), false);
    const intensity = df.columns.toList().filter((c) => c.semType === SEMTYPE.INTENSITY).map((c) => c.name);
    expect(intensity.join(), 'Ctrl_1,Ctrl_2,Ctrl_3,Treat_1,Treat_2,Treat_3,' +
      'log2(Ctrl_1),log2(Ctrl_2),log2(Ctrl_3),log2(Treat_1),log2(Treat_2),log2(Treat_3)');
    const groups = getGroups(df)!;
    expect(groups.group1.name, 'Ctrl');
    expect(groups.group2.columns.join(), 'log2(Treat_1),log2(Treat_2),log2(Treat_3)');
    // The loading factors are normalized away, the 4x change is kept.
    expect(Math.abs(log2Fc(df, 'P0', groups.group1.columns, groups.group2.columns) - 2) < 0.05, true);
    expect(Math.abs(log2Fc(df, 'P10', groups.group1.columns, groups.group2.columns)) < 0.05, true);
  });

  test('DIA-NN precursor report', async () => {
    const df = await parseDirectLfqText(await fixture('directlfq-diann-precursor.tsv'));
    expect(df.rowCount, 30);
    expect(df.getTag('proteomics.source'), 'diann');
    expect(df.col('Protein.Group')!.semType, SEMTYPE.PROTEIN_ID);
    expect(df.col('Genes')!.semType, SEMTYPE.GENE_SYMBOL);
    expect(df.col('Primary Protein ID')!.toList().includes('LOWCONF1'), false);
    expect(df.col('log2(treat_run1)') !== null, true);
    const ctrl = ['log2(ctrl_run1)', 'log2(ctrl_run2)', 'log2(ctrl_run3)'];
    const treat = ['log2(treat_run1)', 'log2(treat_run2)', 'log2(treat_run3)'];
    expect(Math.abs(log2Fc(df, 'P1', ctrl, treat) - 2) < 0.05, true);
  });

  test('a report of an unknown format is refused', async () => {
    let message = '';
    try {
      await parseDirectLfqText('Sample\tValue\na\t1\n');
    } catch (e: any) {
      message = String(e?.message ?? e);
    }
    expect(message.includes('format'), true);
  });

  test('the size guard points to the DuckDB pre-aggregation', async () => {
    const message = directLfqTooLargeMessage(DIRECTLFQ_MAX_BYTES * 2);
    expect(message.includes('300 MB'), true);
    expect(message.includes('tools/spectronaut-aggregate.sh'), true);
  });
});
