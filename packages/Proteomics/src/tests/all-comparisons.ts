import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {conditionPairs, conditionSamples, computeAllComparisons} from '../analysis/all-comparisons';
import {parseSpectronautText} from '../parsers/spectronaut-parser';
import {welchLinearDE} from '../stats/welch-linear';
import {FDR_METHOD_TAG} from '../analysis/fdr';
import {loadStats} from '../stats/wasm';

const CONDITIONS = ['Ctrl', 'DrugA', 'DrugB'];
const PROTEINS = [['P04406', 'GAPDH'], ['P60709', 'ACTB'], ['P68871', 'HBB'], ['P02768', 'ALB']];
/** PG.Quantity by protein, then condition, then replicate; 0 = not quantified. */
const QTY = [
  [[1000, 1100, 1050], [2100, 1900, 2000], [1020, 980, 1000]],
  [[500, 520, 510], [505, 515, 0], [700, 690, 710]],
  [[300, 320, 310], [900, 950, 920], [310, 0, 0]],
  [[80, 90, 85], [82, 88, 86], [84, 86, 85]],
];

/** A long-form Spectronaut Report with three conditions of three replicates. */
function reportTsv(): string {
  const lines = ['PG.ProteinGroups\tPG.Genes\tR.Condition\tR.Replicate\tR.FileName\tPG.Quantity'];
  PROTEINS.forEach(([id, gene], p) => CONDITIONS.forEach((cond, c) => [1, 2, 3].forEach((rep) => {
    const q = QTY[p][c][rep - 1];
    if (q > 0) lines.push(`${id}\t${gene}\t${cond}\t${rep}\t${cond}_run${rep}\t${q}`);
  })));
  return lines.join('\n');
}

category('Compare All Conditions', () => {
  test('Every pair takes the earlier condition as numerator', async () => {
    const pairs = conditionPairs(['A', 'B', 'C'], null).map((p) => `${p.numerator}/${p.denominator}`);
    expect(pairs.join(' '), 'A/B A/C B/C');
  });

  test('A reference condition is the denominator of every comparison', async () => {
    const pairs = conditionPairs(['A', 'B', 'C'], 'B').map((p) => `${p.numerator}/${p.denominator}`);
    expect(pairs.join(' '), 'A/B C/B');
  });

  test('Conditions and their samples come from the Report columns', async () => {
    const df = await parseSpectronautText(reportTsv());
    const samples = conditionSamples(df);
    expect([...samples.keys()].join(' '), CONDITIONS.join(' '));
    expect(samples.get('DrugA')!.join(' '), 'DrugA_1 DrugA_2 DrugA_3');
  });

  test('Stacks every comparison into a Candidates-shaped frame', async () => {
    const df = await parseSpectronautText(reportTsv());
    const samples = conditionSamples(df);
    const pairs = conditionPairs(CONDITIONS, null);
    const out = await computeAllComparisons(df, pairs, samples);

    const n = PROTEINS.length;
    expect(out.rowCount, n * pairs.length);
    expect(out.getTag('proteomics.source'), 'spectronaut-candidates');
    expect(out.getTag('proteomics.de_complete'), 'true');
    expect(out.getTag('proteomics.de_method'), 'spectronaut-ttest');
    expect(out.getTag(FDR_METHOD_TAG), 'Storey');

    const cmp = out.col('Comparison (group1/group2)')!;
    const p = out.col('p-value')!;
    const fc = out.col('log2FC')!;
    const stats = await loadStats();
    pairs.forEach(({numerator, denominator}, k) => {
      const ci = CONDITIONS.indexOf(denominator);
      const ni = CONDITIONS.indexOf(numerator);
      const expr = Float64Array.from(QTY.flatMap((q) => [...q[ci], ...q[ni]]));
      const ref = welchLinearDE(expr, 6, 3, stats);
      for (let i = 0; i < n; i++) {
        const r = k * n + i;
        expect(cmp.get(r), `${numerator} / ${denominator}`);
        if (Number.isNaN(ref.pValue[i]))
          expect(p.isNone(r), true, `${numerator} / ${denominator}, protein ${i}: expected untested`);
        else {
          expect(Math.abs(p.get(r) - ref.pValue[i]) <= 1e-6 * ref.pValue[i], true,
            `${numerator} / ${denominator}, protein ${i}: p ${p.get(r)} vs ${ref.pValue[i]}`);
        }
        expect(Math.abs(fc.get(r) - ref.logFC[i]) < 1e-5, true,
          `${numerator} / ${denominator}, protein ${i}: log2FC ${fc.get(r)} vs ${ref.logFC[i]}`);
      }
    });
  });
});
