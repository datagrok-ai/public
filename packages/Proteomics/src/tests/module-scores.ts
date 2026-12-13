import * as DG from 'datagrok-api/dg';
import {category, test, expect, delay} from '@datagrok-libraries/test/src/test';
import {GroupAssignment, getGroups, setGroups} from '../analysis/experiment-setup';
import {addModuleScoresToPca, computeModuleScores, GROUP_TAG, MODULE_SCORES_TAG, ModuleScoreMethod,
  PCA_MODULE_SCORE_TAG, showModuleScoresDialog} from '../analysis/module-scores';
import {createModuleScoreHeatmap} from '../viewers/module-scores';
import {parseSpectronautText} from '../parsers/spectronaut-parser';
import {runDifferentialExpression} from '../analysis/differential-expression';
import {findProteomicsColumns} from '../utils/column-detection';
import {SEMTYPE} from '../utils/proteomics-types';
import {_package} from '../package-test';

const GROUPS: GroupAssignment = {
  group1: {name: 'Ctrl', columns: ['c1', 'c2', 'c3']},
  group2: {name: 'Trt', columns: ['t1', 't2', 't3']},
};

/** Six samples: UP1-3 are about 2 log2 units higher in Trt, DN1-2 lower, FLAT is
 * constant (no spread, unscorable), SOLO is the only member of its term. */
function makeProteinDf(): DG.DataFrame {
  const genes = ['UP1', 'UP2', 'UP3', 'DN1', 'DN2', 'FLAT', 'SOLO'];
  const rows: number[][] = [
    [10, 10.2, 9.9, 12, 12.1, 11.8],
    [8, 8.1, 7.8, 10.2, 9.9, 10.1],
    [11, 10.8, 11.1, 13, 12.9, 13.2],
    [9, 9.1, 8.9, 7, 7.2, 6.9],
    [12, 12.2, 11.9, 10.1, 9.8, 10],
    [5, 5, 5, 5, 5, 5],
    [6, 6.1, 5.9, 7, 7.1, 6.9],
  ];
  const geneCol = DG.Column.fromStrings('Gene Name', genes);
  geneCol.semType = SEMTYPE.GENE_SYMBOL;
  const fc = rows.map((r) => (r[3] + r[4] + r[5] - r[0] - r[1] - r[2]) / 3);
  const cols = [geneCol, DG.Column.fromFloat32Array('log2FC', Float32Array.from(fc))];
  const names = [...GROUPS.group1.columns, ...GROUPS.group2.columns];
  names.forEach((name, s) => cols.push(DG.Column.fromFloat32Array(name, Float32Array.from(rows.map((r) => r[s])))));
  return DG.DataFrame.fromColumns(cols);
}

function makeEnrichDf(terms: {name: string; genes: string[]; fdr: number}[]): DG.DataFrame {
  return DG.DataFrame.fromColumns([
    DG.Column.fromStrings('Term Name', terms.map((t) => t.name)),
    DG.Column.fromStrings('Term ID', terms.map((_, i) => `GO:${i}`)),
    DG.Column.fromStrings('Source', terms.map(() => 'GO:BP')),
    DG.Column.fromFloat32Array('FDR', Float32Array.from(terms.map((t) => t.fdr))),
    DG.Column.fromStrings('Intersection', terms.map((t) => t.genes.join(', '))),
  ]);
}

const TERMS = [
  {name: 'Up pathway', genes: ['UP1', 'UP2', 'UP3'], fdr: 0.001},
  {name: 'Down pathway', genes: ['DN1', 'DN2', 'FLAT'], fdr: 0.002},
  {name: 'Solo pathway', genes: ['SOLO', 'FLAT', 'NOT_DETECTED'], fdr: 0.003},
];

/** Mean score of `term` over one group's sample columns. */
function groupMean(scoreDf: DG.DataFrame, term: string, group: string): number {
  const row = scoreDf.col('Term Name')!.toList().indexOf(term);
  const cols = scoreDf.columns.toList().filter((c) => c.getTag(GROUP_TAG) === group);
  return cols.reduce((sum, c) => sum + (c.get(row) as number), 0) / cols.length;
}

/** No score cell is NaN/Inf: each is finite or null. */
function allFiniteOrNull(scoreDf: DG.DataFrame): boolean {
  return scoreDf.columns.toList().filter((c) => c.getTag(GROUP_TAG)).every((c) => {
    for (let i = 0; i < c.length; i++)
      if (!c.isNone(i) && !Number.isFinite(c.get(i))) return false;
    return true;
  });
}

category('Module Scores', () => {
  for (const method of ['mean-z', 'eigengene'] as ModuleScoreMethod[]) {
    test(`${method}: an up-regulated pathway scores higher in the treatment group`, async () => {
      const {scoreDf, skipped} = computeModuleScores(makeProteinDf(), makeEnrichDf(TERMS), GROUPS, {method});
      expect(scoreDf.getTag(MODULE_SCORES_TAG), method);
      expect(skipped, 1); // Solo pathway: SOLO is its only scorable protein
      expect(scoreDf.rowCount, 2);
      expect(groupMean(scoreDf, 'Up pathway', 'Trt') > groupMean(scoreDf, 'Up pathway', 'Ctrl'), true);
      expect(groupMean(scoreDf, 'Down pathway', 'Trt') < groupMean(scoreDf, 'Down pathway', 'Ctrl'), true);
      expect(allFiniteOrNull(scoreDf), true);
    });
  }

  test('eigengene: sign follows the Mean log2FC whatever the member order', async () => {
    // Reversing the members changes nothing a PC's sign could latch onto except order.
    const reversed = TERMS.map((t) => ({...t, genes: [...t.genes].reverse()}));
    for (const terms of [TERMS, reversed]) {
      const {scoreDf} = computeModuleScores(makeProteinDf(), makeEnrichDf(terms), GROUPS, {method: 'eigengene'});
      expect(groupMean(scoreDf, 'Up pathway', 'Trt') > 0, true);
      expect(groupMean(scoreDf, 'Down pathway', 'Trt') < 0, true);
    }
  });

  test('missing values: no NaN leaks and a one-value protein is left out', async () => {
    const proteinDf = makeProteinDf();
    proteinDf.col('c1')!.set(0, null);
    proteinDf.col('t2')!.set(1, null);
    for (const name of ['c1', 'c2', 'c3', 't1', 't3']) proteinDf.col(name)!.set(2, null); // UP3: one value
    const {scoreDf} = computeModuleScores(proteinDf, makeEnrichDf(TERMS), GROUPS);
    expect(allFiniteOrNull(scoreDf), true);
    const row = scoreDf.col('Term Name')!.toList().indexOf('Up pathway');
    expect(scoreDf.col('Proteins')!.get(row), 2);
    expect(groupMean(scoreDf, 'Up pathway', 'Trt') > groupMean(scoreDf, 'Up pathway', 'Ctrl'), true);
  });

  test('scores the top N pathways by FDR', async () => {
    const {scoreDf} = computeModuleScores(makeProteinDf(), makeEnrichDf(TERMS), GROUPS, {topN: 1});
    expect(scoreDf.rowCount, 1);
    expect(scoreDf.col('Term Name')!.get(0), 'Up pathway');
  });

  test('heatmap shows the pathways against group-annotated samples in group order', async () => {
    const {scoreDf} = computeModuleScores(makeProteinDf(), makeEnrichDf(TERMS), GROUPS);
    const grid = createModuleScoreHeatmap(scoreDf);
    expect(grid.props.isHeatmap, true);
    const visible: string[] = [];
    for (let i = 0; i < grid.columns.length; i++) {
      const gc = grid.columns.byIndex(i);
      if (gc?.visible && gc.name) visible.push(gc.name);
    }
    expect(visible.join('|'), ['Term Name', 'Ctrl: c1', 'Ctrl: c2', 'Ctrl: c3', 'Trt: t1', 'Trt: t2', 'Trt: t3']
      .join('|'));
  });

  test('addModuleScoresToPca adds one colorable column per pathway and replaces them on re-run', async () => {
    const {scoreDf} = computeModuleScores(makeProteinDf(), makeEnrichDf(TERMS), GROUPS);
    const pcaDf = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('SampleName', ['t3', 'c1', 'extra']),
      DG.Column.fromFloat32Array('PC1', new Float32Array([1, 2, 3])),
    ]);
    addModuleScoresToPca(pcaDf, scoreDf);
    addModuleScoresToPca(pcaDf, scoreDf);
    const added = pcaDf.columns.toList().filter((c) => c.getTag(PCA_MODULE_SCORE_TAG) === 'true');
    expect(added.map((c) => c.name).join('|'), 'Up pathway|Down pathway');
    const up = pcaDf.col('Up pathway')!;
    const upRow = scoreDf.col('Term Name')!.toList().indexOf('Up pathway');
    expect(Math.abs((up.get(0) as number) - (scoreDf.col('Trt: t3')!.get(upRow) as number)) < 1e-6, true);
    expect((up.get(0) as number) > (up.get(1) as number), true); // t3 (Trt) above c1 (Ctrl)
    expect(up.isNone(2), true); // a sample the scores lack
  });

  test('dialog: OK scores the pathways and hands the score frame on', async () => {
    const proteinDf = makeProteinDf();
    setGroups(proteinDf, GROUPS);
    const open = document.querySelectorAll('.u2-dialog').length;
    let received: DG.DataFrame | null = null;
    showModuleScoresDialog(proteinDf, makeEnrichDf(TERMS), (scoreDf) => {received = scoreDf;});
    const root = [...document.querySelectorAll<HTMLElement>('.u2-dialog')][open];
    try {
      [...root.querySelectorAll('button')].find((b) => b.textContent === 'OK')!.click();
      for (let i = 0; i < 50 && !received; i++) await delay(20);
      expect(received !== null, true, 'OK should hand the score frame to the opener');
      expect(received!.rowCount, 2);
      expect(received!.getTag(MODULE_SCORES_TAG), 'mean-z');
    } finally {
      if (root.isConnected)
        [...root.querySelectorAll('button')].find((b) => b.textContent?.toUpperCase() === 'CANCEL')?.click();
    }
  });

  test('HYE: the up-regulated organism scores higher in its enriched group', async () => {
    const df = await parseSpectronautText(await _package.files.readAsText('demo/spectronaut-hye-mix.tsv'));
    const groups = getGroups(df)!;
    await runDifferentialExpression(df, groups.group1.columns, groups.group2.columns,
      groups.group1.name, groups.group2.name, 0.58, 0.05);
    // The mix carries no gene symbols: key the pathways' members by accession instead.
    const proteinId = findProteomicsColumns(df).proteinId!;
    const geneName = df.columns.add(DG.Column.fromStrings('Gene Name', proteinId.toList().map((v) => String(v ?? ''))));
    geneName.semType = SEMTYPE.GENE_SYMBOL;
    const log2fc = findProteomicsColumns(df).log2fc!;
    const orgCol = df.col('PG.Organisms')!;
    // Per organism, its genes and its median log2FC (group2 vs group1).
    const byOrg = new Map<string, {genes: string[]; fcs: number[]}>();
    for (let i = 0; i < df.rowCount; i++) {
      const org = String(orgCol.get(i) ?? '').toLowerCase();
      const key = org.includes('cerevisiae') ? 'yeast' : org.includes('coli') ? 'ecoli' : '';
      const gene = String(geneName.get(i));
      if (!key || !gene || gene.includes(';') || log2fc.isNone(i)) continue;
      const e = byOrg.get(key) ?? {genes: [], fcs: []};
      e.genes.push(gene); e.fcs.push(log2fc.get(i) as number); byOrg.set(key, e);
    }
    const median = (v: number[]) => [...v].sort((a, b) => a - b)[Math.floor(v.length / 2)];
    const ranked = [...byOrg.entries()].sort((a, b) => median(b[1].fcs) - median(a[1].fcs));
    expect(ranked.length, 2);
    const [up, down] = ranked;
    expect(median(up[1].fcs) > 0 && median(down[1].fcs) < 0, true);
    const enrichDf = makeEnrichDf([
      {name: `${up[0]} up`, genes: up[1].genes.slice(0, 40), fdr: 1e-6},
      {name: `${down[0]} down`, genes: down[1].genes.slice(0, 40), fdr: 1e-5},
    ]);
    for (const method of ['mean-z', 'eigengene'] as ModuleScoreMethod[]) {
      const {scoreDf} = computeModuleScores(df, enrichDf, groups, {method});
      const g1 = groups.group1.name; const g2 = groups.group2.name;
      expect(groupMean(scoreDf, `${up[0]} up`, g2) > groupMean(scoreDf, `${up[0]} up`, g1), true,
        `${method}: ${up[0]} should score higher in ${g2}`);
      expect(groupMean(scoreDf, `${down[0]} down`, g2) < groupMean(scoreDf, `${down[0]} down`, g1), true,
        `${method}: ${down[0]} should score higher in ${g1}`);
      expect(allFiniteOrNull(scoreDf), true);
    }
  });
});
