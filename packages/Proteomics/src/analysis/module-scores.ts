import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {ChoiceInput, NumberInput, Form} from '@datagrok-libraries/u2';

import {GroupAssignment, getGroups} from './experiment-setup';
import {jacobi} from './pca';
import {floatRaw} from '../utils/raw-buffers';
import {showU2Dialog} from '../utils/u2-dialog';
import {indexProteinGenes, MEAN_LOG2FC_COL, prepareDirectionalityColumn, termMembers}
  from '../viewers/enrichment-viewers';

/** Frame tag on a pathway × sample score frame; the value is the scoring method. */
export const MODULE_SCORES_TAG = 'proteomics.module_scores';
/** Column tag marking a module-score column added to a PCA sample frame, so a re-run replaces it. */
export const PCA_MODULE_SCORE_TAG = 'proteomics.module_score';
/** Column tag on a score frame's sample column: the intensity column it scores. */
export const SAMPLE_TAG = 'proteomics.sample';
/** Column tag on a score frame's sample column: the sample's experimental group. */
export const GROUP_TAG = 'proteomics.group';

export type ModuleScoreMethod = 'mean-z' | 'eigengene';
export const MODULE_SCORE_METHODS: {[label: string]: ModuleScoreMethod} = {
  'Mean z-score': 'mean-z',
  'Eigengene (PC1)': 'eigengene',
};

export const DEFAULT_MODULE_TOP_N = 20;
/** A pathway with fewer scorable member proteins than this gets no score. */
export const MIN_MODULE_PROTEINS = 2;

/** Each protein row's z-scores across the samples (NaN where missing), or null
 * when the row has fewer than two values or no spread. */
function zScores(raws: (Float32Array | Float64Array)[], row: number): Float64Array | null {
  const z = new Float64Array(raws.length);
  let sum = 0; let n = 0;
  for (let s = 0; s < raws.length; s++) {
    const v = raws[s][row];
    z[s] = v === DG.FLOAT_NULL || !Number.isFinite(v) ? NaN : v;
    if (!Number.isNaN(z[s])) {sum += z[s]; n++;}
  }
  if (n < 2) return null;
  const mean = sum / n;
  let ss = 0;
  for (let s = 0; s < z.length; s++) if (!Number.isNaN(z[s])) ss += (z[s] - mean) ** 2;
  const sd = Math.sqrt(ss / (n - 1));
  if (!(sd > 0)) return null;
  for (let s = 0; s < z.length; s++) z[s] = (z[s] - mean) / sd;
  return z;
}

/** Per sample, the mean z-score over the proteins that have a value there. */
function meanZ(zs: Float64Array[], nSamples: number): Float64Array {
  const out = new Float64Array(nSamples);
  for (let s = 0; s < nSamples; s++) {
    let sum = 0; let n = 0;
    for (const z of zs) if (!Number.isNaN(z[s])) {sum += z[s]; n++;}
    out[s] = n > 0 ? sum / n : NaN;
  }
  return out;
}

/** First principal component of the proteins × samples z matrix (missing = the
 * protein's mean, 0), as one score per sample. Its sign is arbitrary. */
function eigengene(zs: Float64Array[], nSamples: number): Float64Array {
  const cov: number[][] = [];
  for (let a = 0; a < nSamples; a++) cov.push(new Array(nSamples).fill(0));
  for (const z of zs) {
    for (let a = 0; a < nSamples; a++) {
      const za = Number.isNaN(z[a]) ? 0 : z[a];
      if (za === 0) continue;
      for (let b = a; b < nSamples; b++) {
        const zb = Number.isNaN(z[b]) ? 0 : z[b];
        cov[a][b] += za * zb;
      }
    }
  }
  const div = Math.max(zs.length - 1, 1);
  for (let a = 0; a < nSamples; a++)
    for (let b = a; b < nSamples; b++) {cov[a][b] /= div; cov[b][a] = cov[a][b];}
  const {eigenvalues, eigenvectors} = jacobi(cov, nSamples);
  const scale = Math.sqrt(Math.max(eigenvalues[0], 0));
  return Float64Array.from(eigenvectors.map((row) => row[0] * scale));
}

function meanOf(values: Float64Array, idx: number[]): number {
  let sum = 0; let n = 0;
  for (const i of idx) if (Number.isFinite(values[i])) {sum += values[i]; n++;}
  return n > 0 ? sum / n : NaN;
}

/** Flips `score` in place so higher means the pathway's up-regulated direction: the
 * group difference (group2 − group1, the DE orientation) takes the sign of the term's
 * Mean log2FC. Without a usable Mean log2FC or groups, aligns with the mean z-score
 * instead, so higher means more abundant. */
function alignSign(score: Float64Array, meanLog2FC: number, reference: Float64Array,
  g1: number[], g2: number[]): void {
  let agree: number;
  if (Number.isFinite(meanLog2FC) && meanLog2FC !== 0 && g1.length > 0 && g2.length > 0)
    agree = (meanOf(score, g2) - meanOf(score, g1)) * meanLog2FC;
  else {
    agree = 0;
    for (let s = 0; s < score.length; s++)
      if (Number.isFinite(score[s]) && Number.isFinite(reference[s])) agree += score[s] * reference[s];
  }
  if (agree < 0) for (let s = 0; s < score.length; s++) score[s] = -score[s];
}

/** The `topN` enrichment terms with the lowest FDR (the first `topN` rows without an FDR column). */
function topTerms(enrichDf: DG.DataFrame, topN: number): number[] {
  const rows = Array.from({length: enrichDf.rowCount}, (_, i) => i);
  const fdrCol = enrichDf.col('FDR');
  if (fdrCol) {
    const fdr = floatRaw(fdrCol);
    const key = (i: number) => fdr[i] === DG.FLOAT_NULL || !Number.isFinite(fdr[i]) ? Infinity : fdr[i];
    rows.sort((a, b) => key(a) - key(b));
  }
  return rows.slice(0, topN);
}

/**
 * Scores each of the `topN` most significant enrichment terms in every sample: the
 * mean of its member proteins' z-scored log2 intensities (`mean-z`), or their first
 * principal component sign-aligned to the term's Mean log2FC (`eigengene`). Member
 * proteins are the term's `Intersection` genes found in `proteinDf` (the filtered rows
 * when a filter is active); proteins without two values or any spread are left out,
 * and a term with fewer than two scorable proteins is skipped. `eigengene` adds the
 * `Mean log2FC` column to `enrichDf` when the enrichment view has not already.
 *
 * Returns a NEW frame, one row per scored term (`Term Name`, `Term ID`, `Source`,
 * `Proteins`) and one float column per sample in `groups` order, named
 * `{group}: {sample}` and tagged with its intensity column and group; missing scores
 * are null, never NaN.
 */
export function computeModuleScores(
  proteinDf: DG.DataFrame, enrichDf: DG.DataFrame, groups: GroupAssignment,
  opts: {topN?: number; method?: ModuleScoreMethod} = {},
): {scoreDf: DG.DataFrame; skipped: number} {
  const method = opts.method ?? 'mean-z';
  const index = indexProteinGenes(proteinDf);
  if (!index)
    throw new Error('No gene column on the protein table: module scores match proteins to pathways by gene');
  const sampleCols = [...groups.group1.columns, ...groups.group2.columns]
    .filter((name) => proteinDf.col(name) !== null);
  const raws = sampleCols.map((name) => floatRaw(proteinDf.col(name)!));
  const nSamples = sampleCols.length;
  const g1 = sampleCols.map((c, s) => groups.group1.columns.includes(c) ? s : -1).filter((s) => s >= 0);
  const g2 = sampleCols.map((c, s) => groups.group2.columns.includes(c) ? s : -1).filter((s) => s >= 0);

  if (method === 'eigengene' && !enrichDf.col(MEAN_LOG2FC_COL))
    prepareDirectionalityColumn(enrichDf, proteinDf);
  const meanFcCol = enrichDf.col(MEAN_LOG2FC_COL);
  const meanFc = meanFcCol ? floatRaw(meanFcCol) : null;

  const members = termMembers(enrichDf);
  const zCache = new Map<number, Float64Array | null>();
  const zFor = (row: number) => {
    if (!zCache.has(row)) zCache.set(row, zScores(raws, row));
    return zCache.get(row)!;
  };

  const kept: {term: number; proteins: number; score: Float64Array}[] = [];
  let skipped = 0;
  for (const term of topTerms(enrichDf, opts.topN ?? DEFAULT_MODULE_TOP_N)) {
    const rows = new Set<number>();
    for (const gene of members[term]) for (const r of index.rows.get(gene) ?? []) rows.add(r);
    const zs: Float64Array[] = [];
    for (const r of rows) {
      const z = zFor(r);
      if (z) zs.push(z);
    }
    if (zs.length < MIN_MODULE_PROTEINS) {skipped++; continue;}
    const reference = meanZ(zs, nSamples);
    let score = reference;
    if (method === 'eigengene') {
      score = eigengene(zs, nSamples);
      const fc = meanFc && meanFc[term] !== DG.FLOAT_NULL ? meanFc[term] : NaN;
      alignSign(score, fc, reference, g1, g2);
    }
    kept.push({term, proteins: zs.length, score});
  }

  const text = (name: string) => {
    const col = enrichDf.col(name);
    return kept.map((k) => col && !col.isNone(k.term) ? String(col.get(k.term)) : '');
  };
  const columns: DG.Column[] = [
    DG.Column.fromStrings('Term Name', text('Term Name')),
    DG.Column.fromStrings('Term ID', text('Term ID')),
    DG.Column.fromStrings('Source', text('Source')),
    DG.Column.fromInt32Array('Proteins', Int32Array.from(kept.map((k) => k.proteins))),
  ];
  for (let s = 0; s < nSamples; s++) {
    const group = g1.includes(s) ? groups.group1.name : groups.group2.name;
    const col = DG.Column.fromFloat32Array(`${group}: ${sampleCols[s]}`, Float32Array.from(kept.map((k) =>
      Number.isFinite(k.score[s]) ? k.score[s] : DG.FLOAT_NULL)));
    col.setTag(SAMPLE_TAG, sampleCols[s]);
    col.setTag(GROUP_TAG, group);
    columns.push(col);
  }
  const scoreDf = DG.DataFrame.fromColumns(columns);
  scoreDf.name = moduleScoresName(proteinDf);
  scoreDf.setTag(MODULE_SCORES_TAG, method);
  return {scoreDf, skipped};
}

/** The name of `proteinDf`'s score frame, which is how a PCA opened later finds it. */
export function moduleScoresName(proteinDf: DG.DataFrame): string {
  return proteinDf.name ? `${proteinDf.name} — Module Scores` : 'Module Scores';
}

/**
 * Adds one column per scored pathway to a PCA sample frame (rows = samples, keyed by
 * its `SampleName` column), so the PCA can be colored by pathway activity. Replaces
 * the columns an earlier run added. Samples the score frame lacks stay null.
 */
export function addModuleScoresToPca(pcaDf: DG.DataFrame, scoreDf: DG.DataFrame): void {
  const sampleNameCol = pcaDf.col('SampleName');
  if (!sampleNameCol) return;
  for (const c of pcaDf.columns.toList())
    if (c.getTag(PCA_MODULE_SCORE_TAG) === 'true') pcaDf.columns.remove(c.name);

  const sampleCols = scoreDf.columns.toList().filter((c) => c.getTag(SAMPLE_TAG));
  const bySample = new Map(sampleCols.map((c) => [c.getTag(SAMPLE_TAG), floatRaw(c)]));
  const pcaSamples = Array.from({length: pcaDf.rowCount}, (_, i) => String(sampleNameCol.get(i)));
  const termCol = scoreDf.col('Term Name')!;
  for (let t = 0; t < scoreDf.rowCount; t++) {
    const values = new Float32Array(pcaDf.rowCount);
    for (let i = 0; i < values.length; i++) {
      const raw = bySample.get(pcaSamples[i]);
      values[i] = raw ? raw[t] : DG.FLOAT_NULL;
    }
    const name = pcaDf.columns.getUnusedName(String(termCol.get(t)) || `Pathway ${t + 1}`);
    const col = pcaDf.columns.add(DG.Column.fromFloat32Array(name, values));
    col.setTag(PCA_MODULE_SCORE_TAG, 'true');
  }
}

/**
 * Opens the Pathway Module Scores dialog for a protein table that has groups, DE and
 * an open enrichment result. On OK, scores the top pathways and hands the score frame
 * to `open` (which shows the heatmap and the PCA overlay).
 */
export function showModuleScoresDialog(
  df: DG.DataFrame, enrichDf: DG.DataFrame, open: (scoreDf: DG.DataFrame) => void,
): void {
  const groups = getGroups(df)!;
  showU2Dialog('Pathway Module Scores', 'moduleScores', () => {
    const topNInput = new NumberInput({
      label: 'Top N pathways', name: 'topN', mode: 'int', value: DEFAULT_MODULE_TOP_N, min: 1,
      tooltipText: 'How many of the most significant enriched pathways (lowest FDR) to score.',
    });
    const methodInput = new ChoiceInput({
      label: 'Method', name: 'method', value: 'Mean z-score', items: Object.keys(MODULE_SCORE_METHODS),
      nullable: false,
      tooltipText: 'Mean z-score: the average of the member proteins\' z-scored abundances. ' +
        'Eigengene: their first principal component, signed so higher is the pathway\'s up-regulated direction.',
    });
    return {form: new Form().add(topNInput).add(methodInput), onOK: async () => {
      const topN = topNInput.peek() ?? DEFAULT_MODULE_TOP_N;
      const method = MODULE_SCORE_METHODS[methodInput.peek() ?? 'Mean z-score'];
      const {scoreDf, skipped} = computeModuleScores(df, enrichDf, groups, {topN, method});
      if (scoreDf.rowCount === 0)
        throw new Error(`None of the top ${topN} pathways has ${MIN_MODULE_PROTEINS} or more scorable proteins`);
      if (skipped > 0)
        grok.shell.info(`Skipped ${skipped} pathway(s) with fewer than ${MIN_MODULE_PROTEINS} scorable proteins`);
      open(scoreDf);
    }};
  });
}
