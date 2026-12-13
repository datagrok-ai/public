import * as DG from 'datagrok-api/dg';

import {SEMTYPE} from '../utils/proteomics-types';
import {addPrimaryColumnIfNeeded, detectDelimiter, log2TransformColumns} from './shared-utils';
import {autoPopulateGroups} from './spectronaut-parser';
import {resolveGeneLabels} from '../utils/gene-label-resolver';
import {lfqInWorker} from '../analysis/differential-expression';

/** directLFQ holds about 8.4 bytes of wasm memory per byte of report (measured on synthetic
 *  Spectronaut precursor reports: 84 MB took 708 MB and 4 s, 259 MB took 2.2 GB and 23 s). 150 MB
 *  keeps it near 1.3 GB, well inside a tab's budget; past it the DuckDB pre-aggregation is the way. */
export const DIRECTLFQ_MAX_BYTES = 150 * 1024 * 1024;

/** The message for a report over {@link DIRECTLFQ_MAX_BYTES}. */
export function directLfqTooLargeMessage(bytes: number): string {
  return `This report is ${(bytes / 1024 / 1024).toFixed(0)} MB; directLFQ in the browser takes reports up to ` +
    `${DIRECTLFQ_MAX_BYTES / 1024 / 1024} MB. For a Spectronaut report, pre-aggregate it to protein groups with the ` +
    `bundled DuckDB script (tools/spectronaut-aggregate.sh <report.tsv>, see files/demo/README.md) and import the ` +
    `result with Proteomics | Import | Spectronaut Report. For another engine, export its protein-group ` +
    `quantities (DIA-NN: report.pg_matrix.tsv) and import them with Generic Matrix.`;
}

/** What directLFQ returns, as plain arrays. */
export interface LfqOutput {
  inputType: string;
  samples: string[];
  sampleConditions: string[];
  sampleReplicates: string[];
  proteins: string[];
  /** proteins × samples, row-major, linear, NaN for no value. */
  intensities: Float64Array;
  annotationNames: string[];
  /** Each annotation's value per protein, annotation after annotation. */
  annotations: string[];
}

/** The protein column name an engine's reports use, and the `proteomics.source` the frame gets. */
function engineOf(inputType: string): {proteinCol: string; source: string} {
  if (inputType.startsWith('spectronaut'))
    return {proteinCol: 'PG.ProteinGroups', source: 'spectronaut'};
  if (inputType.startsWith('diann'))
    return {proteinCol: 'Protein.Group', source: 'diann'};
  if (inputType.startsWith('maxquant'))
    return {proteinCol: 'Protein IDs', source: 'maxquant'};
  return {proteinCol: 'Protein', source: 'directlfq'};
}

const GENE_ANNOTATIONS = ['PG.Genes', 'Genes', 'Gene names'];

/** The protein-level frame of a directLFQ result, shaped as the vendor parsers shape theirs:
 *  protein id (+ primary id) and gene columns, one linear intensity column per sample and its
 *  `log2(...)` copy. A Spectronaut report's samples are named `{R.Condition}_{R.Replicate}` as
 *  the Report parser names them, and two conditions become the experiment groups. */
export async function directLfqFrame(r: LfqOutput): Promise<DG.DataFrame> {
  const {proteinCol, source} = engineOf(r.inputType);
  const n = r.proteins.length;
  const protein = DG.Column.fromStrings(proteinCol, r.proteins);
  protein.semType = SEMTYPE.PROTEIN_ID;
  const cols: DG.Column[] = [protein];
  r.annotationNames.forEach((name, a) => {
    const col = DG.Column.fromStrings(name, r.annotations.slice(a * n, (a + 1) * n));
    if (GENE_ANNOTATIONS.includes(name))
      col.semType = SEMTYPE.GENE_SYMBOL;
    cols.push(col);
  });

  const runNames = r.samples.map((_, j) => r.sampleConditions[j] && r.sampleReplicates[j] ?
    `${r.sampleConditions[j]}_${r.sampleReplicates[j]}` : '');
  const byRun = runNames.every((name) => name) && new Set(runNames).size === runNames.length;
  const sampleNames = byRun ? runNames : r.samples;
  const nSamples = sampleNames.length;
  sampleNames.forEach((name, j) => {
    const values = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      const v = r.intensities[i * nSamples + j];
      values[i] = Number.isFinite(v) ? v : DG.FLOAT_NULL;
    }
    const col = DG.Column.fromFloat32Array(name, values);
    col.semType = SEMTYPE.INTENSITY;
    col.setTag('directlfq.sample', r.samples[j]);
    cols.push(col);
  });

  const df = DG.DataFrame.fromColumns(cols);
  addPrimaryColumnIfNeeded(df, proteinCol, 'Primary Protein ID', SEMTYPE.PROTEIN_ID);
  const gene = r.annotationNames.find((name) => GENE_ANNOTATIONS.includes(name));
  if (gene)
    addPrimaryColumnIfNeeded(df, gene, 'Primary Gene Name', SEMTYPE.GENE_SYMBOL);
  log2TransformColumns(df, sampleNames);
  // A Report's sample names carry its conditions only when they are `{R.Condition}_{R.Replicate}`.
  df.setTag('proteomics.source', source === 'spectronaut' && !byRun ? 'directlfq' : source);
  df.setTag('proteomics.quantification', 'directlfq');
  df.setTag('proteomics.directlfq_input', r.inputType);
  // directLFQ normalizes between samples before it estimates the protein intensities.
  df.setTag('proteomics.preNormalized', 'true');
  if (source === 'spectronaut' && byRun)
    autoPopulateGroups(df, sampleNames);
  await resolveGeneLabels(df);
  return df;
}

/** directLFQ (in the stats Web Worker) on a precursor-level long-form report's text: Spectronaut,
 *  DIA-NN, MaxQuant evidence and the other formats directLFQ recognizes from their columns. */
export async function parseDirectLfqText(text: string): Promise<DG.DataFrame> {
  return directLfqFrame(await lfqInWorker(text, detectDelimiter(text)));
}
